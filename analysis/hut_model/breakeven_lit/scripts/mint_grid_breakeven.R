# Break-even effectiveness ratio and break-even pyrrole net price from the
# public MINT simulation tables (MINT-data-v20230208, Zenodo record 8344312,
# https://doi.org/10.5281/zenodo.8344312, CC BY 4.0; the simulations behind
# Churcher et al. 2024, Lancet Glob Health 12:e1973-e1983), read from the
# local copy in ir_cube_epi_impact/data/raw (read only).
#
# For each setting, r = casesAverted(llin) / casesAverted(pyrrole-pbo): MINT's
# own casesAverted (clinical cases averted per person per year over the 3
# years after a mass campaign, relative to no campaign), the quantity MINT's
# cost table uses. With MINT's costing, cost = (net price + delivery) x nets
# for both nets (Churcher et al. appendix 1 eq. S33; same number of nets), so
# pyrethroid-only nets have the lower cost per case averted where
# r > e* = (P_pyr + D) / (P_dual + D), and the break-even dual-AI price is
# P_dual* = (P_pyr + D) / r - D.
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
suppressPackageStartupMessages(library(tidyverse))
mint_dir <- "data/raw/mint_zenodo_8344312"   # repository root; not in git
tmp <- tempfile(); dir.create(tmp)
index <- readRDS(file.path(mint_dir, "index.rds")) %>% filter(sprayInput == "0%")
unzip(file.path(mint_dir, "table.zip"),
      files = paste0("table/", index$index, ".rds"), exdir = tmp)
runs <- index %>%
  mutate(tab = map(index, function(i) {
    readRDS(file.path(tmp, "table", paste0(i, ".rds"))) %>%
      filter(intervention %in% c("llin", "pyrrole-pbo"), irsUse == 0,
             netUse %in% c(0.6, 0.8)) %>%
      select(intervention, netUse, casesAverted, meanCases)
  })) %>%
  unnest(tab) %>%
  select(-meanCases) %>%
  pivot_wider(names_from = intervention, values_from = casesAverted) %>%
  rename(pyr = llin, dual = `pyrrole-pbo`) %>%
  mutate(r = pyr / dual,
         prevalence = parse_number(currentPrevalence),
         resistance = parse_number(levelOfResistance))

# check against Churcher et al. 2024 Figure 4 (seasonal, 97% indoor biting =
# bitingIndoors high, HBI 87%, historic net use 40%, no IRS, 80% net use);
# figure read-offs (fig4_breakeven.R): A 0.819, B 0.792, C 0.756, D 0.721
check <- runs %>%
  filter(seasonalityOfTransmission == "seasonal", bitingIndoors == "high",
         itnUsage == "40%", netUse == 0.8, prevalence %in% c(20, 40),
         resistance %in% c(20, 80)) %>%
  select(prevalence, resistance, bitingPeople, pyr, dual, r)
cat("Check against Churcher Fig 4:\n"); print(check, n = Inf)

costs <- tribble(
  ~scenario, ~P_pyr, ~P_dual, ~D,
  "ours (GF 2026 FOB; Scates delivery, 2026 USD)", 1.63, 2.35, 1.8680,
  "MINT defaults", 2.00, 3.00, 2.75,
  "Churcher 2024 (GF 2023 prices, MINT delivery)", 1.93, 2.75, 2.75
) %>% mutate(e_star = (P_pyr + D) / (P_dual + D))
cat("\nBreak-even e* by cost scenario:\n"); print(costs)

# main grid: no IRS before or during, every historic net use, both net uses;
# usable settings have both nets averting cases
grid <- runs %>% filter(pyr > 0, dual > 0)
cat("\nrows dropped (non-positive cases averted):",
    nrow(runs) - nrow(grid), "of", nrow(runs), "\n")

summ <- function(d, ...) {
  d %>% group_by(...) %>%
    summarise(n = n(), r_mean = mean(r), r_median = median(r),
              r_q10 = quantile(r, 0.1), r_q90 = quantile(r, 0.9),
              r_pooled = sum(pyr) / sum(dual),
              share_pyr_ce_ours = mean(r > costs$e_star[1]),
              share_pyr_ce_mint = mean(r > costs$e_star[2]),
              .groups = "drop")
}
cat("\nAll settings, by net use and historic net use (equal weights):\n")
print(summ(grid, netUse, itnUsage), n = Inf, width = 200)
cat("\nHistoric use 40%, net use 80% / 60%, by resistance (bioassay survival %):\n")
print(summ(filter(grid, itnUsage == "40%"), netUse, resistance), n = Inf, width = 200)
cat("\nHistoric use 40%, by prevalence (PfPR2-10 %):\n")
print(summ(filter(grid, itnUsage == "40%"), netUse, prevalence), n = Inf, width = 200)
cat("\nOverall (historic use 40%):\n")
overall <- summ(filter(grid, itnUsage == "40%"), netUse)
print(overall, width = 200)

# break-even dual-AI price at each overall mean r, under each cost scenario
be <- crossing(overall %>% select(netUse, r_mean, r_pooled), costs) %>%
  mutate(P_dual_star_mean = (P_pyr + D) / r_mean - D,
         P_dual_star_pooled = (P_pyr + D) / r_pooled - D)
cat("\nBreak-even dual-AI price (USD/net):\n")
print(be %>% select(netUse, scenario, P_pyr, D, e_star, r_mean,
                    P_dual_star_mean, P_dual_star_pooled), width = 200)
write_csv(grid, file.path(HUT_OUT, "breakeven_lit/mint_grid_ratios.csv"))
write_csv(be, file.path(HUT_OUT, "breakeven_lit/mint_grid_breakeven.csv"))
