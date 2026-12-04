# Our simulations at MINT's own net parameters (validation_design.R) against
# MINT's tables at matching settings (stratum, nominal prevalence 10/30/50%,
# bioassay mortality k), from the epi-impact worktree's
# R/net_effectiveness.R (mint_settings: MINT's cases at 60% net use, smoothed
# over net use; read-only). Compared, per stratum, prevalence and k:
#   e(k)       cases averted by pyrethroid-only nets / those at k = 1
#   e_d(k)     cases averted by pyrethroid-pyrrole nets / pyrethroid-only at
#              k = 1
#   reduction  cases averted by pyrethroid-only nets / cases without nets
#   cases      cases per person per year without nets
# Writes results/<simulator>/validation_mint.csv, a summary, and
# figures/validation_mint_<simulator>.png.
# Usage: Rscript validate_mint.R <simulator>
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
suppressMessages(library(tidyverse))
source(file.path(HUT, "mint_sim/common.R"))
source(file.path(HUT, "mint_sim", "load_runs.R"))
simulator <- commandArgs(trailingOnly = TRUE)[1]
design_file <- file.path(mint_sim_dir, "results", "validation_design.csv")

mint <- local({
  owd <- setwd(epi_worktree)
  on.exit(setwd(owd))
  env <- new.env()
  sys.source("R/net_effectiveness.R", envir = env)
  env
})

runs <- if (simulator == "malariasimple") {
  read_csv(file.path(results_dir(simulator), "validation_runs.csv"),
           show_col_types = FALSE)
} else {
  load_runs(simulator, design_file)
}
ours <- runs %>%
  group_by(burn_in) %>%
  mutate(cases_none = cases[branch == 0],
         averted = cases_none - cases,
         averted_ref = averted[net == "pyr" & k == 1]) %>%
  ungroup() %>%
  filter(branch > 0) %>%
  transmute(stratum, prevalence = target_pfpr_0_5, net, k,
            pfpr_0_5 = pfpr_0_5_mean365, cases_none,
            effectiveness = averted / averted_ref,
            reduction = averted / cases_none)

mint_rows <- mint$mint_settings %>%
  mutate(stratum = match(
    paste(bitingPeople, bitingIndoors, seasonalityOfTransmission),
    paste(strata$biting_people, strata$biting_indoors, strata$seasonality))) %>%
  filter(prevalence %in% unique(ours$prevalence))
stopifnot(!anyNA(mint_rows$stratum))
mint_long <- bind_rows(
  transmute(mint_rows, stratum, prevalence, net = "pyr", k = susceptibility,
            mint_cases_none = none_cases_smoothed,
            mint_effectiveness = effectiveness_cases,
            mint_reduction = 1 - nets_cases_smoothed / none_cases_smoothed),
  transmute(mint_rows, stratum, prevalence, net = "dual", k = susceptibility,
            mint_cases_none = none_cases_smoothed,
            mint_effectiveness = effectiveness_dual,
            mint_reduction = 1 - dual_cases_smoothed / none_cases_smoothed)
)
# k and prevalence rounded before joining (MINT's k = 1 - 0.8 is not 0.2)
compare <- inner_join(
  mutate(ours, k = round(k, 6), prevalence = round(prevalence, 6)),
  mutate(mint_long, k = round(k, 6), prevalence = round(prevalence, 6)),
  by = c("stratum", "prevalence", "net", "k"))
stopifnot(nrow(compare) == nrow(ours))
write_csv(compare, file.path(results_dir(simulator), "validation_mint.csv"))

summary <- compare %>%
  group_by(prevalence, net) %>%
  summarise(
    our_pfpr_0_5 = mean(pfpr_0_5),
    cases_none_ratio = mean(cases_none / mint_cases_none),
    effectiveness_mean_diff = mean(effectiveness - mint_effectiveness),
    effectiveness_mean_abs_diff = mean(abs(effectiveness - mint_effectiveness)),
    reduction_mean_diff = mean(reduction - mint_reduction),
    .groups = "drop")
write_csv(summary, file.path(results_dir(simulator),
                             "validation_mint_summary.csv"))
cat(simulator, "at MINT's net parameters against MINT (means over strata",
    "and k; effectiveness and reduction as proportions, differences ours",
    "minus MINT; cases_none_ratio ours / MINT's cases without nets;",
    "our_pfpr_0_5 the prevalence our burn-ins reached for each nominal",
    "level):\n")
print(as.data.frame(summary), digits = 3, row.names = FALSE)

# strata averaged, as Fig. 5 does
averaged <- compare %>%
  group_by(prevalence, net, k) %>%
  summarise(ours = mean(effectiveness), mint = mean(mint_effectiveness),
            .groups = "drop") %>%
  pivot_longer(c(ours, mint), names_to = "source")
fig <- ggplot(compare, aes(k, colour = factor(stratum))) +
  geom_line(aes(y = effectiveness), linewidth = 0.3) +
  geom_line(aes(y = mint_effectiveness), linewidth = 0.3, linetype = 2) +
  geom_line(data = averaged, aes(y = value, linetype = source),
            colour = "black", linewidth = 0.7) +
  facet_grid(net ~ prevalence, labeller = labeller(
    net = c(pyr = "Pyrethroid-only e(k)", dual = "Pyrethroid-pyrrole e_d(k)"),
    prevalence = function(p) paste0("MINT prevalence ", 100 * as.numeric(p),
                                    "%"))) +
  scale_colour_brewer(palette = "Dark2",
                      labels = str_wrap(strata$label, 30), name = "Stratum") +
  scale_linetype_manual(values = c(ours = 1, mint = 2),
                        labels = c(ours = paste(simulator, "(strata mean)"),
                                   mint = "MINT (strata mean)"),
                        name = NULL) +
  scale_x_continuous(labels = scales::percent) +
  scale_y_continuous(labels = scales::percent) +
  labs(x = "Bioassay mortality k",
       y = "Cases averted, relative to pyrethroid-only nets at k = 1",
       title = paste0(simulator, " at MINT's own net parameters (solid)",
                      " against MINT's tables (dashed)")) +
  theme_minimal(base_size = 9) +
  theme(legend.position = "right", legend.text = element_text(size = 6))
file <- file.path(mint_sim_dir, "figures",
                  paste0("validation_mint_", simulator, ".png"))
ggsave(file, fig, width = 10, height = 6, dpi = 200, bg = "white")
cat("wrote", file, "\n")
