# Fig. 5's ratio panel (B) on its own, with the ratio under Churcher et al. (2024)'s nets added as a dashed line: both
# net types at the switch take their published nets at the same bioassay mortality k, as the tornado's "Nets" item
# (churcher_nets(), emulator_curves.R; the same in both regions, so not mixed), from the emulator at the log EIR giving
# panel B's prevalence, the 8 strata averaged as in ratio_panel.R. The panel otherwise as in Fig. 5 (ratio_panel(),
# R/ratio_panel.R), the same size.
# Writes figures/epi_impact/ratio_churcher_nets.png.
#   Rscript analysis/hut_model/simulation/plot_ratio_churcher.R   (from the repository root, after ratio_panel.R)
suppressMessages({ library(tidyverse); library(mgcv) })
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "simulation/settings.R"))
source(file.path(HUT, "simulation/emulator_curves.R"))
source("R/net_effectiveness.R")
source("R/ratio_panel.R")

crossings <- read_csv(file.path(fig5_dir, "ratio_crossings.csv"), show_col_types = FALSE)
prev <- crossings$value[crossings$quantity == "prevalence"]

# Churcher et al.'s nets at panel B's prevalence
emulator <- readRDS(file.path(sim_dir, "emulator.rds"))
levels <- eir_levels(emulator, prev)
stopifnot(!anyNA(levels$log_eir))
long <- net_draws_long(churcher_nets(k_grid), c("pyr", "dual"))
cat("Churcher et al.'s nets: values of k (of", length(k_grid), ") outside the design, clamped:\n")
print(as.data.frame(clamped_shares(long, emulator) %>% mutate(across(-type, ~ .x * length(k_grid)))),
      row.names = FALSE)
churcher <- strata_curves(emulator, clamp_to_design(long, emulator), levels) %>%
  group_by(k) %>% summarise(e = mean(e), e_d = mean(e_d), .groups = "drop") %>%
  mutate(ratio = e_d / e)
cat(sprintf("prevalence %.4f; break-even ratio 1/e* %.4f\n", prev, 1 / break_even))
cat("Churcher et al.'s nets, ratio at k = 0, 0.25, 0.5, 0.75, 1:",
    sprintf("%.3f", churcher$ratio[match(c(0, 25, 50, 75, 100), round(100 * churcher$k))]), "\n")

file <- file.path(epi_dir("figures"), "ratio_churcher_nets.png")
ggsave(file, ratio_panel(fig5_dir, churcher), bg = "white", width = 3.5, height = 2.7, scale = 0.75, dpi = 400)
cat("wrote", file, "\n")
