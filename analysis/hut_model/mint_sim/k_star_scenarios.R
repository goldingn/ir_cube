# Break-even k* under each dual-AI scenario of the hut-trial model (2 Dec 2026), from curves.R's outputs for one
# simulator: posterior median and 95% interval of k* by prevalence, for the free model (the main set), the
# reversion-only and superiority-only scenarios, their evidence-weighted mixture and Churcher et al.'s chain. k* = 1
# means none (dual-AI nets the better buy at every k). Writes figures/k_star_<simulator>_scenarios.png.
# Usage: Rscript k_star_scenarios.R <simulator>
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
suppressMessages(library(tidyverse))
source(file.path(HUT, "mint_sim/common.R"))
simulator <- commandArgs(trailingOnly = TRUE)[1]
sets <- c(hazard = "Both (free)", hazard_reversion = "No advantage when susceptible",
          hazard_superiority = "Advantage irrespective of resistance", hazard_bma = "Evidence-weighted mixture",
          hazard_churcher = "Churcher et al.'s chain")
k <- imap_dfr(sets, function(label, set) {
  suffix <- if (set == "hazard") "" else paste0("_", set)
  readRDS(file.path(results_dir(simulator), paste0("curves", suffix, ".rds")))$k_star %>%
    group_by(prevalence) %>%
    summarise(median = median(pmin(k_star, 1)), lower = quantile(pmin(k_star, 1), 0.025, type = 1),
              upper = quantile(pmin(k_star, 1), 0.975, type = 1), .groups = "drop") %>%
    mutate(scenario = label)
}) %>% mutate(scenario = factor(scenario, levels = sets),
              pfpr = factor(scales::percent(prevalence), levels = scales::percent(sort(unique(prevalence)))))
cols <- setNames(c("#08519C", "#6BAED6", "#E6550D", grey(0.15), grey(0.6)), sets)
dodge <- position_dodge(width = 0.75)
fig <- ggplot(k, aes(pfpr, median, colour = scenario)) +
  geom_linerange(aes(ymin = lower, ymax = upper), position = dodge, linewidth = 0.6) +
  geom_point(position = dodge, size = 2) +
  scale_colour_manual(values = cols, name = NULL) +
  scale_y_continuous(labels = c("0%", "25%", "50%", "75%", "None"), breaks = seq(0, 1, 0.25), limits = c(0, 1)) +
  labs(x = "PfPR2-10", y = "Break-even bioassay mortality") +
  theme_classic(base_size = 11) + theme(legend.position = "bottom") + guides(colour = guide_legend(nrow = 2))
file <- file.path(mint_sim_dir, "figures", paste0("k_star_", simulator, "_scenarios.png"))
ggsave(file, fig, width = 8, height = 4.8, dpi = 220, bg = "white")
cat("wrote", file, "\n")
