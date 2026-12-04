# The three hut-mortality draw sets compared, from curves.R's outputs for one
# simulator: posterior-median e(k) and e* e_d(k) (strata averaged) by
# prevalence, with MINT's smoothed band means; and k* by draw set. Writes
# figures/curves_<simulator>_draw_sets.png and
# results/<simulator>/k_star_draw_sets.csv.
# Usage: Rscript compare_draw_sets.R <simulator>
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
suppressMessages(library(tidyverse))
source(file.path(HUT, "mint_sim/common.R"))
simulator <- commandArgs(trailingOnly = TRUE)[1]
dir <- results_dir(simulator)
sets <- c(hazard = "", hazard_no_pbo = "_hazard_no_pbo",
          bma_both_forms = "_bma_both_forms", bma_logistic = "_bma_logistic",
          F = "_F")
sets <- sets[file.exists(file.path(dir, paste0("curves", sets, ".rds")))]

mint <- local({
  owd <- setwd(epi_worktree)
  on.exit(setwd(owd))
  env <- new.env()
  sys.source("R/net_effectiveness.R", envir = env)
  env
})

medians <- map_dfr(names(sets), function(set) {
  readRDS(file.path(dir, paste0("curves", sets[[set]], ".rds")))$curves %>%
    group_by(prevalence, k) %>%
    summarise(e = median(e), threshold = median(threshold),
              .groups = "drop") %>%
    mutate(source = set)
}) %>%
  bind_rows(transmute(mint$mint_prevalence_curves, prevalence,
                      k = susceptibility, e = effectiveness, threshold,
                      source = "MINT")) %>%
  pivot_longer(c(e, threshold), names_to = "curve") %>%
  mutate(source = factor(source, levels = c(names(sets), "MINT")))

k_table <- map_dfr(names(sets), function(set) {
  read_csv(file.path(dir, paste0("k_star", sets[[set]], ".csv")),
           show_col_types = FALSE) %>%
    mutate(set = set)
})
write_csv(k_table, file.path(dir, "k_star_draw_sets.csv"))

curve_cols <- c(e = "#2B7BC4", threshold = "#AE017E")
fig <- ggplot(medians, aes(k, value, colour = curve, linetype = source,
                           group = interaction(curve, source))) +
  geom_line(data = filter(medians, source != "MINT"), linewidth = 0.45) +
  # MINT's wide and faint, to tell it from the draw sets
  geom_line(data = filter(medians, source == "MINT"), linewidth = 0.9,
            alpha = 0.45) +
  facet_wrap(~ prevalence, nrow = 2,
             labeller = labeller(prevalence = function(p) {
               paste0("PfPR ", 100 * as.numeric(p), "%")
             })) +
  scale_colour_manual(values = curve_cols,
                      labels = c(e = "Pyrethroid-only e(k)",
                                 threshold = "Break-even e* e_d(k)"),
                      name = NULL) +
  scale_linetype_manual(values = c(hazard = 1, hazard_no_pbo = 6,
                                   bma_both_forms = 5, bma_logistic = 4,
                                   F = 3, MINT = 2),
                        name = "Draws (MINT: wide, faint)") +
  scale_x_continuous(labels = scales::percent, breaks = c(0, 0.5, 1)) +
  scale_y_continuous(labels = scales::percent) +
  labs(x = "Bioassay mortality k",
       y = "Cases averted, relative to pyrethroid-only nets at k = 1",
       title = sprintf("Effectiveness curves, %s: hut mortality draw sets",
                       simulator),
       subtitle = paste0("Posterior medians, 8 strata averaged; prevalence",
                         " PfPR2-10 (MINT's: PfPR0-5). hazard is",
                         " the main set.")) +
  theme_minimal(base_size = 9) +
  theme(legend.position = "bottom", panel.grid.minor = element_blank())
file <- file.path(mint_sim_dir, "figures",
                  paste0("curves_", simulator, "_draw_sets.png"))
ggsave(file, fig, width = 9, height = 6, dpi = 200, bg = "white")
cat("wrote", file, "\n")
