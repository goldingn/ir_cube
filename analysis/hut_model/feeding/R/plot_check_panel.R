# Figures of the check panel (check_panel.R) of a fit (#75, 6 Dec 2026). Each test's values are its site PITs (the
# test's statistics averaged within site, one PIT per site against the replicates).
#   check_panel_all_<fit>.png: each family x outcome, all sites: histogram of the site PITs (uniform if the model is
#     right; dashed line), filled by the test's result, with its KS p, the calibrated 0.05 threshold and the familywise
#     threshold.
#   check_panel_<family>_<fit>.png: by grouping variable (columns) and outcome (rows): each site's z = Phi^-1(PIT) by
#     level, coloured by the level's test result, with its p (dashed: z = +-1.96).
#   Rscript analysis/hut_model/feeding/R/plot_check_panel.R <fit>
suppressMessages(library(tidyverse))
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
fit <- commandArgs(TRUE)[1]; tag <- str_remove(fit, "f3a_splPDENL_v7_")
tests <- readRDS(file.path(FEED_OUT, "results", paste0("check_panel_", fit, ".rds")))
thr_adj <- tests$thr_adj[1]
cols <- c(Passes = grey(0.6), `Fails (0.05, calibrated)` = "#E0A040", `Fails (adjusted)` = "#C03A2B")
fams <- c("Arm", "Against control", "Between nets", "Aged vs new"); outs <- c("Mortality", "Feeding", "Entering", "Feeding success")
lab_p <- function(p) if_else(p < 0.001, formatC(p, format = "e", digits = 1), formatC(p, format = "f", digits = 3))
long <- tests %>% mutate(t = row_number()) %>% select(t, family, outcome, var, level, n, p, thr05, fail, pit, site) %>% unnest(c(pit, site)) %>%
  mutate(z = qnorm(pmin(pmax(pit, 5e-4), 1 - 5e-4)), family = factor(family, fams), outcome = factor(outcome, outs))
th <- theme_minimal(base_size = 8) + theme(panel.grid.minor = element_blank(), legend.position = "top")

# overview: all sites, each family x outcome
a <- long %>% filter(var == "All")
ann <- tests %>% filter(var == "All") %>% mutate(family = factor(family, fams), outcome = factor(outcome, outs),
  lab = sprintf("%d sites\np = %s\n0.05 cal. %s", n, lab_p(p), lab_p(thr05)))
g <- ggplot(a, aes(pit, fill = fail)) + geom_histogram(breaks = seq(0, 1, 0.1), aes(y = after_stat(density)), colour = "white", linewidth = 0.2) +
  geom_hline(yintercept = 1, linetype = "dashed", colour = grey(0.3), linewidth = 0.3) +
  geom_text(data = ann, aes(x = 0.03, y = Inf, label = lab), hjust = 0, vjust = 1.1, size = 2.2, inherit.aes = FALSE) +
  facet_grid(family ~ outcome, drop = FALSE) + scale_fill_manual(values = cols, drop = FALSE, name = NULL) +
  scale_x_continuous(breaks = c(0, 0.5, 1)) + labs(x = "Site PIT", y = "Density",
  title = sprintf("%s: all sites per family and outcome (familywise threshold %s)", tag, lab_p(thr_adj))) + th
ggsave(file.path(FEED_OUT, "figures", paste0("check_panel_all_", tag, ".png")), g, width = 8, height = 7, dpi = 200, bg = "white")

# by grouping variable, one figure per family
vlab <- c(type = "Net type / pair", region = "Region", hut = "Hut design", era = "Era", species = "Species", source = "Source",
          pyrethroid = "Pyrethroid", age = "Net age", reported = "Mortality reported", kband = "Bioassay k")
for (fm in fams) {
  d <- long %>% filter(family == fm, var != "All") %>% mutate(var = factor(vlab[var], vlab))
  if (!nrow(d)) next
  lt <- d %>% distinct(t, outcome, var, level, p, fail) %>% mutate(lab = lab_p(p))
  g <- ggplot(d, aes(level, z, colour = fail)) +
    geom_hline(yintercept = 0, colour = grey(0.6), linewidth = 0.3) +
    geom_hline(yintercept = c(-1.96, 1.96), colour = grey(0.6), linewidth = 0.3, linetype = "dashed") +
    geom_point(position = position_jitter(width = 0.15, height = 0, seed = 1), size = 0.8, alpha = 0.8) +
    geom_text(data = lt, aes(y = 3.3, label = lab), size = 1.8, angle = 90, hjust = 1, show.legend = FALSE) +
    facet_grid(outcome ~ var, scales = "free_x", space = "free_x", drop = TRUE) + coord_cartesian(ylim = c(-3.4, 3.4)) +
    scale_colour_manual(values = cols, drop = FALSE, name = NULL) +
    labs(x = NULL, y = "Site z", title = sprintf("%s: %s, by grouping variable (familywise threshold %s)", tag, fm, lab_p(thr_adj))) +
    th + theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 5), strip.text.x = element_text(size = 6))
  ggsave(file.path(FEED_OUT, "figures", paste0("check_panel_", str_replace_all(tolower(fm), " ", "_"), "_", tag, ".png")), g,
         width = 13, height = 7, dpi = 200, bg = "white")
}
