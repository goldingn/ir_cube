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
fams <- c("Counts given fitted effects", "Arm", "Against control", "Between nets", "Aged vs new"); outs <- c("Mortality", "24 h share", "Feeding", "Entering", "Feeding success")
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
vlab <- c(untreated_hut = "Untreated, hut design", type = "Net type / pair", region = "Region", hut = "Hut design", era = "Era", species = "Species", source = "Source",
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

# grids of every test, one figure per fit (FITS env, comma-separated, default this fit), one grid per family: rows the
# grouping variable and level, columns the outcomes; cell colour red if p < the familywise threshold, orange if p < the
# test's calibrated 0.05 threshold, otherwise blue deepening as p falls from 1 towards 0.05; p printed in the cell
fits <- str_split(Sys.getenv("FITS", fit), ",")[[1]]
for (ft in fits) {
  gt <- read_csv(file.path(FEED_OUT, "results", paste0("check_panel_", ft, ".csv")), show_col_types = FALSE) %>%
    mutate(family = factor(family, fams), outcome = factor(outcome, outs),
           row = if_else(var == "All", "All sites", paste0(vlab[var], ": ", level)),
           cls = case_when(primary & p < thr_adj ~ "adj", p < thr05 ~ "c05", TRUE ~ "pass"),
           shade = pmin(-log10(pmax(p, 0.05)) / -log10(0.05), 1))
  # primary tests: one grid per model component, rows the test's grouping, columns the outcomes
  pt <- gt %>% filter(primary) %>% mutate(
    component = factor(component, c("Error model", "Baseline", "Exposure", "Net structure")),
    prow = case_when(component == "Baseline" & var == "type" ~ "All sites", component == "Baseline" ~ paste("Hut design:", level),
                     family == "Aged vs new" ~ "Aged vs new", var == "era" ~ paste("Era:", level), TRUE ~ level),
    outcome = factor(outcome, outs),
    fillc = case_when(cls == "adj" ~ "#C03A2B", cls == "c05" ~ "#E8952F",
                      TRUE ~ colorRampPalette(c("#F2F5F9", "#3E6E9E"))(101)[round(100 * shade) + 1]))
  gp <- ggplot(pt, aes(outcome, prow)) + geom_tile(aes(fill = fillc), colour = "white", linewidth = 0.8) + scale_fill_identity() +
    geom_text(aes(label = if_else(p < 0.01, formatC(p, format = "e", digits = 0), sprintf("%.2f", p)),
                  colour = if_else(cls != "pass" | shade > 0.6, "white", "grey25")), size = 3.2) + scale_colour_identity() +
    facet_wrap(~ component, nrow = 1, scales = "free") + scale_x_discrete(position = "top") +
    labs(x = NULL, y = NULL, title = sprintf("%s, primary tests: KS p. Red: fails familywise over these %d tests (threshold %s); orange: fails calibrated 0.05; blue deepens towards 0.05",
                                             str_remove(ft, "f3a_splPDENL_v7_"), nrow(pt), lab_p(gt$thr_adj[1]))) +
    theme_minimal(base_size = 10) + theme(panel.grid = element_blank(), strip.text = element_text(size = 11, face = "bold"), panel.spacing.x = unit(1.5, "lines"))
  ggsave(file.path(FEED_OUT, "figures", paste0("check_panel_primary_", str_remove(ft, "f3a_splPDENL_v7_"), ".png")), gp,
         width = 15, height = 4.2, dpi = 200, bg = "white")
  gt <- gt %>% filter(!primary)
  rows <- gt %>% distinct(var, row) %>% mutate(var = factor(var, c("All", names(vlab)))) %>% arrange(var, row) %>% pull(row) %>% unique()
  # exploratory cells failing the calibrated 0.05: orange at that threshold deepening to red at the familywise
  # threshold of the primary tests (log scale), shown for scale only
  hot <- colorRampPalette(c("#E8952F", "#C03A2B"))(101)
  gt <- gt %>% mutate(row = factor(row, rev(rows)),
                      heat = pmin(pmax((log(p) - log(thr05)) / (log(thr_adj) - log(thr05)), 0), 1),
                      fillc = case_when(cls != "pass" ~ hot[round(100 * heat) + 1],
                                        TRUE ~ colorRampPalette(c("#F2F5F9", "#3E6E9E"))(101)[round(100 * shade) + 1]))
  g <- ggplot(gt, aes(outcome, row)) + geom_tile(aes(fill = fillc), colour = "white", linewidth = 0.6) + scale_fill_identity() +
    geom_text(aes(label = if_else(p < 0.01, formatC(p, format = "e", digits = 0), sprintf("%.2f", p)),
                  colour = if_else(cls != "pass" | shade > 0.6, "white", "grey25")), size = 2.6) + scale_colour_identity() +
    facet_wrap(~ family, nrow = 1, drop = FALSE) + scale_x_discrete(position = "top", drop = FALSE) +
    labs(x = NULL, y = NULL, title = sprintf("%s, exploratory tests: KS p. Orange to red: fails calibrated 0.05, red at the primary familywise threshold (no familywise claim here); blue deepens towards 0.05; blank: primary test or < 3 sites",
                                             str_remove(ft, "f3a_splPDENL_v7_"))) +
    theme_minimal(base_size = 9) + theme(panel.grid = element_blank(), strip.text = element_text(size = 10, face = "bold"),
                                         axis.text.x = element_text(size = 8), panel.spacing.x = unit(1.2, "lines"))
  ggsave(file.path(FEED_OUT, "figures", paste0("check_panel_grid_", str_remove(ft, "f3a_splPDENL_v7_"), ".png")), g,
         width = 16, height = 8.5, dpi = 200, bg = "white")
}
