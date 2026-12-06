# Mortality given each arm's fitted effects (check_panel.R, "Counts given fitted effects"), isolating where the misfit
# sits (#75, 6 Dec 2026). Per arm: z = Phi^-1(PIT) of its mortality statistic against replicates with its own fitted
# effects (independent between arms given the effects, so KS applies directly). Two figures for a fit:
#   mort_error_cells_<fit>.png: intersections of region x era (rows) and net age x dominant species (columns); each cell
#     the KS p of its arms' PITs, coloured as the check panel (blue deepening to p = 0.05, then orange to red at
#     p = 0.001), with the arms, the mean z and the SD of z (1 if the counts scatter as the model says; below 1 if they
#     sit closer to their fitted values than the error model allows).
#   mort_error_trials_<fit>.png: each arm's z by trial, trials by region and era (panels) and year, coloured by
#     dominant species; per trial its SD of z (grey below each trial: SD below 0.5 is very tight).
#   Rscript analysis/hut_model/feeding/R/plot_mort_error.R <fit>
suppressMessages(library(tidyverse))
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R")); source(file.path(HUT, "share_v1", "resid_tests.R"))
source(file.path(HUT, "share_v1", "fit_data.R"))
fit <- commandArgs(TRUE)[1]; tag <- str_remove(fit, "f3a_splPDENL_v7_")
trials <- read_csv(file.path(fit_data(fit)$dir, "trials.csv"), show_col_types = FALSE) %>% select(trial, year)
u <- read_csv(file.path(FEED_OUT, "results", paste0("check_panel_units_", fit, ".csv")), show_col_types = FALSE) %>%
  filter(family == "Counts given fitted effects", outcome == "Mortality") %>% left_join(trials, by = "trial") %>%
  mutate(z = qnorm(pmin(pmax(pit, 5e-4), 1 - 5e-4)), species = recode(species, gambiae_complex = "An. gambiae complex", funestus_group = "An. funestus group"))
fillp <- function(p) {
  blue <- colorRampPalette(c("#F2F5F9", "#3E6E9E"))(101); hot <- colorRampPalette(c("#E8952F", "#C03A2B"))(101)
  b <- round(100 * pmin(pmax(-log10(p) / -log10(0.05), 0), 1)) + 1
  h <- round(100 * pmin(pmax((log(p) - log(0.05)) / (log(0.001) - log(0.05)), 0), 1)) + 1
  ifelse(p >= 0.05, blue[b], hot[h])
}
cells <- u %>% group_by(region, era, age, species) %>% filter(n() >= 3) %>%
  summarise(n = n(), p = ks_p(pit), mz = mean(z), sdz = sd(z), .groups = "drop") %>%
  mutate(row = paste(region, era, sep = "\n"), col = paste(age, species, sep = "\n"), fillc = fillp(p),
         lab = sprintf("p = %s\n%d arms\nmean z %.2f\nSD z %.2f", if_else(p < 0.01, formatC(p, format = "e", digits = 0), sprintf("%.2f", p)), n, mz, sdz))
g1 <- ggplot(cells, aes(col, row)) + geom_tile(aes(fill = fillc), colour = "white", linewidth = 1) + scale_fill_identity() +
  geom_text(aes(label = lab, colour = if_else(p < 0.05 | p < 0.2, "white", "grey20")), size = 2.8, lineheight = 0.9) + scale_colour_identity() +
  scale_x_discrete(position = "top") + labs(x = NULL, y = NULL,
  title = sprintf("%s: mortality given each arm's fitted effects, KS p by intersection (cells with >= 3 arms)", tag)) +
  theme_minimal(base_size = 9) + theme(panel.grid = element_blank())
ggsave(file.path(FEED_OUT, "figures", paste0("mort_error_cells_", tag, ".png")), g1, width = 11, height = 5.5, dpi = 200, bg = "white")
tr <- u %>% group_by(region, era, trial, year) %>% summarise(sdz = sd(z), n = n(), .groups = "drop") %>% arrange(year)
u <- u %>% mutate(trial = factor(trial, unique(tr$trial)), panel = paste(region, era, sep = ", "))
tr <- tr %>% mutate(trial = factor(trial, levels(u$trial)), panel = paste(region, era, sep = ", "))
g2 <- ggplot(u, aes(trial, z)) + geom_hline(yintercept = 0, colour = grey(0.6), linewidth = 0.3) +
  geom_hline(yintercept = c(-1.96, 1.96), colour = grey(0.6), linewidth = 0.3, linetype = "dashed") +
  geom_point(aes(colour = species, shape = type), size = 1.6, alpha = 0.85) +
  geom_text(data = tr, aes(y = -3.3, label = if_else(n > 1, sprintf("%.2f", sdz), "")), size = 1.8, colour = grey(0.4), angle = 90, hjust = 0) +
  facet_grid(. ~ panel, scales = "free_x", space = "free_x") + coord_cartesian(ylim = c(-3.4, 3.4)) +
  scale_colour_manual(values = c(`An. gambiae complex` = "#5B8DB8", `An. funestus group` = "#C0703A", mixed = "#7A9A5B", unknown = grey(0.5)), name = NULL) +
  scale_shape_manual(values = c(Untreated = 1, `Pyrethroid-only` = 16, PBO = 17, `Dual-AI` = 15), name = NULL) +
  labs(x = NULL, y = "Mortality z given the arm's fitted effects", title = sprintf("%s: by trial (ordered by year); grey numbers: the trial's SD of z", tag)) +
  theme_minimal(base_size = 8) + theme(legend.position = "top", panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
                                       axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 4.5))
ggsave(file.path(FEED_OUT, "figures", paste0("mort_error_trials_", tag, ".png")), g2, width = 15, height = 5.5, dpi = 200, bg = "white")
print(cells %>% arrange(p) %>% select(region, era, age, species, n, p, mz, sdz) %>% mutate(across(c(p, mz, sdz), ~ signif(.x, 2))) %>% as.data.frame())
cat("SD of z, all arms:", round(sd(u$z), 2), "\n")

# against arm size: each arm's z (mortality and the 24 h share, given its fitted effects) against the mosquitoes in the
# arm (log axis), with the SD of z in five size bands (dashed: 1, the error model's spread; dotted: z = +-1.96)
sdat <- readRDS(file.path(SV_OUT, "runpod/data", paste0(fit, ".rds")))
w <- read_csv(file.path(FEED_OUT, "results", paste0("check_panel_units_", fit, ".csv")), show_col_types = FALSE) %>%
  filter(family == "Counts given fitted effects", outcome %in% c("Mortality", "24 h share")) %>%
  mutate(z = qnorm(pmin(pmax(pit, 5e-4), 1 - 5e-4)), n = sdat$n_a[a1], outcome = factor(outcome, c("Mortality", "24 h share")),
         band = cut(n, c(0, 50, 100, 200, 400, 1e5), labels = c("<50", "50-99", "100-199", "200-399", "400+")))
bands <- w %>% group_by(outcome, band) %>% summarise(n_mid = exp(mean(log(n))), sdz = sd(z), arms = n(), .groups = "drop")
g3 <- ggplot(w, aes(n, z)) + geom_hline(yintercept = 0, colour = grey(0.6), linewidth = 0.3) +
  geom_hline(yintercept = c(-1.96, 1.96), colour = grey(0.6), linewidth = 0.3, linetype = "dotted") +
  geom_point(aes(colour = type), size = 1.2, alpha = 0.7) +
  geom_line(data = bands, aes(n_mid, sdz), colour = "black", linewidth = 0.6) + geom_point(data = bands, aes(n_mid, sdz), colour = "black", size = 1.8) +
  geom_line(data = bands, aes(n_mid, -sdz), colour = "black", linewidth = 0.6) + geom_point(data = bands, aes(n_mid, -sdz), colour = "black", size = 1.8) +
  geom_hline(yintercept = c(-1, 1), colour = "black", linewidth = 0.3, linetype = "dashed") +
  geom_text(data = bands, aes(n_mid, 3.2, label = sprintf("SD %.2f\n%d arms", sdz, arms)), size = 2.3, lineheight = 0.85) +
  facet_wrap(~ outcome) + scale_x_log10() + coord_cartesian(ylim = c(-3.4, 3.6)) +
  scale_colour_manual(values = c(Untreated = grey(0.5), `Pyrethroid-only` = "#5B8DB8", PBO = "#7A9A5B", `Dual-AI` = "#C0703A"), name = NULL) +
  labs(x = "Mosquitoes in the arm (log scale)", y = "z given the arm's fitted effects",
       title = sprintf("%s: residual spread against arm size; black: +-SD of z in each size band (dashed: 1, the error model's spread)", tag)) +
  theme_minimal(base_size = 9) + theme(legend.position = "top", panel.grid.minor = element_blank())
ggsave(file.path(FEED_OUT, "figures", paste0("mort_error_size_", tag, ".png")), g3, width = 10, height = 4.8, dpi = 200, bg = "white")
