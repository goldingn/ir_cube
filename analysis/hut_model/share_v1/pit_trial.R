# share_v1: trial-level view of the new-trial PIT residuals (pit_hist.R). Each point is one trial and arm group: the mean
# z over all that trial's residuals in the group (all quantities), sized by the number of residuals, coloured by whether
# the trial reports 24 h only, shaped by hut design (results/hut_design_trials.csv), against trial year (top) and the group's mean bioassay mortality k (bottom). If the
# misfit is between trials, the trial means sit away from zero in a pattern; if within trials, they scatter about zero.
# The dashed lines are +-1.96 / sqrt(n) for a trial mean of n independent residuals (n = 3 shown; wider for fewer).
#   Rscript pit_trial.R <fit>      writes figures/pit_trial_<fit>.png
suppressMessages({library(tidyverse); library(patchwork)})
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
D <- HUT; SV <- file.path(D, "share_v1")
fit <- commandArgs(TRUE)[1]
source(file.path(HUT, "share_v1/fit_data.R")); fd <- fit_data(fit)
arms <- read_csv(file.path(fd$dir, "arms.csv"), show_col_types = FALSE)
trials <- read_csv(file.path(fd$dir, "trials.csv"), show_col_types = FALSE)
hut_tab <- fd$hut
hut_lv <- c("West African", "East African", "Ifakara", "Not known")
# HL (default PermaNet Dual): trial means of that product's arms marked with a blue square
HL <- Sys.getenv("HL", "PermaNet Dual")
hl_arms <- read_csv(fd$key, show_col_types = FALSE) %>% filter(product == HL) %>% pull(arm_id)
sd <- readRDS(file.path(SV_OUT, "runpod/data", paste0(fit, ".rds")))
kf <- colMeans(readRDS(file.path(SV_OUT, "fits", paste0(fit, ".rds")))$draws$k)
grps <- c("Untreated", "Pyrethroid-only", "PBO", "Dual-AI")
x <- read_csv(file.path(SV_OUT, "results", paste0("pit_", fit, ".csv")), show_col_types = FALSE) %>%
  filter(level == "New trial") %>%
  left_join(arms %>% mutate(a = row_number()) %>% select(arm = arm_id, a, trial), by = "arm") %>%
  left_join(trials %>% select(trial, year), by = "trial") %>%
  mutate(z = qnorm(pmin(pmax(pit, 0.0005), 0.9995)), k = if_else(sd$lat_a[a] > 0, kf[pmax(sd$lat_a[a], 1)], NA_real_),
         only24 = sd$has72[a] == 0)
tr <- x %>% group_by(trial) %>% mutate(reporting = if_else(all(only24), "24 h only", "24 + 72 h")) %>%
  mutate(hut = factor(coalesce(hut_tab$hut_design[match(trial, hut_tab$trial)], "Not known"), hut_lv)) %>%
  group_by(trial, year, reporting, hut, type = factor(type, grps)) %>%
  summarise(n = n(), m = mean(z), k = mean(k), hl = any(arm %in% hl_arms), .groups = "drop")
cols <- c(`24 + 72 h` = "#3182BD", `24 h only` = "#E6550D")
base <- list(geom_hline(yintercept = 0, colour = grey(0.5)),
             geom_hline(yintercept = c(-1, 1) * 1.96 / sqrt(3), colour = grey(0.75), linetype = "22"),
             geom_point(aes(size = n, colour = reporting, shape = hut), alpha = 0.75, stroke = 0.8),
             geom_point(data = \(d) filter(d, hl), shape = 22, size = 4.5, colour = "#08519C", fill = NA, stroke = 0.8),
             scale_shape_manual(values = c(`West African` = 16, `East African` = 17, Ifakara = 15, `Not known` = 4), name = NULL, drop = FALSE),
             geom_smooth(aes(group = 1, weight = n), method = "loess", span = 1, se = TRUE, colour = "black", linewidth = 0.5,
                         formula = y ~ x, show.legend = FALSE),
             facet_wrap(~ type, nrow = 1, drop = FALSE), scale_colour_manual(values = cols, name = NULL),
             scale_size_area(max_size = 4, name = "Residuals"), coord_cartesian(ylim = c(-2.5, 2.5)),
             labs(y = "Trial mean residual (z)"),
             theme_classic(base_size = 9), theme(strip.background = element_blank(), strip.text = element_text(face = "bold")))
g <- (ggplot(tr, aes(year, m)) + base + labs(x = "Trial year")) /
  (ggplot(filter(tr, !is.na(k)), aes(k, m)) + base + labs(x = "Mean bioassay mortality k of the trial's arms")) +
  plot_layout(guides = "collect") + plot_annotation(title = "New-trial residuals averaged by trial") & theme(legend.position = "bottom")
ggsave(file.path(SV_OUT, "figures", paste0("pit_trial_", fit, ".png")), g, width = 11, height = 6.5, dpi = 220, bg = "white")
print(tr %>% group_by(type, reporting) %>% summarise(trials = n(), mean = round(weighted.mean(m, n), 2), .groups = "drop"))
