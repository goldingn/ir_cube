# share_v1: posterior trial-level effects of a fit against trial year, to see whether they cluster by era. Per trial j at
# site s: exposure (log multiplier of the insecticide hazard) sigma_x z_rx[s] + sigma_epsx z_epsx[j]; background (log 72 h
# background hazard, relative to exp(alpha)) sigma_0 z_r0[s] + sigma_eps0 z_eps0[j]; share (logit 24 h share) sigma_f z_f[j].
# Points: posterior means with 50% intervals, coloured by reporting (24 h only or 24 + 72 h), shaped by hut design; the
# right-hand column compares eras (before / from ERA, default 2015): era means with 95% intervals of the mean, and a
# Welch t-test of the difference. Exposure is shown only for trials with treated arms.
#   Rscript trial_effects.R <fit>      writes figures/trial_effects_<fit>.png
suppressMessages({library(tidyverse); library(patchwork)})
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
D <- HUT; SV <- file.path(D, "share_v1")
fit <- commandArgs(TRUE)[1]; ERA <- as.numeric(Sys.getenv("ERA", "2015"))
source(file.path(HUT, "share_v1/fit_data.R")); fd <- fit_data(fit)
arms <- read_csv(file.path(fd$dir, "arms.csv"), show_col_types = FALSE)
trials <- read_csv(file.path(fd$dir, "trials.csv"), show_col_types = FALSE)
hut_tab <- fd$hut
sd <- readRDS(file.path(SV_OUT, "runpod/data", paste0(fit, ".rds")))
d <- readRDS(file.path(SV_OUT, "fits", paste0(fit, ".rds")))$draws
d <- map(d, ~ if (length(dim(.x)) == 1) as.vector(.x) else .x)
stopifnot(nrow(trials) == length(sd$site_t))
s <- sd$site_t
# with era_eff, the trial effects include the fitted early-era shifts (mu_x, mu_f)
ex <- if (isTRUE(sd$era_eff == 1)) outer(as.vector(d$mu_x), sd$era_t) else 0
ef <- if (isTRUE(sd$era_eff == 1)) outer(as.vector(d$mu_f), sd$era_t) else 0
eff <- list(Exposure = d$sigma_x * d$z_rx[, s] + d$sigma_epsx * d$z_epsx + ex,
            Background = d$sigma_0 * d$z_r0[, s] + d$sigma_eps0 * d$z_eps0,
            Share = as.vector(d$sigma_f) * d$z_f + ef)
tr_arms <- arms %>% group_by(trial) %>% summarise(treated = any(type != "untreated"), only24 = all(is.na(d72)), .groups = "drop")
tt <- trials %>% mutate(j = row_number()) %>% left_join(tr_arms, by = "trial") %>%
  mutate(reporting = if_else(only24, "24 h only", "24 + 72 h"),
         hut = factor(coalesce(hut_tab$hut_design[match(trial, hut_tab$trial)], "Not known"), c("West African", "East African", "Ifakara", "Not known")),
         era = factor(if_else(year < ERA, paste("Before", ERA), paste("From", ERA)), c(paste("Before", ERA), paste("From", ERA))))
pe <- imap_dfr(eff, \(m, nm) tt %>% mutate(effect = nm, mean = colMeans(m), lo = apply(m, 2, quantile, 0.25), hi = apply(m, 2, quantile, 0.75))) %>%
  filter(effect != "Exposure" | treated) %>% mutate(effect = factor(effect, names(eff)))
em <- pe %>% group_by(effect, era) %>% summarise(m = mean(mean), se = sd(mean) / sqrt(n()), n = n(), .groups = "drop")
tst <- pe %>% group_by(effect) %>% summarise(p = t.test(mean ~ era)$p.value, diff = diff(tapply(mean, era, mean)), .groups = "drop")
print(em %>% mutate(across(c(m, se), ~ round(., 2)))); print(tst %>% mutate(across(c(p, diff), ~ signif(., 2))))
cols <- c(`24 + 72 h` = "#3182BD", `24 h only` = "#E6550D")
th <- theme_classic(base_size = 9) + theme(strip.background = element_blank(), strip.text = element_text(face = "bold"))
left <- ggplot(pe, aes(year, mean)) + geom_hline(yintercept = 0, colour = grey(0.5)) + geom_vline(xintercept = ERA - 0.5, colour = grey(0.7), linetype = "22") +
  geom_linerange(aes(ymin = lo, ymax = hi, colour = reporting), linewidth = 0.3, alpha = 0.6) +
  geom_point(aes(colour = reporting, shape = hut), size = 1.6, alpha = 0.85) +
  facet_wrap(~ effect, ncol = 1, scales = "free_y") +
  scale_colour_manual(values = cols, name = NULL) +
  scale_shape_manual(values = c(`West African` = 16, `East African` = 17, Ifakara = 15, `Not known` = 4), name = NULL, drop = FALSE) +
  labs(x = "Trial year", y = "Trial effect (posterior mean, 50% interval)") + th
right <- ggplot(em, aes(era, m)) + geom_hline(yintercept = 0, colour = grey(0.5)) +
  geom_jitter(data = pe, aes(era, mean, colour = reporting), width = 0.12, height = 0, size = 0.9, alpha = 0.5) +
  geom_pointrange(aes(ymin = m - 1.96 * se, ymax = m + 1.96 * se), size = 0.3) +
  geom_text(data = tst, aes(x = 1.5, y = Inf, label = sprintf("difference %+.2f, p = %s", diff, signif(p, 2))), vjust = 1.3, size = 2.6,
            inherit.aes = FALSE) +
  facet_wrap(~ effect, ncol = 1, scales = "free_y") + scale_colour_manual(values = cols, guide = "none") +
  labs(x = NULL, y = "Trial effect (posterior mean)") + th
g <- (left | right) + plot_layout(widths = c(3, 1.2), guides = "collect") +
  plot_annotation(title = "Trial effects by year", caption = "Exposure and background: log scale; share: logit scale. Each point one trial.") &
  theme(legend.position = "bottom")
ggsave(file.path(SV_OUT, "figures", paste0("trial_effects_", fit, ".png")), g, width = 9.5, height = 8, dpi = 220, bg = "white")
