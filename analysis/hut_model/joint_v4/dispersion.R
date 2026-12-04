# Dispersion of the hut data against the model's, across the range of hut mortality (1 Dec 2026).
# For each arm, the predictive mean and SD of its mortality at its last printed timepoint:
#   out of sample  each population a new population at a new site, given its bioassays (predict.R)
#   in sample      the fitted resistance, trial and arm effects, so only the beta-binomial sampling (rho_h) and
#                  parameter uncertainty remain
# Standardised residual z = (observed - predictive mean) / predictive SD. Within bins of predictive mean mortality,
# the root mean square of z is 1 if the data spread as the model expects (above 1: data more dispersed than the
# model; below 1: less). Intervals: 95% of the same statistic over B replicate datasets drawn from the model
# (whole datasets, so within-trial correlation is kept). Argument: fit name in fits/ or label=path (default the
# free model).
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
source(file.path(HUT, "joint_v4/predict.R"))
set.seed(2026)
name <- c(commandArgs(TRUE), "pbo_free_dual_free_psi0_free")[1]
B <- 1000
dispersion <- function(X, label) {
  Mm <- 1 - sweep(X, 2, arms$n, "/")
  mu <- colMeans(Mm); sdv <- apply(Mm, 2, sd)
  bin <- cut(mu, unique(quantile(mu, 0:6 / 6)), include.lowest = TRUE)
  rms <- function(m) tapply(((m - mu) / sdv)^2, bin, function(v) sqrt(mean(v)))
  rep <- vapply(sample(n_draws, B, replace = TRUE), function(s) rms(Mm[s, ]), numeric(nlevels(bin)))
  n_bin <- as.vector(table(bin)); mean_bin <- as.vector(tapply(mu, bin, mean)); rms_obs <- as.vector(rms(1 - x_obs / arms$n))
  tibble(check = label, bin_range = levels(bin), arms = n_bin, mean_mortality = mean_bin, rms_data = rms_obs,
         lo = apply(rep, 1, quantile, 0.025), hi = apply(rep, 1, quantile, 0.975))
}
d <- read_fit(name)
res <- bind_rows(dispersion(predict_arms(d), "Out of sample (new trial)"),
                 dispersion(predict_arms(d, fixed = c("k", "bg", "ex", "xi")), "In sample (fitted effects)")) %>%
  mutate(check = factor(check, levels = c("Out of sample (new trial)", "In sample (fitted effects)")))
print(res %>% mutate(across(where(is.double), ~ round(.x, 2))))
write_csv(res, file.path(V4, "ppc", "dispersion.csv"))
fig <- ggplot(res, aes(mean_mortality, rms_data)) +
  geom_hline(yintercept = 1, linetype = "22", colour = grey(0.4)) +
  geom_linerange(aes(ymin = lo, ymax = hi), colour = "#9ECAE1", linewidth = 3) +
  geom_point(colour = "#08519C", size = 2.4) +
  facet_wrap(~ check) +
  scale_x_continuous(labels = scales::percent, limits = c(0, 1)) +
  labs(x = "Predicted hut mortality (bin mean)", y = "Data spread relative to model") +
  theme_classic(base_size = 11) +
  theme(strip.background = element_blank(), strip.text = element_text(face = "bold", size = 11))
ggsave(file.path(V4, "ppc", "dispersion.png"), fig, width = 9, height = 4, dpi = 220, bg = "white")
