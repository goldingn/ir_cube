# Savage-Dickey check of the stepping-stone evidence (2 Dec 2026). The nested scenarios are the free model with one
# parameter at 0 (reversion-only: theta_D = 0; superiority-only: lambda_D = 0), whose priors are independent of the
# rest and which enter only the treated arms, so the Bayes factor against the free model is the free posterior's
# density at 0 over the prior's: log BF = log p(x = 0 | y) - log p(x = 0), from the free fit's draws alone. Prior
# densities at 0: theta_D ~ half-normal(0, 1.5), 2 dnorm(0, 0, 1.5); lambda_D ~ uniform(0, 1), 1. Posterior density
# at the boundary 0 by a reflection kernel estimate (draws reflected about 0, Gaussian kernel, bandwidth bw.nrd0 of
# the reflected draws), with bandwidths x0.5 and x2 as a sensitivity check; Monte Carlo SE by bootstrap resamples of
# the fit's minimum effective sample size. Compared with the stepping-stone log BFs in ml/evidence.csv (theta_D prior
# scale 1.5). Writes ml/savage_dickey.csv and figures/savage_dickey.png.
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
source(file.path(HUT, "joint_v4/common.R"))
density_at_zero <- function(x, adjust = 1) {
  reflected <- c(x, -x)
  bw <- adjust * bw.nrd0(reflected)
  2 * mean(dnorm(reflected, 0, bw))
}
fits <- c(`With PBO arms` = "pbo_free_dual_free_psi0_free", `Without PBO arms` = "pbo_free_dual_free_psi0_free_drop_pbo1")
prior_at_zero <- c(`reversion-only` = 2 * dnorm(0, 0, 1.5), `superiority-only` = 1)
set.seed(20261202)
sd_est <- imap_dfr(fits, function(name, data) {
  fit <- readRDS(file.path(V4, "fits", paste0(name, ".rds")))
  draws <- list(`reversion-only` = fit$draws$theta[, 2], `superiority-only` = fit$draws$lambda[, 2])
  imap_dfr(draws, function(x, dual) {
    boot <- replicate(1000, log(density_at_zero(sample(x, round(fit$min_ess), replace = TRUE))))
    tibble(data = data, dual = dual,
           log_bf = log(density_at_zero(x)) - log(prior_at_zero[[dual]]),
           se_bf = sd(boot),
           log_bf_bw_half = log(density_at_zero(x, 0.5)) - log(prior_at_zero[[dual]]),
           log_bf_bw_double = log(density_at_zero(x, 2)) - log(prior_at_zero[[dual]]),
           near_zero = mean(x < 0.05))
  })
})
ss <- read_csv(file.path(V4, "ml", "evidence.csv"), show_col_types = FALSE) %>%
  filter(theta_scale == 1.5, dual %in% names(prior_at_zero), is.na(comparison)) %>%
  select(data, dual, log_bf_ss = log_bf, se_ss = se_bf)
out <- left_join(sd_est, ss, by = c("data", "dual"))
write_csv(out, file.path(V4, "ml", "savage_dickey.csv"))
print(out %>% mutate(across(where(is.double), ~ round(.x, 2))), width = 200)
labels <- c(`reversion-only` = "No advantage when susceptible", `superiority-only` = "Advantage irrespective of resistance")
fig_data <- bind_rows(
  transmute(out, data, dual, method = "Stepping stone", log_bf = log_bf_ss, se = se_ss),
  transmute(out, data, dual, method = "Savage-Dickey", log_bf, se = se_bf)) %>%
  mutate(scenario = factor(labels[dual], levels = rev(labels)))
fig <- ggplot(fig_data, aes(log_bf, scenario, colour = method)) +
  geom_vline(xintercept = 0, colour = grey(0.6), linewidth = 0.4) +
  geom_errorbar(aes(xmin = log_bf - 2 * se, xmax = log_bf + 2 * se), orientation = "y", width = 0.15,
                position = position_dodge(width = 0.4)) +
  geom_point(size = 2.4, position = position_dodge(width = 0.4)) +
  facet_wrap(~ data) +
  scale_colour_manual(values = c(`Stepping stone` = "#08519C", `Savage-Dickey` = "#E6550D"), name = NULL) +
  labs(x = "Log Bayes factor against the free model", y = NULL) +
  theme_classic(base_size = 11) +
  theme(legend.position = "bottom", strip.background = element_blank(),
        strip.text = element_text(face = "bold", size = 11))
ggsave(file.path(V4, "figures", "savage_dickey.png"), fig, width = 9, height = 3.4, dpi = 220, bg = "white")
