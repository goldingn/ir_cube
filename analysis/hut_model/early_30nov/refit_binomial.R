# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# Their dual-AI model with binomial sampling (MINT's era: their Stan model
# binomial_fit_nets.stan, as distributed), on the 26 recovered trials
suppressMessages({library(rstan); library(tidyverse)})
D <- "/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai"
repo <- "/home/nick/ir_cube_checks/2026-11-30_epi_impact/nash_replicate/Mosq-Net-Efficacy"
rstan_options(auto_write = FALSE)
data <- read_csv(file.path(D, "churcher2024_dual_ai_data_both_arms.csv"), show_col_types = FALSE)
fit <- stan(file.path(D, "binomial_fit_nets_newsyntax.stan"),  # their model, array syntax converted only
            data = list(N = nrow(data), n_t = data$n, d_t = data$d, x = data$x),
            chains = 4, iter = 2000, warmup = 1000, seed = 2026, refresh = 0)
saveRDS(fit, file.path(D, "fits/binomial.rds"))
s <- rstan::extract(fit)
g2 <- rstan::extract(readRDS(file.path(repo, "stan model outputs/ento_g2_benefit_Apr2022data.RDS")))
q <- function(v) sprintf("%.2f (%.2f to %.2f)", median(v), quantile(v, .025), quantile(v, .975))
cat("binomial refit, 26 trials: alpha1", q(s$alpha1), " alpha2", q(s$alpha2), "\n")
cat("MINT-era fit (April 2022 data): alpha1", q(g2$alpha1), " alpha2", q(g2$alpha2), "\n")
cat("divergent", sum(get_divergent_iterations(fit)), " max Rhat", round(max(summary(fit)$summary[c("alpha1","alpha2"), "Rhat"]), 3), "\n")
