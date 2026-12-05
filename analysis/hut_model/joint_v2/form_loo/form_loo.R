# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# Integrated PSIS-LOO of each observation unit under the two Nash forms (no dual-AI arms, as in the
# form comparison's denominators), to see which units drive the log-logistic preference
suppressMessages({library(rstan); library(loo); library(tidyverse)})
V <- "/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/joint_v2"
options(mc.cores = 4)
d <- readRDS(file.path(V, "data_base.rds"))
model <- stan_model(file.path(V, "form_loo/form_loo.stan"))
fits <- map(c(loglogistic = 0L, logistic = 1L), function(form) {
  data <- c(d[setdiff(names(d), c("d1", "d2"))],
            list(theta_free = 0L, lambda_free = 0L, lambda_fixed = 0, form = form, use_dual = 0L, use_y1 = 1L,
                 ab_scale = 1, theta_sd = 3, M = 1000L))
  data$K <- 0L; data$trial_k <- integer(0); data$n2 <- integer(0); data$y2 <- integer(0)
  t0 <- Sys.time()
  fit <- sampling(model, data = data, chains = 4, iter = 2000, warmup = 1000, seed = 2026,
                  control = list(adapt_delta = 0.95, max_treedepth = 12), refresh = 0)
  cat(form, "minutes", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1),
      "divergent", sum(get_divergent_iterations(fit)), "\n")
  ll <- as.matrix(fit, pars = c("loo_pyr", "loo_group", "loo_linked"))
  ll[, colSums(ll != 0) > 0]
})
saveRDS(fits, file.path(V, "form_loo/loo_log_lik.rds"))
loos <- map(fits, ~ loo(.x, r_eff = NA))
units <- tibble(unit = colnames(fits$loglogistic),
                elpd_loglogistic = loos$loglogistic$pointwise[, "elpd_loo"],
                elpd_logistic = loos$logistic$pointwise[, "elpd_loo"],
                k_loglogistic = loos$loglogistic$diagnostics$pareto_k,
                k_logistic = loos$logistic$diagnostics$pareto_k) %>%
  mutate(diff = elpd_loglogistic - elpd_logistic)
write_csv(units, file.path(V, "form_loo/loo_units.csv"))
print(loo_compare(loos))
