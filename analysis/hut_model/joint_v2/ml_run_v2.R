# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# One marginal-likelihood run, as joint/ml/ml_run.R, on the joint_v2 data:
# sample, then bridge sampling (bridgesampling). Arguments: model (joint |
# churcher), form (loglogistic | logistic; ignored for churcher), scenario
# (B-F; ignored for churcher), use_dual (0 | 1), prior (base | narrow | wide:
# the dual-AI parameters' prior SD), iter, reps (bridge-sampling repetitions),
# results file. Joint runs with use_dual 1 also save the posterior draws of
# the curve and dual-AI parameters (fits/draws_<form>_<scenario>.rds)
suppressMessages({library(rstan); library(bridgesampling); library(tidyverse)})
args <- commandArgs(TRUE)
model_name <- args[1]; form <- args[2]; scenario <- args[3]
use_dual <- as.integer(args[4]); prior <- args[5]; iter <- as.integer(args[6])
reps <- if (length(args) > 6) as.integer(args[7]) else 1L
results_file <- if (length(args) > 7) args[8] else "ml_results.csv"
# optional: data variant, data_<variant>.rds (default base)
data_variant <- if (length(args) > 8) args[9] else "base"
# optional: bridge-sampling method (default normal) and sampling seed
bs_method <- if (length(args) > 9) args[10] else "normal"
seed <- if (length(args) > 10) as.integer(args[11]) else 2026L
# optional: "reduced" denominator (use_dual 0): leave out the parameters that are then prior-only and
# independent of the data (the dual-AI arms' zeta, theta_0, lambda); their proper priors integrate to 1, so
# the marginal likelihood is the same, with 53 fewer dimensions for bridge sampling
reduced <- length(args) > 11 && args[12] == "reduced"
V <- "/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/joint_v2"
rstan_options(auto_write = TRUE)
options(mc.cores = 4)
d <- readRDS(file.path(V, paste0("data_", data_variant, ".rds")))
if (model_name == "joint") {
  flags <- switch(scenario,
    F = list(theta_free = 1, lambda_free = 1, lambda_fixed = 0),
    B = list(theta_free = 0, lambda_free = 0, lambda_fixed = 1),
    C = list(theta_free = 0, lambda_free = 1, lambda_fixed = 0),
    D = list(theta_free = 1, lambda_free = 0, lambda_fixed = 1),
    E = list(theta_free = 1, lambda_free = 0, lambda_fixed = 0))
  data <- c(d[setdiff(names(d), c("d1", "d2"))], flags,
            list(form = as.integer(form == "logistic"), use_dual = use_dual, use_y1 = 1L, ab_scale = 1,
                 theta_sd = c(base = 3, narrow = 1, wide = 10)[[prior]]))
  if (reduced) {
    stopifnot(use_dual == 0)
    data$K <- 0L; data$trial_k <- integer(0); data$n2 <- integer(0); data$y2 <- integer(0)
    data$theta_free <- 0L; data$lambda_free <- 0L
  }
  model <- stan_model(file.path(V, "joint_v2.stan"))
} else {
  data <- list(J = d$J, n1 = d$n1, y1 = d$d1, K = d$K, trial_k = d$trial_k, n2 = d$n2, y2 = d$d2,
               use_dual = use_dual, beta_sd = c(base = 10, narrow = 3, wide = 30)[[prior]])
  model <- stan_model(file.path(V, "churcher_ind_v2.stan"))
  form <- "-"; scenario <- "Churcher"
}
t0 <- Sys.time()
fit <- sampling(model, data = data, chains = 4, iter = iter, warmup = 1000, seed = seed,
                control = list(adapt_delta = 0.95, max_treedepth = 12), refresh = 0)
if (model_name == "joint" && use_dual == 1) {
  s <- rstan::extract(fit, pars = c("a", "b", "theta_0", "lambda", "tau", "sigma", "sigma_h", "sigma_b", "mu_v",
                                    "sigma_v", "delta", "m1_grid", "m2_grid", "Delta", "logit_w"))
  thin <- seq(1, length(s$a), by = 8)
  s$Delta <- s$Delta[thin, ]; s$logit_w <- s$logit_w[thin, ]
  dir.create(file.path(V, "fits"), showWarnings = FALSE)
  saveRDS(s, file.path(V, "fits", paste0("draws_", form, "_", scenario, "_", prior, if (data_variant != "base") paste0("_", data_variant), ".rds")))
}
bs <- bridge_sampler(fit, silent = TRUE, cores = 4, repetitions = reps, method = bs_method)
err <- error_measures(bs)
summ <- summary(fit)$summary; summ <- summ[!startsWith(rownames(summ), "k_grid"), ]
row <- tibble(model = model_name, form = form, scenario = scenario, use_dual = use_dual, prior = prior,
              logml = mean(bs$logml), logml_sd = if (reps > 1) sd(bs$logml) else NA_real_,
              percentage_error = if (reps > 1) NA_character_ else err$percentage,
              divergent = sum(get_divergent_iterations(fit)),
              max_rhat = max(summ[, "Rhat"], na.rm = TRUE), min_ess = min(summ[, "n_eff"], na.rm = TRUE),
              draws = (iter - 1000) * 4, minutes = as.numeric(difftime(Sys.time(), t0, units = "mins")),
              finished = format(Sys.time(), "%Y-%m-%d %H:%M %Z"))
out <- file.path(V, "ml", results_file)
write_csv(row, out, append = file.exists(out))
print(row)
