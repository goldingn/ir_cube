# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# Stepping-stone estimate of the conditional marginal likelihood of one net type's arms given all other
# data, log p(y_t | rest, scenario), for one fit's scenarios. Arguments: form, PBO scenario, dual-AI scenario,
# which net type to temper (pbo | dual), number of steps, warmup, draws per chain per step, seed.
# Powers t_k = (k / K)^3, k = 0..K; at each t_k < 1 the posterior with that net type's arm likelihood raised
# to t_k is sampled, and log r_k = log mean exp((t_{k+1} - t_k) ll), with ll that net type's full
# log-likelihood per draw. The estimate is the sum of the log r_k; its SE, by the delta method, from each
# step's ratio of the variance to the squared mean of the weights over the effective draws (ESS of ll).
source("/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/joint_v3/common.R")
args <- commandArgs(TRUE)
form <- args[1]; pbo <- args[2]; dual <- args[3]; target <- args[4]
K <- as.integer(args[5]); warmup <- as.integer(args[6]); draws <- as.integer(args[7]); seed <- as.integer(args[8])
rstan_options(auto_write = TRUE); options(mc.cores = 4)
model <- stan_model(file.path(V3, "joint_v3.stan"))
powers <- (0:K / K)^3
steps <- map_dfr(seq_len(K), function(k) {
  t_k <- powers[k]
  data <- stan_data(form, pbo, dual, temper_pbo = if (target == "pbo") t_k else 1,
                    temper_dual = if (target == "dual") t_k else 1)
  fit <- sampling(model, data = data, chains = 4, warmup = warmup, iter = warmup + draws, seed = seed + k,
                  control = list(adapt_delta = 0.95, max_treedepth = 12), refresh = 0)
  ll <- rstan::extract(fit, pars = paste0("ll_", target))[[1]]
  ess <- rstan::summary(fit, pars = paste0("ll_", target))$summary[, "n_eff"]
  lw <- (powers[k + 1] - t_k) * ll
  m <- max(lw); w <- exp(lw - m)
  tibble(step = k, power = t_k, next_power = powers[k + 1], log_r = m + log(mean(w)),
         se = sqrt(var(w) / mean(w)^2 / ess), ess = ess, divergent = sum(get_divergent_iterations(fit)),
         rhat_ll = rstan::summary(fit, pars = paste0("ll_", target))$summary[, "Rhat"])
})
res <- tibble(form, pbo, dual, target, K, draws = 4 * draws, log_ml = sum(steps$log_r), se = sqrt(sum(steps$se^2)),
              min_ess = min(steps$ess), divergent = sum(steps$divergent), max_rhat_ll = max(steps$rhat_ll),
              finished = format(Sys.time(), "%Y-%m-%d %H:%M %Z"))
dir.create(file.path(V3, "ml"), showWarnings = FALSE)
res$seed <- seed
tag <- paste(form, "pbo", pbo, "dual", dual, target, seed, sep = "_")
write_csv(res, file.path(V3, "ml", paste0("ss_", tag, ".csv")))
write_csv(steps %>% mutate(form, pbo, dual, target, seed), file.path(V3, "ml", paste0("steps_", tag, ".csv")))
print(res); print(steps)
