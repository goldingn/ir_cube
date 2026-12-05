# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# joint_v5_nearby copy of joint_v5/stepping_stone.R (options as common.R, incl. nearby_km, nearby_window, loc_slope;
# the nearby bioassays are never tempered: they are conditioning data, like the trials' own bioassays).
# Stepping-stone estimate of the conditional marginal likelihood of the treated hut arms (pyrethroid-only, PBO and
# dual-AI, unused and field-aged) given the untreated arms and the bioassays, log p(y_treated | rest, model), for one
# joint_v5 model (as joint_v4/stepping_stone.R). Arguments: number of steps, warmup, draws per chain per step, seed,
# then options as key=value (common.R: ell_dual, drop_pbo, pyr_form).
# Powers t_k = (k / K)^3, k = 0..K; at each t_k < 1 the posterior with the treated arms' likelihood raised to t_k is
# sampled, and log r_k = log mean exp((t_{k+1} - t_k) ll), with ll the treated arms' full log-likelihood per draw.
# The estimate is the sum of the log r_k; its SE, by the delta method, from each step's ratio of the variance to the
# squared mean of the weights over the effective draws (bulk ESS of ll). Appends to ml/evidence.csv.
source("/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/joint_v5_nearby/common.R")
args <- commandArgs(TRUE)
K <- as.integer(args[1]); warmup <- as.integer(args[2]); draws <- as.integer(args[3]); seed <- as.integer(args[4])
opts <- parse_opts_v5(args[-(1:4)])
rstan_options(auto_write = TRUE); options(mc.cores = 4)
model <- stan_model(file.path(V5, "joint_v5_nearby.stan"))
powers <- (0:K / K)^3
steps <- map_dfr(seq_len(K), function(k) {
  t_k <- powers[k]
  fit <- sampling(model, data = stan_data_v5(opts, temper_pyr = t_k, temper_pbo = t_k, temper_dual = t_k),
                  chains = 4, warmup = warmup, iter = warmup + draws, seed = seed + k,
                  control = list(adapt_delta = 0.95, max_treedepth = 12), refresh = 0)
  ll_chains <- Reduce(`+`, map(c("ll_pyr", "ll_pbo", "ll_dual"),
                               ~ rstan::extract(fit, pars = .x, permuted = FALSE)[, , 1]))
  ll <- as.vector(ll_chains)
  ess <- rstan::ess_bulk(ll_chains)
  lw <- (powers[k + 1] - t_k) * ll
  m <- max(lw); w <- exp(lw - m)
  tibble(step = k, power = t_k, next_power = powers[k + 1], log_r = m + log(mean(w)),
         se = sqrt(var(w) / mean(w)^2 / ess), ess = ess, divergent = sum(get_divergent_iterations(fit)),
         rhat_ll = rstan::Rhat(ll_chains))
})
res <- tibble(run = run_name_v5(opts), K, draws = 4 * draws, log_ml = sum(steps$log_r), se = sqrt(sum(steps$se^2)),
              min_ess = min(steps$ess), divergent = sum(steps$divergent), max_rhat_ll = max(steps$rhat_ll),
              seed = seed, finished = format(Sys.time(), "%Y-%m-%d %H:%M %Z"))
dir.create(file.path(V5, "ml"), showWarnings = FALSE)
write_csv(res, file.path(V5, "ml", "evidence.csv"), append = file.exists(file.path(V5, "ml", "evidence.csv")))
write_csv(steps, file.path(V5, "ml", paste0("steps_", run_name_v5(opts), "_seed", seed, ".csv")))
print(res)
