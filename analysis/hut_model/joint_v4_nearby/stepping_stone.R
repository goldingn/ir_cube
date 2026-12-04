# joint_v4_nearby copy of joint_v4/stepping_stone.R (options as common.R, incl. nearby_km, nearby_window, loc_slope;
# the nearby bioassays are never tempered: they are part of the conditioning data, like the trials' own bioassays).
# Stepping-stone estimate of the conditional marginal likelihood of some hut arms (unused and field-aged) given all
# other data, log p(y_target | rest, scenario). Arguments: PBO scenario, dual-AI scenario, psi0 (free | zero), which
# arms to temper (pbo | dual | treated: all pyrethroid-only, PBO and dual-AI arms), number of steps, warmup, draws
# per chain per step, seed, then any options as key=value (common.R). A scenario of one net type changes only that type's arms, so their conditional marginal
# likelihoods give the Bayes factors between its scenarios; psi0 and the churcher scenario (which fixes the pyrethroid
# curve) enter every treated arm, so comparisons involving them temper them all.
# Powers t_k = (k / K)^3, k = 0..K; at each t_k < 1 the posterior with the target arms' likelihood raised to t_k is
# sampled, and log r_k = log mean exp((t_{k+1} - t_k) ll), with ll the target arms' full log-likelihood per draw.
# The estimate is the sum of the log r_k; its SE, by the delta method, from each step's ratio of the variance to the
# squared mean of the weights over the effective draws (bulk ESS of ll).
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
source(file.path(HUT, "joint_v4_nearby/common.R"))
args <- commandArgs(TRUE)
pbo <- args[1]; dual <- args[2]; psi0 <- args[3]; target <- args[4]
K <- as.integer(args[5]); warmup <- as.integer(args[6]); draws <- as.integer(args[7]); seed <- as.integer(args[8])
opts <- parse_opts(args[-(1:8)])
rstan_options(auto_write = TRUE); options(mc.cores = 4)
model <- stan_model(file.path(NB, "joint_v4_nearby.stan"))
tempered <- switch(target, pbo = "pbo", dual = "dual", treated = c("pyr", "pbo", "dual"))
powers <- (0:K / K)^3
steps <- map_dfr(seq_len(K), function(k) {
  t_k <- powers[k]
  temper <- function(type) if (type %in% tempered) t_k else 1
  data <- stan_data(pbo, dual, psi0_free = psi0 == "free", temper_pyr = temper("pyr"), temper_pbo = temper("pbo"),
                    temper_dual = temper("dual"), opts = opts)
  fit <- sampling(model, data = data, chains = 4, warmup = warmup, iter = warmup + draws, seed = seed + k,
                  control = list(adapt_delta = 0.95, max_treedepth = 12), refresh = 0)
  ll_chains <- Reduce(`+`, map(paste0("ll_", tempered), ~ rstan::extract(fit, pars = .x, permuted = FALSE)[, , 1]))
  ll <- as.vector(ll_chains)
  ess <- rstan::ess_bulk(ll_chains)
  lw <- (powers[k + 1] - t_k) * ll
  m <- max(lw); w <- exp(lw - m)
  tibble(step = k, power = t_k, next_power = powers[k + 1], log_r = m + log(mean(w)),
         se = sqrt(var(w) / mean(w)^2 / ess), ess = ess, divergent = sum(get_divergent_iterations(fit)),
         rhat_ll = rstan::Rhat(ll_chains))
})
res <- tibble(run = run_name(pbo, dual, psi0, opts), pbo, dual, psi0, target, K, draws = 4 * draws, log_ml = sum(steps$log_r), se = sqrt(sum(steps$se^2)),
              min_ess = min(steps$ess), divergent = sum(steps$divergent), max_rhat_ll = max(steps$rhat_ll),
              finished = format(Sys.time(), "%Y-%m-%d %H:%M %Z"))
dir.create(file.path(NB, "ml"), showWarnings = FALSE)
res$seed <- seed
tag <- paste(run_name(pbo, dual, psi0, opts), target, seed, sep = "_")
write_csv(res, file.path(NB, "ml", paste0("ss_", tag, ".csv")))
write_csv(steps %>% mutate(pbo, dual, psi0, target, seed), file.path(NB, "ml", paste0("steps_", tag, ".csv")))
print(res); print(steps)
