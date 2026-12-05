# (conditional-share copy of pod_ss.R: joint_cond.stan)
# Pod side (share_v1): stepping-stone log marginal likelihood of ALL hut arms (untreated, pyrethroid-only, PBO,
# dual-AI) given the own and nearby bioassays, log p(y_hut | bioassays, model), for joint_cond.stan on data/<name>.rds
# (joint_v5/stepping_stone.R's method, with the untreated arms tempered too). Powers t_k = (k / K)^3, k = 0..K; at
# each t_k < 1 the posterior with every hut arm's likelihood raised to t_k is sampled (4 chains, warmup + draws per
# chain), and log r_k = log mean exp((t_{k+1} - t_k) ll), ll the hut arms' log-likelihood per draw. SE by the delta
# method from each step's variance / squared mean of the weights over the bulk ESS of ll.
#   Rscript pod_ss.R <name> [K warmup draws seed]   (defaults 20 500 600 3000); writes ml/<name>.csv, ml/steps_<name>.csv
suppressMessages(library(rstan))
rstan_options(auto_write = TRUE)
args <- commandArgs(TRUE); name <- args[1]
num <- function(i, def) if (length(args) >= i) as.integer(args[i]) else def
K <- num(2, 20L); warmup <- num(3, 500L); draws <- num(4, 600L); seed <- num(5, 3000L)
mod <- stan_model("joint_cond.stan")
d <- readRDS(file.path("data", paste0(name, ".rds")))
powers <- (0:K / K)^3
tv <- c("temper_pyr", "temper_pbo", "temper_dual", "temper_untr")
llv <- c("ll_pyr", "ll_pbo", "ll_dual", "ll_untr")[unlist(d[tv]) > 0]
cat("arm groups in the ML:", llv, "\n")
dir.create("ml", showWarnings = FALSE)
t0 <- Sys.time()
steps <- do.call(rbind, lapply(seq_len(K), function(k) {
  t_k <- powers[k]
  # a temper of 0 in the data (e.g. temper_pbo = 0: PBO arms excluded) stays 0, and those arms leave the ML
  dk <- d; for (v in tv) dk[[v]] <- d[[v]] * t_k
  fit <- sampling(mod, data = dk, chains = 4, cores = 4, warmup = warmup, iter = warmup + draws, seed = seed + k,
                  control = list(adapt_delta = 0.95, max_treedepth = 12), refresh = 0)
  ll_chains <- Reduce(`+`, lapply(llv,
                                  function(v) rstan::extract(fit, pars = v, permuted = FALSE)[, , 1]))
  ll <- as.vector(ll_chains)
  ess <- rstan::ess_bulk(ll_chains)
  lw <- (powers[k + 1] - t_k) * ll
  m <- max(lw); w <- exp(lw - m)
  r <- data.frame(step = k, power = t_k, next_power = powers[k + 1], log_r = m + log(mean(w)),
                  se = sqrt(var(w) / mean(w)^2 / ess), ess = ess, divergent = sum(get_divergent_iterations(fit)),
                  rhat_ll = rstan::Rhat(ll_chains), minutes = as.numeric(difftime(Sys.time(), t0, units = "mins")))
  print(r); flush(stdout())
  write.table(r, file.path("ml", paste0("steps_", name, ".csv")), sep = ",", row.names = FALSE, col.names = k == 1,
              append = k > 1)
  r
}))
write.csv(steps, file.path("ml", paste0("steps_", name, ".csv")), row.names = FALSE)
res <- data.frame(model = name, K = K, draws = 4 * draws, log_ml = sum(steps$log_r), se = sqrt(sum(steps$se^2)),
                  min_ess = min(steps$ess), divergent = sum(steps$divergent), max_rhat_ll = max(steps$rhat_ll),
                  seed = seed, minutes = as.numeric(difftime(Sys.time(), t0, units = "mins")))
write.csv(res, file.path("ml", paste0(name, ".csv")), row.names = FALSE)
print(res)
