# Stepping-stone log marginal likelihood of the hut-trial data given the bioassays, log p(y_hut | bioassays), for the
# hut model on HUT_OUT/stan_data/<name>.rds (on the box, or on a pod: launch_runpod.sh). Powers t_k = (k / K)^3,
# k = 0..K; at each t_k < 1 the posterior with every hut-trial log-likelihood raised to t_k (Stan data temper) is
# sampled (4 chains, warm-up + draws per chain), and log r_k = log mean exp((t_{k+1} - t_k) ll), ll the hut-trial
# log-likelihood per draw (PBO arms weighted by temper_pbo). SE by the delta method from each step's variance / squared
# mean of the weights over the bulk ESS of ll.
#   Rscript analysis/hut_model/model/stepping_stones.R <name> [K warmup draws seed]   (defaults 20 500 600 3000)
#   writes HUT_OUT/ml/<name>.csv and steps_<name>.csv
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "model/stan_model.R"))
args <- commandArgs(TRUE); name <- args[1]
num <- function(i, def) if (length(args) >= i) as.integer(args[i]) else def
K <- num(2, 20L); warmup <- num(3, 500L); draws <- num(4, 600L); seed <- num(5, 3000L)
mod <- hut_stan_model()
d <- readRDS(file.path(HUT_OUT, "stan_data", paste0(name, ".rds")))
ml <- out_dir("ml")
powers <- (0:K / K)^3
# the hut-trial log-likelihood of each draw (iterations x chains)
hut_ll <- function(fit) {
  ll <- function(v) apply(rstan::extract(fit, pars = v, permuted = FALSE), c(1, 2), sum)
  ll("ll_pyr") + ll("ll_dual") + ll("ll_untr") + d$temper_pbo * ll("ll_pbo") +
    (if (d$NF > 0) ll("ll_fed_i") else 0) + (if (d$ND > 0) ll("ll_det_i") else 0)
}
t0 <- Sys.time()
steps <- do.call(rbind, lapply(seq_len(K), function(k) {
  t_k <- powers[k]
  dk <- d; dk$temper <- t_k
  fit <- sampling(mod, data = dk, chains = 4, cores = 4, warmup = warmup, iter = warmup + draws, seed = seed + k,
                  control = list(adapt_delta = 0.95, max_treedepth = 12), refresh = 0)
  ll_chains <- hut_ll(fit)
  ll <- as.vector(ll_chains)
  ess <- rstan::ess_bulk(ll_chains)
  lw <- (powers[k + 1] - t_k) * ll
  m <- max(lw); w <- exp(lw - m)
  r <- data.frame(step = k, power = t_k, next_power = powers[k + 1], log_r = m + log(mean(w)),
                  se = sqrt(var(w) / mean(w)^2 / ess), ess = ess, divergent = sum(get_divergent_iterations(fit)),
                  rhat_ll = rstan::Rhat(ll_chains), minutes = as.numeric(difftime(Sys.time(), t0, units = "mins")))
  print(r); flush(stdout())
  write.table(r, file.path(ml, paste0("steps_", name, ".csv")), sep = ",", row.names = FALSE, col.names = k == 1,
              append = k > 1)
  r
}))
write.csv(steps, file.path(ml, paste0("steps_", name, ".csv")), row.names = FALSE)
res <- data.frame(model = name, K = K, draws = 4 * draws, log_ml = sum(steps$log_r), se = sqrt(sum(steps$se^2)),
                  min_ess = min(steps$ess), divergent = sum(steps$divergent), max_rhat_ll = max(steps$rhat_ll),
                  seed = seed, minutes = as.numeric(difftime(Sys.time(), t0, units = "mins")))
write.csv(res, file.path(ml, paste0(name, ".csv")), row.names = FALSE)
print(res)
