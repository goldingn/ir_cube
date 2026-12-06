# Stepping-stone log marginal likelihood of the hut arms given the bioassays, log p(y_hut | bioassays, model), for a
# greta hut model (model.R), by the method of the Stan runs (share_v1's pod_ss_cond.R): powers t_k = (k / K)^3,
# k = 0..K; at each t_k < 1 the posterior with the hut arms' likelihood to the power t_k (model.R's weight) is
# sampled (4 chains, warmup + draws per chain; greta's hmc(), L drawn from Lmin:Lmax every 10 iterations), and
# log r_k = log mean exp((t_{k+1} - t_k) ll), ll the hut arms' log-likelihood per draw (hut_loglik()). SE by the
# delta method from each step's variance / squared mean of the weights over the bulk ESS of ll. Run from a job
# directory with frozen copies of model.R, stepping_stone.R, greta_setup.R and data/<fit>.rds (launch_job.sh).
#   Rscript stepping_stone.R <fit> <k_form> <Lmin> <Lmax> <threads> [K warmup draws seed [step]]   (defaults 20 500 600 3000)
# Writes steps.csv (a row appended after each step) and, once all K steps are there, ml.csv. Steps already in
# steps.csv are skipped (so a run resumes); with [step], only that step is run (run_steps.sh runs each step in a new R
# process: rebuilding the model in one session grew it by about 0.3 GB a step).
args <- commandArgs(TRUE)
fit_name <- args[1]; k_form <- args[2]
Lmin <- as.integer(args[3]); Lmax <- as.integer(args[4]); threads <- as.integer(args[5])
num <- function(i, def) if (length(args) >= i) as.integer(args[i]) else def
K <- num(6, 20L); warmup <- num(7, 500L); n_draws <- num(8, 600L); seed <- num(9, 3000L)
only_step <- num(10, NA)
source("greta_setup.R")
start_greta(threads = threads)
source("model.R")
d <- readRDS(file.path("data", paste0(fit_name, ".rds")))
powers <- (0:K / K)^3
steps <- if (file.exists("steps.csv")) read.csv("steps.csv") else NULL
for (k in seq_len(K)) {
  if (k %in% steps$step || (!is.na(only_step) && k != only_step)) next
  t_step <- Sys.time()
  t_k <- powers[k]
  built <- build_hut_model(d, k_form, weight = t_k)
  set.seed(seed + k)
  draws <- mcmc(built$model, sampler = hmc(Lmin = Lmin, Lmax = Lmax), chains = 4, warmup = warmup,
                n_samples = n_draws, pb_update = 10L, verbose = FALSE)
  # one mcmc list, per chain the columns of L72 (A), lf (A) and rho_h, side by side
  hut <- calculate(built$L72, built$lf, built$rho_h, values = draws)
  stopifnot(ncol(hut[[1]]) == 2 * d$A + 1)
  # ll per draw, chains as columns
  ll_chains <- sapply(seq_along(hut), function(ch) {
    x <- as.matrix(hut[[ch]])
    hut_loglik(d, x[, seq_len(d$A), drop = FALSE], x[, d$A + seq_len(d$A), drop = FALSE], x[, 2 * d$A + 1])
  })
  ll <- as.vector(ll_chains)
  saveRDS(ll_chains, sprintf("ll_step%02d.rds", k))
  if (anyNA(ll)) saveRDS(hut, sprintf("hut_step%02d_with_NA.rds", k))   # to trace a non-finite log-likelihood
  ess <- posterior::ess_bulk(ll_chains)
  lw <- (powers[k + 1] - t_k) * ll
  m <- max(lw); w <- exp(lw - m)
  sampler <- attr(draws, "model_info")$samplers[[1]]
  r <- data.frame(step = k, power = t_k, next_power = powers[k + 1], log_r = m + log(mean(w)),
                  se = sqrt(var(w) / mean(w)^2 / ess), ess = ess,
                  rejections = sampler$numerical_rejections, rhat_ll = posterior::rhat(ll_chains),
                  minutes = as.numeric(difftime(Sys.time(), t_step, units = "mins")))   # this step's
  print(r); flush(stdout())
  write.table(r, "steps.csv", sep = ",", row.names = FALSE, col.names = !file.exists("steps.csv"),
              append = file.exists("steps.csv"))
  steps <- rbind(steps, r)
}
if (!all(seq_len(K) %in% steps$step)) quit(save = "no")
steps <- steps[order(steps$step), ]
res <- data.frame(model = fit_name, K = K, draws = 4 * n_draws, log_ml = sum(steps$log_r), se = sqrt(sum(steps$se^2)),
                  min_ess = min(steps$ess), rejections = sum(steps$rejections), max_rhat_ll = max(steps$rhat_ll),
                  seed = seed, minutes = sum(steps$minutes))
write.csv(res, "ml.csv", row.names = FALSE)
print(res)
