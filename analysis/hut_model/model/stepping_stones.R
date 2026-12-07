# Stepping-stone log marginal likelihood of the hut-trial data given the bioassays, log p(y_hut | bioassays), for the
# hut model on HUT_OUT/model_data/<name>.rds. Powers t_k = ((k - 1) / K)^3, rung k = 1..K (K = 20); at each rung the
# posterior with every hut-trial likelihood to the power t_k (hut_model()'s weight) is sampled (fit_model.R's
# sampler, DRAWS = 600 draws per chain, seed 3000 + k), and log r_k = log mean exp((t_{k+1} - t_k) ll), ll the hut-trial
# log-likelihood of each draw (R/loglik.R's hut_ll()). SE by the delta method from each rung's variance / squared mean
# of the weights over the bulk ESS of ll. One rung per R process:
#   Rscript analysis/hut_model/model/stepping_stones.R <name> <k>   writes HUT_OUT/ml/rungs/<name>_<k>.csv
#   Rscript analysis/hut_model/model/stepping_stones.R <name>       sums the K rungs: HUT_OUT/ml/<name>.csv and
#                                                                   HUT_OUT/ml/steps_<name>.csv
# From the repository root, in a memory-capped scope (on a pod: launch_runpod.sh).
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
args <- commandArgs(TRUE); name <- args[1]; rung <- as.integer(args[2])
K <- 20L; DRAWS <- 600L   # rungs (also in launch_runpod.sh); draws per chain at each rung, of 4 chains (fit_model.R)
powers <- (0:K / K)^3
rung_file <- function(k) file.path(out_dir("ml", "rungs"), sprintf("%s_%02d.csv", name, k))
if (!is.na(rung)) {
  source(file.path(HUT, "..", "..", "R", "greta_setup.R"))
  start_greta(threads = 2)
  source(file.path(HUT, "model/fit_model.R"))
  t0 <- Sys.time()
  d <- readRDS(file.path(HUT_OUT, "model_data", paste0(name, ".rds")))
  m <- hut_model(d, weight = powers[rung])
  draws <- sample_hut_model(m, m$likelihood, starting_values[[name]], n_samples = DRAWS, seed = 3000 + rung)
  q <- draws_of(chains_of(draws), names(m$likelihood))
  ll_chains <- matrix(hut_ll(q, d), ncol = length(draws))   # iterations x chains
  ess <- posterior::ess_bulk(ll_chains)
  lw <- (powers[rung + 1] - powers[rung]) * as.vector(ll_chains)
  w <- exp(lw - max(lw))
  r <- data.frame(step = rung, power = powers[rung], next_power = powers[rung + 1], log_r = max(lw) + log(mean(w)),
                  se = sqrt(var(w) / mean(w)^2 / ess), ess = ess, rejections = numerical_rejections(draws),
                  rhat_ll = posterior::rhat(ll_chains), minutes = as.numeric(difftime(Sys.time(), t0, units = "mins")))
  print(r)
  write.csv(r, rung_file(rung), row.names = FALSE)
} else {
  steps <- do.call(rbind, lapply(seq_len(K), function(k) read.csv(rung_file(k))))
  write.csv(steps, file.path(out_dir("ml"), paste0("steps_", name, ".csv")), row.names = FALSE)
  res <- data.frame(model = name, K = K, draws = 4 * DRAWS, log_ml = sum(steps$log_r), se = sqrt(sum(steps$se^2)),
                    min_ess = min(steps$ess), rejections = sum(steps$rejections), max_rhat_ll = max(steps$rhat_ll),
                    minutes = sum(steps$minutes))
  write.csv(res, file.path(out_dir("ml"), paste0(name, ".csv")), row.names = FALSE)
  print(res)
}
