# (stage 2 e-test copy of ../../runpod/pod_fit.R: nearby_v2e.stan, sigma_e and e saved)
# Pod side: fit nearby_v2e.stan to each named Stan data file (data/<name>.rds), one after another, 4 chains in
# parallel, 1000 warmup + 1000 draws, adapt_delta 0.95 (env WARM, DRAWS, ADAPT override: the refits); saves fits/<name>.rds: draws of the parameters the box-side
# analysis needs (analyse.R) and sampler diagnostics.   Rscript pod_fit.R <name> ...
for (p in c("rstan")) if (!requireNamespace(p, quietly = TRUE)) install.packages(p, Ncpus = 8)
suppressMessages(library(rstan))
rstan_options(auto_write = TRUE)
mod <- stan_model("nearby_v2e.stan")
WARM <- as.integer(Sys.getenv("WARM", "1000")); DRAWS <- as.integer(Sys.getenv("DRAWS", "1000"))
ADAPT <- as.numeric(Sys.getenv("ADAPT", "0.95"))
for (name in commandArgs(TRUE)) {
  d <- readRDS(file.path("data", paste0(name, ".rds")))
  t0 <- Sys.time()
  seed <- 1 + sum(utf8ToInt(name))
  f <- sampling(mod, data = d, chains = 4, cores = 4, warmup = WARM, iter = WARM + DRAWS, seed = seed, init = 0.5,
                control = list(adapt_delta = ADAPT, max_treedepth = 12), refresh = 0,
                pars = c("mu", "beta", "m", "a", "b", "c", "sigma_a", "sigma_g", "sigma_c", "sigma_d", "sigma_e", "e", "z_d"))
  sp <- get_sampler_params(f, inc_warmup = FALSE)
  mon <- monitor(as.array(f), warmup = 0, print = FALSE)
  # free_s = 0 sites have a = b = 0 exactly: their Rhat/ESS are NA and dropped by na.rm
  diag <- data.frame(name = name, warmup = WARM, draws = DRAWS, adapt_delta = ADAPT, secs = as.numeric(difftime(Sys.time(), t0, units = "secs")), seed = seed,
                     divergences = sum(sapply(sp, function(x) sum(x[, "divergent__"]))),
                     treedepth_hits = sum(sapply(sp, function(x) sum(x[, "treedepth__"] >= 12))),
                     max_rhat = max(mon[, "Rhat"], na.rm = TRUE), min_bulk_ess = min(mon[, "Bulk_ESS"], na.rm = TRUE),
                     min_tail_ess = min(mon[, "Tail_ESS"], na.rm = TRUE),
                     worst_rhat_par = rownames(mon)[which.max(mon[, "Rhat"])])
  dr <- rstan::extract(f, pars = c("mu", "beta", "m", "a", "b", "c", "sigma_a", "sigma_g", "sigma_c", "sigma_d", "sigma_e", "e"))
  saveRDS(list(draws = dr, diag = diag), file.path("fits", paste0(name, ".rds")))
  cat(format(Sys.time()), name, paste(names(diag)[-1], unlist(diag[-1]), collapse = " "), "\n")
}
