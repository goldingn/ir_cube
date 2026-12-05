# An independent Stan run of the main fit, on a RunPod pod (the local box is short of memory): the image has no
# rstan, so it is installed first (binaries from the image's dated posit snapshot), then joint_v4.stan (a copy of
# ../joint_v4/joint_v4.stan) is compiled and sampled with joint_v4/fit.R's settings (adapt_delta 0.95, max treedepth
# 12, 1000 warmup), 8 chains in parallel, a seed other than the saved fit's, and more draws, to check the reference
# the greta fits are compared with. Run from the job directory (stan_data_main.rds in data/).
#   Rscript stan_pod.R <seed> <draws per chain> <out>
args <- commandArgs(TRUE)
seed <- as.integer(args[1]); n_draws <- as.integer(args[2]); out <- args[3]
if (!requireNamespace("rstan", quietly = TRUE)) install.packages("rstan", Ncpus = 8)
suppressMessages(library(rstan))
t_compile <- Sys.time()
sm <- stan_model("joint_v4.stan")
cat(sprintf("compiled in %.1f min\n", as.numeric(difftime(Sys.time(), t_compile, units = "mins"))))
d <- readRDS("data/stan_data_main.rds")
t0 <- Sys.time()
fit <- sampling(sm, data = d, chains = 8, cores = 8, warmup = 1000, iter = 1000 + n_draws, seed = seed,
                control = list(adapt_delta = 0.95, max_treedepth = 12), refresh = 0)
minutes <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
main <- c("mu_bar", "m", "beta_year", "sigma_c", "sigma_b", "alpha", "delta0", "sigma_0", "sigma_eps0", "sigma_x",
          "sigma_epsx", "sigma_xi", "psi0", "psi1", "kappa", "theta", "lambda", "tau", "rho_h")
draws <- as.array(fit, pars = c(main, "lp__"))
summ <- summary(fit, pars = c(main, "lp__"))$summary
sampler <- get_sampler_params(fit, inc_warmup = FALSE)
saveRDS(list(draws = draws, summary = summ, minutes = minutes, saved_minutes = NA, same_as_saved = FALSE,
             leapfrogs = sum(sapply(sampler, function(s) sum(s[, "n_leapfrog__"]))),
             divergent = sum(sapply(sampler, function(s) sum(s[, "divergent__"])))), out)
cat(sprintf("%.1f min, 8 chains x %d draws, %d divergent, max Rhat %.3f, min n_eff %.0f\n", minutes, n_draws,
            sum(sapply(sampler, function(s) sum(s[, "divergent__"]))), max(summ[, "Rhat"]), min(summ[, "n_eff"])))
