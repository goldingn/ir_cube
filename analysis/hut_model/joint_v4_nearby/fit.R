# One joint_v4_nearby fit (copy of joint_v4/fit.R; options as common.R, incl. nearby_km, nearby_window, loc_slope).
# One joint_v4 fit. Arguments: PBO scenario, dual-AI scenario (reversion-only | superiority-only | free | churcher),
# psi0 (free | zero), warmup, draws per chain, seed, then any options as key=value (common.R: theta_scale_dual,
# concave, drop_pbo). Saves the main parameters' draws, a convergence summary and the timing under fits/
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
source(file.path(HUT, "joint_v4_nearby/common.R"))
args <- commandArgs(TRUE)
pbo <- args[1]; dual <- args[2]; psi0 <- args[3]
warmup <- as.integer(args[4]); draws <- as.integer(args[5]); seed <- as.integer(args[6])
opts <- parse_opts(args[-(1:6)])
name <- run_name(pbo, dual, psi0, opts)
rstan_options(auto_write = TRUE); options(mc.cores = 4)
model <- stan_model(file.path(NB, "joint_v4_nearby.stan"))
t0 <- Sys.time()
fit <- sampling(model, data = stan_data(pbo, dual, psi0_free = psi0 == "free", opts = opts), chains = 4,
                warmup = warmup, iter = warmup + draws, seed = seed,
                control = list(adapt_delta = 0.95, max_treedepth = 12), refresh = 0)
minutes <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
main <- c("mu_bar", "m", "beta_year", "sigma_c", "sigma_b", "alpha", "delta0", "sigma_0", "sigma_eps0", "sigma_x",
          "sigma_epsx", "sigma_xi", "psi0", "psi1", "gamma", "kappa", "theta", "lambda", "tau", "rho_h",
          if (opts$nearby_km > 0) "sigma_loc", if (opts$loc_slope == 1) "sigma_slope")
summ <- summary(fit)$summary
summ <- summ[!grepl("^(L24|L72|k)\\[", rownames(summ)), ]
dir.create(file.path(NB, "fits"), showWarnings = FALSE)
saveRDS(list(draws = rstan::extract(fit, pars = c(main, "k", "z_c", "z_rb", "z_r0", "z_rx", "z_eps0", "z_epsx", "z_xi",
                                                   "ll_pyr", "ll_pbo", "ll_dual")),
             minutes = minutes, divergent = sum(get_divergent_iterations(fit)),
             max_rhat = max(summ[, "Rhat"], na.rm = TRUE), min_ess = min(summ[, "n_eff"], na.rm = TRUE)),
        file.path(NB, "fits", paste0(name, ".rds")))
cat(name, sprintf(": %.1f min, %d divergent, max Rhat %.3f, min ESS %.0f\n", minutes,
                  sum(get_divergent_iterations(fit)), max(summ[, "Rhat"], na.rm = TRUE), min(summ[, "n_eff"], na.rm = TRUE)))
print(round(summ[grepl(paste0("^(", paste(main, collapse = "|"), ")(\\[|$)"), rownames(summ)),
                 c("mean", "2.5%", "97.5%", "n_eff", "Rhat")], 3))
