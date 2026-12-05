# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# One joint_v5_nearby fit (copy of joint_v5/fit.R; options as common.R, incl. nearby_km, nearby_window, loc_slope).
# One joint_v5 fit. Arguments: warmup, draws per chain, seed, then options as key=value (common.R: ell_dual,
# drop_pbo, pyr_form, phi_region). Saves the main parameters' draws, a convergence summary and the timing under fits/
source("/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/joint_v5_nearby/common.R")
args <- commandArgs(TRUE)
warmup <- as.integer(args[1]); draws <- as.integer(args[2]); seed <- as.integer(args[3])
opts <- parse_opts_v5(args[-(1:3)])
name <- run_name_v5(opts)
rstan_options(auto_write = TRUE); options(mc.cores = 4)
model <- stan_model(file.path(V5, "joint_v5_nearby.stan"))
t0 <- Sys.time()
fit <- sampling(model, data = stan_data_v5(opts), chains = 4, warmup = warmup, iter = warmup + draws, seed = seed,
                control = list(adapt_delta = 0.95, max_treedepth = 12), refresh = 0)
minutes <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
main <- c("mu_bar", "m", "beta_year", "sigma_c", "sigma_b", "alpha", "delta0", "sigma_0", "sigma_eps0", "sigma_x",
          "sigma_epsx", "sigma_xi", "eta0", "eta1", "eta_chl", "phi", "ell_B", "ell_D", "T_half", "kappa", "rho_h",
          if (opts$pyr_form == 3) c("a_probit", "b_probit"), if (opts$phi_region == 1) "phi_E",
          if (opts$nearby_km > 0) "sigma_loc", if (opts$nearby_km > 0 && opts$loc_slope == 1) "sigma_slope")
summ <- summary(fit)$summary
summ <- summ[!grepl("^(L24|L72|k)\\[", rownames(summ)), ]
saveRDS(list(draws = rstan::extract(fit, pars = c(main, "k", "z_c", "z_rb", "z_r0", "z_rx", "z_eps0", "z_epsx", "z_xi",
                                                   "ll_pyr", "ll_pbo", "ll_dual")),
             minutes = minutes, divergent = sum(get_divergent_iterations(fit)),
             max_rhat = max(summ[, "Rhat"], na.rm = TRUE), min_ess = min(summ[, "n_eff"], na.rm = TRUE)),
        file.path(V5, "fits", paste0(name, ".rds")))
cat(name, sprintf(": %.1f min, %d divergent, max Rhat %.3f, min ESS %.0f\n", minutes,
                  sum(get_divergent_iterations(fit)), max(summ[, "Rhat"], na.rm = TRUE), min(summ[, "n_eff"], na.rm = TRUE)))
print(round(summ[grepl(paste0("^(", paste(main, collapse = "|"), ")(\\[|$)"), rownames(summ)),
                 c("mean", "2.5%", "97.5%", "n_eff", "Rhat")], 3))
