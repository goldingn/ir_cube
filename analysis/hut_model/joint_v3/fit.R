# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# One joint_v3 fit. Arguments: form (logistic | loglogistic), PBO scenario, dual-AI scenario
# (reversion-only | superiority-only | free), warmup, draws per chain, seed. Saves the stanfit's draws of the
# main parameters, a convergence summary, and the timing, under fits/
source("/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/joint_v3/common.R")
args <- commandArgs(TRUE)
form <- args[1]; pbo <- args[2]; dual <- args[3]
warmup <- as.integer(args[4]); draws <- as.integer(args[5]); seed <- as.integer(args[6])
name <- paste(form, "pbo", pbo, "dual", dual, sep = "_")
rstan_options(auto_write = TRUE); options(mc.cores = 4)
model <- stan_model(file.path(V3, "joint_v3.stan"))
t0 <- Sys.time()
fit <- sampling(model, data = stan_data(form, pbo, dual), chains = 4, warmup = warmup, iter = warmup + draws,
                seed = seed, control = list(adapt_delta = 0.95, max_treedepth = 12), refresh = 0)
minutes <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
main <- c("a", "b", "mu", "beta_year", "sigma_c", "sigma_e", "sigma_b", "sigma_h", "sigma", "omega", "rho_h",
          "theta", "lambda", "tau")
summ <- summary(fit)$summary
summ <- summ[!grepl("^(eta24|u)\\[", rownames(summ)), ]
dir.create(file.path(V3, "fits"), showWarnings = FALSE)
saveRDS(list(draws = rstan::extract(fit, pars = c(main, "u", "z_rb", "z_rh", "z_c", "ll_pbo", "ll_dual")),
             minutes = minutes, divergent = sum(get_divergent_iterations(fit)),
             max_rhat = max(summ[, "Rhat"], na.rm = TRUE), min_ess = min(summ[, "n_eff"], na.rm = TRUE)),
        file.path(V3, "fits", paste0(name, ".rds")))
cat(name, sprintf(": %.1f min, %d divergent, max Rhat %.3f, min ESS %.0f\n", minutes,
                  sum(get_divergent_iterations(fit)), max(summ[, "Rhat"], na.rm = TRUE), min(summ[, "n_eff"], na.rm = TRUE)))
print(round(summ[grepl(paste0("^(", paste(main, collapse = "|"), ")(\\[|$)"), rownames(summ)), c("mean", "2.5%", "97.5%", "n_eff", "Rhat")], 3))
