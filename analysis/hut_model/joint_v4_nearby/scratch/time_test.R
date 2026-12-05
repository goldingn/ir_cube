# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# timing test (provisional sites): one 500 + 500 fit of the largest option
source("/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/joint_v4_nearby/common.R")
rstan_options(auto_write = TRUE); options(mc.cores = 4)
model <- stan_model(file.path(NB, "joint_v4_nearby.stan"))
opts <- modifyList(default_opts, list(drop_pbo = 1, nearby_km = 200, nearby_window = 0, loc_slope = 1))
t0 <- Sys.time()
fit <- sampling(model, data = stan_data(opts = opts), chains = 4, warmup = 500, iter = 1000, seed = 1,
                control = list(adapt_delta = 0.95, max_treedepth = 12), refresh = 0)
cat("minutes", as.numeric(difftime(Sys.time(), t0, units = "mins")), "\n")
s <- summary(fit)$summary; s <- s[!grepl("^(L24|L72|k)\\[", rownames(s)), ]
cat("divergent", sum(get_divergent_iterations(fit)), "max Rhat", max(s[, "Rhat"], na.rm = TRUE), "min ESS", min(s[, "n_eff"], na.rm = TRUE), "\n")
print(get_elapsed_time(fit)); print(table(get_treedepth(fit)))
print(round(s[c("mu_bar", "m[1]", "m[2]", "m[3]", "m[4]", "beta_year", "sigma_c", "sigma_b", "sigma_loc[1]", "sigma_slope[1]", "psi0", "psi1", "theta[2]", "lambda[2]", "rho_h"), c("mean", "2.5%", "97.5%", "n_eff", "Rhat")], 3))
