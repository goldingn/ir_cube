# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# The Stan main fit again, with its chains kept apart (fit.R in joint_v4/ saved permuted draws, which hide the
# autocorrelation, so its Monte Carlo errors cannot be computed). Same compiled model (read, not rebuilt: nothing in
# joint_v4/ is written), data, settings and seed as joint_v4/fit.R ("free free free 1000 2000 2026"), so the draws
# should be those of fits/pbo_free_dual_free_psi0_free.rds; checked below. 2 cores (2 chains at a time).
#   Rscript stan_reference.R [seed draws out]   -> outputs/stan_reference.rds (draws by chain, summary, minutes)
# With a seed other than 2026 (and any number of draws per chain), an independent Stan run, saved to out (in
# outputs/), to check the reference itself; the check against the saved fit then does not apply.
G <- "/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/joint_v4_greta"
V4 <- "/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/joint_v4"
suppressMessages(library(rstan))
args <- commandArgs(TRUE)
seed <- if (length(args) > 0) as.integer(args[1]) else 2026L
n_draws <- if (length(args) > 1) as.integer(args[2]) else 2000L
out <- if (length(args) > 2) args[3] else "stan_reference.rds"
sm <- readRDS(file.path(V4, "joint_v4.rds"))
d <- readRDS(file.path(G, "data", "stan_data_main.rds"))
t0 <- Sys.time()
fit <- sampling(sm, data = d, chains = 4, warmup = 1000, iter = 1000 + n_draws, seed = seed, cores = 2,
                control = list(adapt_delta = 0.95, max_treedepth = 12), refresh = 0)
minutes <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
main <- c("mu_bar", "m", "beta_year", "sigma_c", "sigma_b", "alpha", "delta0", "sigma_0", "sigma_eps0", "sigma_x",
          "sigma_epsx", "sigma_xi", "psi0", "psi1", "kappa", "theta", "lambda", "tau", "rho_h")
draws <- as.array(fit, pars = c(main, "z_c", "z_rb", "z_r0", "z_eps0", "z_rx", "z_epsx", "z_xi", "lp__"))
summ <- summary(fit, pars = c(main, "z_c", "z_rb", "z_r0", "z_eps0", "z_rx", "z_epsx", "z_xi", "lp__"))$summary
sampler <- get_sampler_params(fit, inc_warmup = FALSE)
saved <- readRDS(file.path(V4, "fits", "pbo_free_dual_free_psi0_free.rds"))
same <- seed == 2026 && n_draws == 2000 &&
  isTRUE(all.equal(sort(as.vector(draws[, , "mu_bar"])), sort(as.vector(saved$draws$mu_bar)))) &&
  isTRUE(all.equal(sort(as.vector(draws[, , "theta[2]"])), sort(as.vector(saved$draws$theta[, 2]))))
saveRDS(list(draws = draws, summary = summ, minutes = minutes, saved_minutes = saved$minutes, same_as_saved = same,
             leapfrogs = sum(sapply(sampler, function(s) sum(s[, "n_leapfrog__"]))),
             divergent = sum(sapply(sampler, function(s) sum(s[, "divergent__"])))),
        file.path(G, "outputs", out))
cat(sprintf("%.1f min (saved fit: %.1f min, 4 cores); draws identical to the saved fit: %s\n", minutes, saved$minutes,
            same))
cat(sprintf("leapfrog steps per iteration (sampling, mean over chains): %.0f\n",
            mean(sapply(sampler, function(s) mean(s[, "n_leapfrog__"])))))
