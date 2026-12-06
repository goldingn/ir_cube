# The Stan fits rerun locally with their chains kept apart (the saved fits keep only permuted draws), for the
# posterior comparison's Monte Carlo SEs and for timing against greta: the same compiled model
# (share_v1/jobs/box_kform_fin/joint_cond.rds), data and settings as share_v1's pod_fit_cond.R and feeding/R/fit_feed.R
# (4 chains, 1000 warmup + 2000 draws, seed 2026, adapt_delta 0.8, max treedepth 12), 4 cores. Checks that the draws
# are the saved fit's (the same means). < 3 GB.
#   Rscript analysis/hut_model/greta_final/stan_reference.R [fit ...]   (from the repository root)
# Environment STAN_SEED and ADAPT_DELTA run an independent Stan fit instead (written as
# outputs/stan_reference_<fit>_seed<seed>.rds; the check against the saved fit is then skipped).
# Writes outputs/stan_reference_<fit>.rds: draws (iterations x chains x parameters) of the compared parameters, the
# warmup and sampling seconds of each chain, the wall seconds, divergences and treedepth hits.
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
suppressMessages(library(rstan))
GF <- file.path(HUT_OUT, "greta_final")
fits <- read.csv(file.path(GF, "data", "fits.csv"))
which_fits <- if (length(commandArgs(TRUE))) commandArgs(TRUE) else fits$fit
seed <- as.integer(Sys.getenv("STAN_SEED", "2026"))
adapt_delta <- as.numeric(Sys.getenv("ADAPT_DELTA", "0.8"))
sm <- readRDS(file.path(SV_OUT, "jobs/box_kform_fin/joint_cond.rds"))
saved_fit <- function(fit_name) {
  if (fit_name == "f3a_splPDENL_v7_feedfin") file.path(SV_OUT, "fits", paste0(fit_name, ".rds"))
  else file.path(SV_OUT, "jobs/box_kform_fin/fits", paste0(fit_name, ".rds"))
}
compared <- c("mu", "beta", "m", "sigma_a", "sigma_g", "sigma_d", "sigma_c", "alpha", "sigma_0", "sigma_eps0", "sigma_x",
              "sigma_epsx", "eta0", "eta1", "eta_chl", "phi", "phi_E", "delta_E", "ell_B", "T_half", "rho_h", "c_spl",
              "tau_s", "chf_a", "chf_b", "chf_al1", "chf_al2", "beta_f", "gamma_f", "sigma_f", "sigma_nu", "mu_x", "mu_f",
              "lr_main", "alpha_f", "sigma_0f", "sigma_eps0f", "lam_fed", "lam_fed_c", "zeta_fc", "rho_fed", "lam_det",
              "lam_det_c", "zeta_dc", "mu_c0", "sigma_c0", "sigma_cs", "sigma_ct", "isp_det", "k")
for (fit_name in which_fits) {
  d <- readRDS(file.path(GF, "data", paste0("stan_", fit_name, ".rds")))
  t0 <- Sys.time()
  fit <- sampling(sm, data = d, chains = 4, cores = 4, warmup = 1000, iter = 3000, seed = seed,
                  control = list(adapt_delta = adapt_delta, max_treedepth = 12), refresh = 0)
  wall <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  pars <- intersect(compared, fit@model_pars)
  pars <- pars[vapply(pars, function(p) prod(fit@par_dims[[p]]) > 0, TRUE)]
  draws <- as.array(fit, pars = c(pars, "lp__"))
  # the saved fit's draws are the same (means of each parameter)
  saved <- if (seed == 2026) readRDS(saved_fit(fit_name))$draws else list()
  same <- vapply(intersect(pars, names(saved)), function(p) {
    a <- draws[, , grepl(paste0("^", p, "(\\[|$)"), dimnames(draws)[[3]]), drop = FALSE]
    isTRUE(all.equal(unname(apply(a, 3, mean)), unname(as.numeric(colMeans(as.matrix(saved[[p]])))), tolerance = 1e-10))
  }, TRUE)
  sp <- get_sampler_params(fit, inc_warmup = FALSE)
  out <- list(draws = draws, elapsed = get_elapsed_time(fit), wall_seconds = wall,
              divergent = sum(sapply(sp, function(s) sum(s[, "divergent__"]))),
              treedepth_hits = sum(sapply(sp, function(s) sum(s[, "treedepth__"] >= 12))),
              leapfrog_per_iteration = mean(sapply(sp, function(s) mean(s[, "n_leapfrog__"]))),
              same_as_saved = same)
  saveRDS(out, file.path(GF, "outputs", paste0("stan_reference_", fit_name, if (seed != 2026) paste0("_seed", seed), ".rds")))
  cat(fit_name, ": wall ", round(wall), " s, divergent ", out$divergent, ", same means as the saved fit: ",
      sum(same), " of ", length(same), if (!all(same)) paste(" (differ:", paste(names(same)[!same], collapse = ", "), ")"),
      "\n", sep = "")
  print(out$elapsed)
}
