# Pod side (share_v1 conditional share: joint_cond.stan; saves beta_f, gamma_f, sigma_f, rho_f, z_f, L72, lf; copy of nearby_v2/stage2/runpod/pod_fit.R for joint_cond.stan, saving the share parameters):
# fit joint_cond.stan to data/<name>.rds, 4 chains in parallel, 1000 warmup + 2000 draws, seed 2026,
# adapt_delta 0.8 (Stan default; 0 divergences after the 4 Dec reparameterisation), max treedepth 12 (env ADAPT overrides). Saves fits/<name>.rds with draws in
# joint_v5/fit.R's format (k over the same latent pairs) plus the bioassay-structure parameters, and diagnostics.
#   Rscript pod_fit.R <name> ...
for (p in c("rstan")) if (!requireNamespace(p, quietly = TRUE)) install.packages(p, Ncpus = 8)
suppressMessages(library(rstan))
rstan_options(auto_write = TRUE)
mod <- stan_model("joint_cond.stan")
ADAPT <- as.numeric(Sys.getenv("ADAPT", "0.8"))
for (name in commandArgs(TRUE)) {
  d <- readRDS(file.path("data", paste0(name, ".rds")))
  t0 <- Sys.time()
  fit <- sampling(mod, data = d, chains = 4, cores = 4, warmup = 1000, iter = 3000, seed = 2026,
                  control = list(adapt_delta = ADAPT, max_treedepth = 12), refresh = 0)
  minutes <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  main <- c("mu", "beta", "m", "sigma_a", "sigma_g", "sigma_d", "sigma_c", "alpha", "sigma_0", "sigma_eps0", "sigma_x",
            "sigma_epsx", "sigma_xi", "eta0", "eta1", "eta_chl", "phi", "ell_B", "ell_D", "T_half", if (isTRUE(d$net_decay == 1)) "T_net", "rho_h", "phi_E",
            if (d$pyr_form == 3) c("a_probit", "b_probit"), if (d$pyr_form == 4) "gamma_k", if (d$pyr_form == 5) c("c1_s", "tau_s", "c_spl"), "beta_f", "gamma_f", if (d$trial_f) "sigma_f", if (isTRUE(d$product_eff == 1)) c("sigma_nu", "z_nu"), if (isTRUE(d$pyr_eff == 1)) "beta_py", if (isTRUE(d$era_eff == 1)) c("mu_x", "mu_f"), if (isTRUE(d$chf == 2)) c("chf_a", "chf_b", "chf_al1", "chf_al2"), "rho_f")
  summ <- summary(fit)$summary
  summ <- summ[!grepl("^(L72|lf|k|u_lat|lev_s|slope_s)\\[", rownames(summ)), ]   # derived
  summ <- summ[!(summ[, "sd"] == 0 & is.na(summ[, "Rhat"])), , drop = FALSE]       # m[ref] fixed at 0
  sp <- get_sampler_params(fit, inc_warmup = FALSE)
  diag <- data.frame(name = name, minutes = minutes, adapt_delta = ADAPT,
                     divergent = sum(get_divergent_iterations(fit)),
                     treedepth_hits = sum(sapply(sp, function(x) sum(x[, "treedepth__"] >= 12))),
                     max_rhat = max(summ[, "Rhat"], na.rm = TRUE), min_ess = min(summ[, "n_eff"], na.rm = TRUE),
                     worst = rownames(summ)[which.min(summ[, "n_eff"])])
  saveRDS(list(draws = rstan::extract(fit, pars = c(main, "k", "lev_s", "slope_s", "z_c", "z_r0", "z_rx", "z_eps0", "z_epsx",
                                                     "z_xi", if (d$trial_f) "z_f", "L72", "lf",
                                                     "ll_pyr", "ll_pbo", "ll_dual", "ll_untr")),
               minutes = minutes, divergent = diag$divergent, max_rhat = diag$max_rhat, min_ess = diag$min_ess,
               diag = diag),
          file.path("fits", paste0(name, ".rds")))
  print(diag)
  print(round(summ[grepl(paste0("^(", paste(main, collapse = "|"), ")(\\[|$)"), rownames(summ)),
                   c("mean", "2.5%", "97.5%", "n_eff", "Rhat")], 3))
}
