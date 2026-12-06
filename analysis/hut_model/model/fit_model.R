# Fit the hut model and collect what is saved of the fit: 4 chains in parallel, 1000 warm-up + 2000 draws, seed 2026,
# adapt_delta 0.8, max treedepth 12. Used by fit.R (on the box) and runpod/pod_fit.R (on a pod).
#   fit <- fit_hut_model(mod, d, name)   mod the compiled model, d its Stan data; saveRDS(fit, ...)
# The saved fit: draws (rstan::extract of the parameters, the bioassay mortality k and site trajectories, the random
# effects, the 72 h hazard L72 and logit 24 h share lf of every arm, the log-likelihoods, and, with feeding and entry
# data, the net hazards Hn, Hc, Hf, Hd and their random effects), minutes, divergent, max_rhat, min_ess, diag (one row of
# diagnostics) and summary (rstan summary without the per-arm and per-population quantities).
suppressMessages(library(rstan))
fit_hut_model <- function(mod, d, name) {
  t0 <- Sys.time()
  fit <- sampling(mod, data = d, chains = 4, cores = 4, warmup = 1000, iter = 3000, seed = 2026,
                  control = list(adapt_delta = 0.8, max_treedepth = 12), refresh = 200)
  minutes <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  main <- c("mu", "beta", "m", "sigma_a", "sigma_g", "sigma_d", "sigma_c", "alpha", "sigma_0", "sigma_eps0", "sigma_x",
            "sigma_epsx", "eta0", "eta1", "eta_chl", "phi", "ell_B", "T_half", "rho_h", "phi_E", "c1_s", "tau_s", "c_spl",
            "beta_f", "gamma_f", "sigma_f", "sigma_nu", "z_nu", "mu_x", "mu_f", "chf_a", "chf_b", "chf_al1", "chf_al2", "nash_beta", "nash_alpha",
            "lr_main", "lrc", "delta_E",
            "lam_fed", "lam_fed_c", "alpha_f", "sigma_0f", "sigma_eps0f", "zeta_fc", "rho_fed",
            "lam_det", "lam_det_c", "zeta_dc", "mu_c0", "sigma_c0", "sigma_cs", "sigma_ct", "isp_det")
  other <- c("k", "lev_s", "slope_s", "z_c", "z_r0", "z_rx", "z_eps0", "z_epsx", "z_f", "L72", "lf",
             "ll_pyr", "ll_pbo", "ll_dual", "ll_untr",
             if (d$NF > 0 || d$ND > 0) c("Hn", "Hc", "Hf", "Hd"), "z_r0f", "z_eps0f", "z_c0", "lc_d", "z_cs", "z_ct",
             "ll_fed_i", "ll_det_i")
  present <- fit@model_pars[sapply(fit@par_dims, prod) > 0]   # parameters this k form and these data have
  main <- intersect(main, present); other <- intersect(other, present)
  summ <- summary(fit)$summary
  summ <- summ[!grepl("^(L72|lf|k|u_lat|lev_s|slope_s|Hn|Hc|Hf|Hd|pf_f|lc_d|ll_fed_i|ll_det_i)\\[", rownames(summ)), ]
  summ <- summ[!(summ[, "sd"] == 0 & is.na(summ[, "Rhat"])), , drop = FALSE]   # constants: m of the reference pyrethroid
  sp <- get_sampler_params(fit, inc_warmup = FALSE)
  diag <- data.frame(name = name, minutes = minutes, adapt_delta = 0.8,
                     divergent = sum(get_divergent_iterations(fit)),
                     treedepth_hits = sum(sapply(sp, function(x) sum(x[, "treedepth__"] >= 12))),
                     max_rhat = max(summ[, "Rhat"], na.rm = TRUE), min_ess = min(summ[, "n_eff"], na.rm = TRUE),
                     worst = rownames(summ)[which.min(summ[, "n_eff"])])
  draws <- rstan::extract(fit, pars = c(main, other))
  # log psi of the An. gambiae complex: kill East, feed West and Central, feed East, enter West and Central, enter East
  if (!is.null(draws$lrc)) draws$log_rho_or <- draws$lrc[, c(3, 5, 7, 9, 11)]
  print(diag)
  print(round(summ[grepl(paste0("^(", paste(main, collapse = "|"), ")(\\[|$)"), rownames(summ)),
                   c("mean", "2.5%", "97.5%", "n_eff", "Rhat")], 3))
  list(draws = draws, minutes = minutes, divergent = diag$divergent, max_rhat = diag$max_rhat, min_ess = diag$min_ess,
       diag = diag, summary = summ)
}
