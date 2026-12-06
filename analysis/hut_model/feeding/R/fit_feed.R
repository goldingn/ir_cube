# feeding (5 Dec 2026): share_v1/runpod/pod_fit_cond.R for the behavioural-outcome fits, on the Linux box. Same model
# file (share_v1/joint_cond.stan), same sampler settings as the main fit (4 chains, 1000 warmup + 2000 draws, seed 2026,
# adapt_delta 0.8, max treedepth 12). Saves share_v1/fits/<name>.rds in pod_fit_cond.R's format plus the behavioural
# parameters, H_a (Hn), its chlorfenapyr part (Hc) and the pointwise behavioural log-likelihoods.
#   Rscript analysis/hut_model/feeding/R/fit_feed.R <name> ...   (from the repository root; Stan data and fits in SV_OUT)
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R")); source(file.path(HUT, "feeding/R/beh_defaults.R"))
suppressMessages(library(rstan))
rstan_options(auto_write = TRUE)
mod <- stan_model(file.path(HUT, "share_v1/joint_cond.stan"))
for (name in commandArgs(TRUE)) {
  d <- beh_defaults(readRDS(file.path(SV_OUT, "runpod/data", paste0(name, ".rds"))))
  t0 <- Sys.time()
  fit <- sampling(mod, data = d, chains = 4, cores = 4, warmup = 1000, iter = 3000, seed = 2026,
                  control = list(adapt_delta = 0.8, max_treedepth = 12), refresh = 200)
  minutes <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  beh <- c(if (d$feed) c("lam_fed", if (d$beh_split) "lam_fed_c", if (d$feed == 1) c("mu_p0", "sigma_p0") else c("alpha_f", "sigma_0f", "sigma_eps0f", if (isTRUE(d$fed_pow == 1)) "gam_fed", if (isTRUE(d$fed_pow == 2)) "zeta_s", if (isTRUE(d$fed_pow == 3)) "zeta_fc"), "rho_fed"),
           if (d$deter) c("lam_det", if (d$beh_split) "lam_det_c", if (isTRUE(d$det_pow == 1)) "zeta_d", if (isTRUE(d$det_pow == 2)) "zeta_dc", "mu_c0", "sigma_c0", if (d$deter == 2) c("sigma_cs", "sigma_ct"), "isp_det"),
           if (d$exitl) c("lam_exit", if (d$beh_split) "lam_exit_c", "mu_e0", "sigma_e0", "rho_exit"))
  main <- c("mu", "beta", "m", "sigma_a", "sigma_g", "sigma_d", "sigma_c", "alpha", "sigma_0", "sigma_eps0", "sigma_x",
            "sigma_epsx", "sigma_xi", "eta0", "eta1", "eta_chl", "phi", "ell_B", "ell_D", "T_half", "rho_h", "phi_E",
            "c1_s", "tau_s", "c_spl", "beta_f", "gamma_f", "sigma_f", "sigma_nu", "z_nu", "mu_x", "mu_f", "rho_f",
            if (isTRUE(d$re_t == 1)) "nu_re", if (isTRUE(d$reg_res == 1)) "log_rhoE", if (isTRUE(d$reg_res == 2)) "log_rho_or", if (isTRUE(d$reg_res == 3)) c("lr_main", if (isTRUE(d$lr_int == 1)) c("tau_lr", "z_lr"), "lrc"), if (isTRUE(d$phi_dev == 1)) "delta_E", if (isTRUE(d$nn == 1)) c(if (d$feed == 2) "bn_fed", "bn_mort", if (d$deter) "bn_det"), beh)
  summ <- summary(fit)$summary
  summ <- summ[!grepl("^(L72|lf|k|u_lat|lev_s|slope_s|Hn|Hc|Hf|Hd|Xf|Cf|pf_f|lc_d|ll_fed_i|ll_det_i|ll_exit_i)\\[", rownames(summ)), ]
  summ <- summ[!(summ[, "sd"] == 0 & is.na(summ[, "Rhat"])), , drop = FALSE]
  sp <- get_sampler_params(fit, inc_warmup = FALSE)
  diag <- data.frame(name = name, minutes = minutes, adapt_delta = 0.8,
                     divergent = sum(get_divergent_iterations(fit)),
                     treedepth_hits = sum(sapply(sp, function(x) sum(x[, "treedepth__"] >= 12))),
                     max_rhat = max(summ[, "Rhat"], na.rm = TRUE), min_ess = min(summ[, "n_eff"], na.rm = TRUE),
                     worst = rownames(summ)[which.min(summ[, "n_eff"])],
                     min_ess_beh = if (length(beh)) min(summ[grepl(paste0("^(", paste(beh, collapse = "|"), ")"), rownames(summ)), "n_eff"]) else NA)
  zb <- c(if (d$feed == 1) "z_p0", if (d$feed == 2) c("z_r0f", "z_eps0f"), if (d$deter) c("z_c0", "lc_d"), if (d$deter == 2) c("z_cs", "z_ct"), if (d$exitl) "z_e0")
  lli <- c(if (d$feed) "ll_fed_i", if (d$deter) "ll_det_i", if (d$exitl) "ll_exit_i")
  draws <- rstan::extract(fit, pars = c(main, "k", "lev_s", "slope_s", "z_c", "z_r0", "z_rx", "z_eps0", "z_epsx",
                                                     "z_xi", "z_f", "L72", "lf", "ll_pyr", "ll_pbo", "ll_dual", "ll_untr",
                                                     if (length(beh)) c("Hn", "Hc", if (isTRUE(d$reg_res >= 2)) c("Hf", "Hd"), if (isTRUE(d$fed_pow == 2)) c("Xf", "Cf"), zb, lli)))
  # reg_res 3: log_rho_or as in reg_res 2 fits = the An. gambiae complex cells of lrc (kill East, feed WC, feed East,
  # enter WC, enter East), so scripts written for reg_res 2 show the An. gambiae complex scaling
  if (isTRUE(d$reg_res == 3)) draws$log_rho_or <- draws$lrc[, c(3, 5, 7, 9, 11)]
  saveRDS(list(draws = draws,
               minutes = minutes, divergent = diag$divergent, max_rhat = diag$max_rhat, min_ess = diag$min_ess,
               diag = diag, summary = summ),
          file.path(SV_OUT, "fits", paste0(name, ".rds")))
  print(diag)
  print(round(summ[grepl(paste0("^(", paste(main, collapse = "|"), ")(\\[|$)"), rownames(summ)),
                   c("mean", "2.5%", "97.5%", "n_eff", "Rhat")], 3))
}
