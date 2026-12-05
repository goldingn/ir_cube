# Posterior medians and 95% intervals of the mortality parameters (and the behavioural ones) of behavioural fits
# against the main fit f3a_splPDENL_v7. g(k) = pyrethroid hazard of an unused net (spline) at k = 0.1, 0.5, 0.9.
#   Rscript compare_params.R f3a_splPDENL_v7_feed [more fits]   writes results/params_<fits joined>.csv
suppressMessages(library(tidyverse))
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
SV <- file.path(HUT, "share_v1")
FD <- file.path(HUT, "feeding")
source(file.path(SV, "pyr_hazard.R"))
fits <- c("f3a_splPDENL_v7", commandArgs(TRUE))
summ <- function(fit) {
  f <- readRDS(file.path(SV_OUT, "fits", paste0(fit, ".rds"))); d <- f$draws
  for (v in names(d)) if (length(dim(d[[v]])) == 1) d[[v]] <- as.vector(d[[v]])
  sc <- list(`g(0.1)` = pyr_h(d, 0.1), `g(0.5)` = pyr_h(d, 0.5), `g(0.9)` = pyr_h(d, 0.9), tau_s = d$tau_s,
             ell_B = d$ell_B, phi_West = d$phi, phi_East = d$phi_E, eta_chl = d$eta_chl,
             T_pyr = d$T_half[, 1], T_PBO = d$T_half[, 2], T_chl = d$T_half[, 3], mu_x = d$mu_x, mu_f = d$mu_f,
             alpha = d$alpha, sigma_0 = d$sigma_0, sigma_eps0 = d$sigma_eps0, sigma_x = d$sigma_x, sigma_epsx = d$sigma_epsx,
             sigma_xi = d$sigma_xi, sigma_nu = d$sigma_nu, sigma_f = d$sigma_f, rho_h = d$rho_h,
             beta_f_untr = d$beta_f[, 1], beta_f_pyr = d$beta_f[, 2], beta_f_pbo = d$beta_f[, 3], beta_f_dual = d$beta_f[, 4])
  for (v in c("lam_fed", "lam_fed_c", "mu_p0", "sigma_p0", "rho_fed", "lam_det", "lam_det_c", "mu_c0", "sigma_c0", "sigma_cs", "sigma_ct", "isp_det",
              "gam_fed", "zeta_d", "log_rhoE", "log_rho_or", "nu_re", "bn_fed", "bn_mort", "bn_det", "lam_exit", "lam_exit_c", "mu_e0", "sigma_e0", "rho_exit"))
    if (!is.null(d[[v]])) {
      if (is.matrix(d[[v]]) && ncol(d[[v]]) > 1) {
        for (h in seq_len(ncol(d[[v]]))) sc[[paste0(v, " ", (if (v == "log_rho_or") c("kill East", "feed WC", "feed East", "enter WC", "enter East") else c("West African", "East African", "Ifakara"))[h])]] <- d[[v]][, h]
      } else sc[[v]] <- as.vector(d[[v]])
    }
  if (!is.null(d$alpha_f)) {
    for (h in seq_len(ncol(d$alpha_f))) {   # 2 levels (feedpw3 on): East African includes Ifakara
      sc[[paste0("alpha_f ", c("West African", "East African", "Ifakara")[h])]] <- d$alpha_f[, h]
      sc[[paste0("fed untreated, typical site/trial, ", c("West African", "East African", "Ifakara")[h])]] <- exp(-exp(d$alpha_f[, h]))
    }
    sc$sigma_0f <- as.vector(d$sigma_0f); sc$sigma_eps0f <- as.vector(d$sigma_eps0f)
  }
  if (!is.null(d$mu_p0)) sc[["p0 (inv_logit mu_p0)"]] <- plogis(as.vector(d$mu_p0))
  imap_dfr(sc, ~ tibble(parameter = .y, med = median(.x), lo = quantile(.x, 0.025), hi = quantile(.x, 0.975))) %>%
    mutate(fit = fit)
}
r <- map_dfr(fits, summ) %>% mutate(across(c(med, lo, hi), ~ signif(., 3)), ci = paste0(med, " (", lo, "-", hi, ")"))
w <- r %>% select(parameter, fit, ci) %>% pivot_wider(names_from = fit, values_from = ci)
print(w, n = 100, width = 250)
write_csv(r, file.path(FEED_OUT, "results", paste0("params_", paste(fits[-1], collapse = "+"), ".csv")))
