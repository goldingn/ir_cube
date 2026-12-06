# feedfin's sampler parameterisation (model.R): constants c that shift the free coordinates of the parameters whose tuned
# scale (diag_sd) was 2-6 times their posterior SD without the shifts (alpha, logit rho_h, logit rho_fed, log isp_det,
# log zeta_dc, log tau_s), so that greta's initial values (free state about 0) fall near the posterior: each is
# sampled as theta' with theta = c + theta' (real) or theta = exp(c) theta' (positive), and theta' given the prior that
# makes theta's prior the same (a location or scale shift: exact). c is the posterior mean of the free coordinate in
# the Stan fit. Plain R.
#   Rscript analysis/hut_model/greta_final/shift_constants.R   (from the repository root)
# Adds `shift` (a list) to data/f3a_splPDENL_v7_feedfin.rds.
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
GF <- file.path(HUT_OUT, "greta_final")
fit_name <- "f3a_splPDENL_v7_feedfin"
d <- readRDS(file.path(GF, "data", paste0(fit_name, ".rds")))
s <- readRDS(file.path(SV_OUT, "fits", paste0(fit_name, ".rds")))$draws
d$shift <- list(alpha = mean(s$alpha), logit_rho_h = mean(qlogis(s$rho_h)),
                logit_rho_fed = colMeans(qlogis(as.matrix(s$rho_fed))), log_isp_det = mean(log(s$isp_det)),
                log_zeta_dc = colMeans(log(as.matrix(s$zeta_dc))), log_tau_s = mean(log(s$tau_s)))
str(d$shift)
saveRDS(d, file.path(GF, "data", paste0(fit_name, ".rds")))
