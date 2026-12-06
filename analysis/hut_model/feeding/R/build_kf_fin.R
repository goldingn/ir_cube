# k-form comparison for the final model (Nick, 6 Dec 2026 ~19:40 AWST): the four mortality-only k-form evidence models
# of 4 Dec (kf_spl_v7 spline, kf_lin_v7 linear, kf_cfix_v7 Churcher fixed, kf_cfree_v7 Churcher refit; data_v7, PBO
# arms in the data with temper_pbo 0, no behavioural outcomes) updated with the final model's (feedfin) mortality terms:
# no dual-AI arm exposure effects (K 0), East region of the two anonymous sites, half-lives ~ lognormal(log 3, 1.5^2),
# sigma_g ~ N+(0, 2^2), the East PBO share as a deviation (PBO arms carry no likelihood here, so it stays at its prior),
# and for spline and linear the killing resistance scaling by region and An. funestus (reg_res 3, additive; the
# feeding and entering terms keep their priors). Churcher's curves have no resistance scaling (reg_res 0).
#   Rscript analysis/hut_model/feeding/R/build_kf_fin.R   writes runpod/data/kf_<form>_fin.rds (SV_OUT)
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R")); source(file.path(HUT, "feeding/R/beh_defaults.R"))
fin <- readRDS(file.path(SV_OUT, "runpod/data/f3a_splPDENL_v7_feedfin.rds"))
for (f in c("spl", "lin", "cfix", "cfree")) {
  d <- beh_defaults(readRDS(file.path(SV_OUT, "runpod/data", paste0("kf_", f, "_v7.rds"))))
  stopifnot(d$feed == 0, d$deter == 0, d$temper_pbo == 0, d$S == fin$S, d$T == fin$T, d$A == fin$A)
  d$K <- 0L; d$xi_a <- rep(0L, d$A); d$east_s <- fin$east_s
  d$T_half_mu <- fin$T_half_mu; d$T_half_sd <- fin$T_half_sd; d$sg_sd <- fin$sg_sd; d$phi_dev <- fin$phi_dev; d$lr_int <- 0L
  if (f %in% c("spl", "lin")) { d$reg_res <- 3L; d$fun_t <- fin$fun_t } else { d$reg_res <- 0L; d$fun_t <- integer(0) }
  saveRDS(d, file.path(SV_OUT, "runpod/data", paste0("kf_", f, "_fin.rds")))
  cat(f, ": pyr_form", d$pyr_form, "chf", d$chf, "reg_res", d$reg_res, "\n")
}
