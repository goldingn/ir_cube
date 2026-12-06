# The stepping stones' hut log-likelihood in R (model.R's hut_loglik()) against Stan's (joint_cond.stan's generated
# ll_untr + ll_pyr + ll_dual, the arms pod_ss_cond.R sums), at 1,000 draws of each saved k-form Stan fit, from the
# draws' L72, lf and rho_h. Plain R.
#   Rscript analysis/hut_model/greta_final/check_hut_loglik.R   (from the repository root)
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
GF <- file.path(HUT_OUT, "greta_final")
source(file.path(HUT, "greta_final", "model.R"))   # definitions only (hut_loglik, bb_lpmf_r)
for (fit_name in c("kf_spl_fin", "kf_lin_fin", "kf_cfix_fin", "kf_cfree_fin")) {
  d_stan <- readRDS(file.path(GF, "data", paste0("stan_", fit_name, ".rds")))
  d <- readRDS(file.path(GF, "data", paste0(fit_name, ".rds")))
  s <- readRDS(file.path(SV_OUT, "jobs/box_kform_fin/fits", paste0(fit_name, ".rds")))$draws
  rows <- round(seq(1, length(s$rho_h), length.out = 1000))
  keep <- d_stan$type_a != 2
  ll <- hut_loglik(d, s$L72[rows, keep], s$lf[rows, keep], s$rho_h[rows])
  stan_ll <- s$ll_untr[rows] + s$ll_pyr[rows] + s$ll_dual[rows]
  cat(sprintf("%s: R - Stan hut log-likelihood, largest absolute difference %.2g (values %.0f to %.0f)\n",
              fit_name, max(abs(ll - stan_ll)), min(stan_ll), max(stan_ll)))
}
