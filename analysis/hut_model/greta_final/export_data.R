# Freeze the data of the five Stan fits for the greta models (model.R): the Stan data list as each fit used it
# (feeding/R/beh_defaults.R applied), checked to be the feedfin configuration that model.R hard-codes, as
# data/stan_<fit>.rds; and the greta data list, the same with the PBO arms dropped where Stan gave them no
# likelihood (temper_pbo = 0, the k-form fits), as data/<fit>.rds. Plain R. Run from the repository root:
#   Rscript analysis/hut_model/greta_final/export_data.R
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
source(file.path(HUT, "feeding/R/beh_defaults.R"))
GF <- file.path(HUT_OUT, "greta_final")
dir.create(file.path(GF, "data"), recursive = TRUE, showWarnings = FALSE)

# the fits, their Stan data and k form
fits <- data.frame(
  fit = c("f3a_splPDENL_v7_feedfin", "kf_spl_fin", "kf_lin_fin", "kf_cfix_fin", "kf_cfree_fin"),
  data = c(file.path(SV_OUT, "runpod/data/f3a_splPDENL_v7_feedfin.rds"),
           file.path(SV_OUT, "jobs/box_kform_fin/data", paste0(c("kf_spl", "kf_lin", "kf_cfix", "kf_cfree"), "_fin.rds"))),
  k_form = c("spline", "spline", "linear", "churcher_fixed", "churcher_refit"))
write.csv(fits, file.path(GF, "data", "fits.csv"), row.names = FALSE)

arm_fields <- c("type_a", "trial_a", "lat_a", "age_a", "xi_a", "n_a", "has24", "has72", "x24", "x72", "prod_a", "pyr_a",
                "g_start", "g_len")
for (i in seq_len(nrow(fits))) {
  d <- beh_defaults(readRDS(fits$data[i]))
  # the configuration model.R hard-codes (the final model's, feeding/R/build_fin.R and build_kf_fin.R)
  stopifnot(d$dm == 1, d$marg24 == 0, d$era_eff == 1, d$trial_f == 1, d$gamma_by_type == 1, d$age_lin == 1,
            d$phi_region == 1, d$phi_dev == 1, d$lr_int == 0, d$K == 0, d$use_e == 0, d$ell_dual_free == 0,
            d$net_decay == 0, d$nn == 0, d$re_t == 0, d$pyr_eff == 0, d$fix_chain == 0, d$sg_sd == 2,
            d$T_half_mu == log(3), all(d$T_half_sd == 1.5), d$temper_pyr == 1, d$temper_dual == 1,
            d$temper_untr == 1, d$NX == 0, all(d$age_a[d$type_a == 0] == 0), all(tabulate(d$site_t, d$S) >= 1))
  form <- fits$k_form[i]
  churcher <- grepl("^churcher", form)
  stopifnot(d$pyr_form == c(spline = 5, linear = 0, churcher_fixed = 0, churcher_refit = 0)[[form]],
            d$chf == c(spline = 0, linear = 0, churcher_fixed = 1, churcher_refit = 2)[[form]],
            d$reg_res == if (churcher) 0 else 3, d$product_eff == !churcher, d$prod_net == 1)
  if (fits$fit[i] == "f3a_splPDENL_v7_feedfin") {
    stopifnot(d$temper_pbo == 1, d$feed == 2, d$deter == 2, d$beh_split == 1, d$fed_pow == 3, d$det_pow == 2,
              d$fed_rho_hut == 1, d$NF > 0, d$ND > 0)
  } else {
    stopifnot(d$temper_pbo == 0, d$feed == 0, d$deter == 0, d$exitl == 0)
  }
  saveRDS(d, file.path(GF, "data", paste0("stan_", fits$fit[i], ".rds")))
  # greta data: the arms with a likelihood
  if (d$temper_pbo == 0) {
    keep <- d$type_a != 2
    for (v in arm_fields) d[[v]] <- d[[v]][keep]
    d$A <- sum(keep)
  }
  saveRDS(d, file.path(GF, "data", paste0(fits$fit[i], ".rds")))
  cat(fits$fit[i], ": ", form, ", arms ", d$A, ", feeding ", d$NF, ", entering ", d$ND, "\n", sep = "")
}
