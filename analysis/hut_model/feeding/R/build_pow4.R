# feedpow4 (Nick, 6 Dec 2026 ~12:30 AWST): feedro (reg_res 2, no feeding power) with a power on each insecticide's term
# for feeding and for entering (fed_pow 3, det_pow 2; joint_cond.stan header): lam_fed (H_f - H_c)^zf_1 + lam_fed_c
# H_c^zf_2 and lam_det (H_d - H_c)^zd_1 + lam_det_c H_c^zd_2. Data = feedro's with fed_pow = 3, det_pow = 2.
#   Rscript analysis/hut_model/feeding/R/build_pow4.R   (from the repository root)
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
source(file.path(HUT, "feeding/R/beh_defaults.R"))
d <- beh_defaults(readRDS(file.path(SV_OUT, "runpod/data/f3a_splPDENL_v7_feedro.rds")))
stopifnot(d$reg_res == 2, d$fed_pow == 0, d$det_pow == 0, d$beh_split == 1, d$feed == 2, d$deter == 2)
d$fed_pow <- 3L; d$det_pow <- 2L
saveRDS(d, file.path(SV_OUT, "runpod/data/f3a_splPDENL_v7_feedpow4.rds"))
