# feedro (Nick, 5 Dec 2026 ~21:40 AWST): feedpw3ro (reg_res 2, five log rho_or) with the feeding power removed
# (fed_pow 0: zeta = 1, feeding hazard lam_fed (H_f - H_c) + lam_fed_c H_c times exposure). Data = feedpw3ro's with
# fed_pow = 0.   Rscript analysis/hut_model/feeding/R/build_ro.R   (from the repository root)
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
source(file.path(HUT, "feeding/R/beh_defaults.R"))
d <- beh_defaults(readRDS(file.path(SV_OUT, "runpod/data/f3a_splPDENL_v7_feedpw3ro.rds")))
stopifnot(d$reg_res == 2, d$fed_pow == 1, d$det_pow == 0, d$NH == 2, d$beh_split == 1)
d$fed_pow <- 0L
saveRDS(d, file.path(SV_OUT, "runpod/data/f3a_splPDENL_v7_feedro.rds"))
