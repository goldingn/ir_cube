# feedpw3d (Nick, 5 Dec 2026 ~19:00 AWST): feedpw3 (final) + power link on the entering insecticide term (det_pow 1,
# zeta_d ~ LogNormal(0, 0.5)). Data = feedpw3's with det_pow = 1.   Rscript build_pw3d.R
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
SV <- file.path(HUT, "share_v1")
source(file.path(HUT, "feeding/R/beh_defaults.R"))
d <- beh_defaults(readRDS(file.path(SV_OUT, "runpod/data/f3a_splPDENL_v7_feedpw3.rds"))); d$det_pow <- 1L
stopifnot(d$deter == 2, d$feed == 2, d$fed_pow == 1, d$beh_split == 1, d$NH == 2)
saveRDS(d, file.path(SV_OUT, "runpod/data/f3a_splPDENL_v7_feedpw3d.rds"))
