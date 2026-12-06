# feedpow4nx (Nick, 6 Dec 2026 ~15:00 AWST): feedpow4 without the dual-AI arm effects in exposure (xi_a): K = 0, every
# xi_a = 0, so log E_a = mu_x e_j + r_s + eps_j for every treated arm (sigma_xi is then unused, prior only).
#   Rscript analysis/hut_model/feeding/R/build_noxi.R   (from the repository root)
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
source(file.path(HUT, "feeding/R/beh_defaults.R"))
d <- beh_defaults(readRDS(file.path(SV_OUT, "runpod/data/f3a_splPDENL_v7_feedpow4.rds")))
stopifnot(d$fed_pow == 3, d$det_pow == 2, d$K > 0)
d$K <- 0L; d$xi_a <- rep(0L, d$A)
saveRDS(d, file.path(SV_OUT, "runpod/data/f3a_splPDENL_v7_feedpow4nx.rds"))
