# feedsplit (Nick, 6 Dec 2026 ~08:30 AWST): feedro (reg_res 2, no feeding power) with the feeding power split into one
# power per component it scales (fed_pow 2; joint_cond.stan header): exposure (site and trial), era, dual-AI arm, product,
# PBO net, pyrethroid age decay, PBO-net age factor, chlorfenapyr age decay. Data = feedro's with fed_pow = 2.
#   Rscript analysis/hut_model/feeding/R/build_split.R   (from the repository root)
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
source(file.path(HUT, "feeding/R/beh_defaults.R"))
d <- beh_defaults(readRDS(file.path(SV_OUT, "runpod/data/f3a_splPDENL_v7_feedro.rds")))
stopifnot(d$reg_res == 2, d$fed_pow == 0, d$det_pow == 0, d$NH == 2, d$beh_split == 1, d$pyr_form == 5, d$prod_net == 1)
d$fed_pow <- 2L
saveRDS(d, file.path(SV_OUT, "runpod/data/f3a_splPDENL_v7_feedsplit.rds"))
