# feedfin, the final hut model (Nick, 6 Dec 2026 ~18:30 AWST): feedsp (reg_res 3, resistance scaling by outcome, East and
# An. funestus) with (1) the two anonymous Churcher sites whose huts Churcher 2024 Fig S7B plots as East African
# (churcher_dual_20, _22: dual_w14, dual_w16) in the East (east_s as joint_v5/common.R east_sites()); (2) the
# resistance-scaling interactions dropped (lr_int 0: additive cells); (3) the East PBO share as a deviation from the
# shared share, logit phi_E = logit phi + delta_E, delta_E ~ N(0, 0.5^2) (phi_dev 1); (4) every insecticide half-life
# (pyrethroid, PBO, chlorfenapyr) ~ lognormal(log 3, 1.5^2) (was lognormal(log 2, 1)): centred on the 3-year design
# life WHO prequalification expects of a net's insecticide, wide on the log scale (95% 0.2-57 years); the same prior
# for all insecticides (Nick); (5) sigma_g ~ N+(0, 2^2) (was 1).
#   Rscript analysis/hut_model/feeding/R/build_fin.R   (from the repository root)
suppressMessages(library(tidyverse))
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R")); source(file.path(HUT, "share_v1", "fit_data.R"))
source(file.path(HUT, "feeding/R/beh_defaults.R"))
d <- beh_defaults(readRDS(file.path(SV_OUT, "runpod/data/f3a_splPDENL_v7_feedsp.rds")))
stopifnot(d$reg_res == 3, d$phi_region == 1, d$lr_int == 1, d$phi_dev == 0)
sites <- unique(read_csv(file.path(fit_data("f3a_splPDENL_v7_feedsp")$dir, "trials.csv"), show_col_types = FALSE)$site)
stopifnot(length(sites) == d$S)
east <- as.integer(str_detect(sites, "_(Tanzania|Uganda|Ethopia|Ethiopia|Kenya)$") | sites %in% c("churcher_dual_20", "churcher_dual_22"))
cat("sites changed to East:", sites[east != d$east_s], "\n"); stopifnot(all(east >= d$east_s), sum(east != d$east_s) == 2)
d$east_s <- east
d$lr_int <- 0L; d$phi_dev <- 1L; d$T_half_mu <- log(3); d$T_half_sd <- c(1.5, 1.5, 1.5); d$sg_sd <- 2
saveRDS(d, file.path(SV_OUT, "runpod/data/f3a_splPDENL_v7_feedfin.rds"))
