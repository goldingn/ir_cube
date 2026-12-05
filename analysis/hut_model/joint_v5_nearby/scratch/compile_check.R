# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# compile the model once and check the data: with nearby_km = 0 the joint_v5 fields are unchanged
source("/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/joint_v5_nearby/common.R")
rstan_options(auto_write = TRUE)
model <- stan_model(file.path(V5, "joint_v5_nearby.stan"))
o0 <- parse_opts_v5(c("drop_pbo=1"))
d0 <- stan_data_v5(o0)
d5 <- local({ e <- new.env(); sys.source("/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/joint_v5/common.R", e); e$stan_data_v5(e$parse_opts_v5("drop_pbo=1")) })
stopifnot(identical(d0[names(d5)], d5))
o <- parse_opts_v5(c("drop_pbo=1", "nearby_km=50", "nearby_window=0", "loc_slope=1"))
d <- stan_data_v5(o)
cat(run_name_v5(o0), run_name_v5(o), "\n")
cat("NN", d$NN, "NLOC", d$NLOC, "NG", d$NG, "\n")
nb <- nearby_records(o)
east <- str_detect(nb$site, "_(Tanzania|Uganda|Ethopia|Ethiopia|Kenya)")
cat("east bioassays", sum(east), "\n")
