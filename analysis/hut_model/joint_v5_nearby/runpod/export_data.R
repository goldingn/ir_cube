# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# Saves stan_data_v5(opts) for each run given (one quoted option string per argument, e.g. "drop_pbo=1 nearby_km=50")
# to runpod/data/<run name>.rds, for the pod jobs (pod_common.R)
source("/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/joint_v5_nearby/common.R")
dir.create(file.path(V5, "runpod", "data"), showWarnings = FALSE)
for (a in commandArgs(TRUE)) {
  opts <- parse_opts_v5(str_split(a, " ")[[1]])
  saveRDS(stan_data_v5(opts), file.path(V5, "runpod", "data", paste0(run_name_v5(opts), ".rds")))
  cat(run_name_v5(opts), "\n")
}
