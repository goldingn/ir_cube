# Fit the hut model: model data HUT_OUT/model_data/<fit>.rds, fit HUT_OUT/fits/<fit>.rds (fit_model.R). From the
# repository root, in a memory-capped scope (on a pod: launch_runpod.sh), e.g.
#   systemd-run --user --scope -p MemoryMax=6G Rscript analysis/hut_model/model/fit.R final
# TensorFlow runs on 2 threads (greta's 4 chains in one process use about 2.4 cores).
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
source(file.path(HUT, "..", "..", "R", "greta_setup.R"))
start_greta(threads = 2)
source(file.path(HUT, "model/fit_model.R"))
for (name in commandArgs(TRUE)) {
  d <- readRDS(file.path(HUT_OUT, "model_data", paste0(name, ".rds")))
  saveRDS(fit_hut_model(d, name), file.path(out_dir("fits"), paste0(name, ".rds")))
}
