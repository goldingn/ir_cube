# Fit the hut model: Stan data HUT_OUT/stan_data/<fit>.rds, fit HUT_OUT/fits/<fit>.rds (fit_model.R). On the box, from
# the repository root in a memory-capped scope (on a pod: launch_runpod.sh), e.g.
#   systemd-run --user --scope -p MemoryMax=8G Rscript analysis/hut_model/model/fit.R final
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
source(file.path(HUT, "model/stan_model.R")); source(file.path(HUT, "model/fit_model.R"))
mod <- hut_stan_model()
for (name in commandArgs(TRUE)) {
  d <- readRDS(file.path(HUT_OUT, "stan_data", paste0(name, ".rds")))
  saveRDS(fit_hut_model(mod, d, name), file.path(out_dir("fits"), paste0(name, ".rds")))
}
