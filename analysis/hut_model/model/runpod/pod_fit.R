# Pod side: fit the hut model (hut_model.stan, fit_model.R) to data/<name>.rds in the job folder; writes fits/<name>.rds.
#   Rscript pod_fit.R <name> ...
for (p in c("rstan")) if (!requireNamespace(p, quietly = TRUE)) install.packages(p, Ncpus = 8)
suppressMessages(library(rstan))
rstan_options(auto_write = TRUE)
source("fit_model.R")
mod <- stan_model("hut_model.stan")
for (name in commandArgs(TRUE)) {
  d <- readRDS(file.path("data", paste0(name, ".rds")))
  saveRDS(fit_hut_model(mod, d, name), file.path("fits", paste0(name, ".rds")))
}
