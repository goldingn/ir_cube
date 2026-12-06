# The compiled hut model (model/hut_model.stan, rstan), cached in HUT_OUT/models: compiled once, again only when the
# model code changes.   mod <- hut_stan_model()
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
suppressMessages(library(rstan))
hut_stan_model <- function() {
  src <- file.path(HUT, "model/hut_model.stan")
  dst <- file.path(out_dir("models"), "hut_model.stan")
  if (!file.exists(dst) || !identical(readLines(src), readLines(dst))) file.copy(src, dst, overwrite = TRUE)
  rstan_options(auto_write = TRUE)
  stan_model(dst)
}
