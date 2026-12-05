# (joint_v5 copy of joint_v5_nearby/runpod/pod_common.R; run names as joint_v5/common.R)
# Pod-side stand-in for common.R: the job directory holds the Stan data of each run, built on the Linux box by
# runpod/export_data.R (stan_data_v5(opts), untempered), so the pod needs neither the data tables nor joint_v4's code.
# Installs rstan (and the few tidyverse packages used) if the image lacks them.
for (p in c("rstan", "dplyr", "purrr", "readr", "tibble", "stringr")) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p, Ncpus = 8)
}
suppressMessages({library(rstan); library(dplyr); library(purrr); library(readr); library(tibble); library(stringr)})
V5 <- getwd()
default_opts_v5 <- list(ell_dual = 0, drop_pbo = 0, pyr_form = 0, phi_region = 0)
parse_opts_v5 <- function(args) {
  kv <- str_split_fixed(args, "=", 2)
  modifyList(default_opts_v5, setNames(as.list(as.numeric(kv[, 2])), kv[, 1]))
}
run_name_v5 <- function(opts) {
  paste0("v5_ell_dual", opts$ell_dual, if (opts$pyr_form != 0) paste0("_form", opts$pyr_form),
         if (opts$phi_region == 1) "_phi_region", if (opts$drop_pbo == 1) "_drop_pbo",
         if (!is.null(opts$data) && opts$data != 5) paste0("_d", opts$data))
}
stan_data_v5 <- function(opts = default_opts_v5, temper_pyr = 1, temper_pbo = 1, temper_dual = 1) {
  d <- readRDS(file.path(V5, "data", paste0(run_name_v5(opts), ".rds")))
  d$temper_pyr <- temper_pyr; d$temper_pbo <- temper_pbo; d$temper_dual <- temper_dual
  d
}
