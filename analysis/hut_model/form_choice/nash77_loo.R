# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# LOO on the saved Nash-model fits to the 77 public Database A1 rows
# (fits made 30 Nov in nash_replicate/; no model is run here).
suppressMessages({library(rstan); library(loo)})
dir <- "/home/nick/ir_cube_checks/2026-11-30_epi_impact/nash_replicate/nash_fits"
res <- list()
for (form in c("logistic", "loglogistic")) {
  o <- readRDS(file.path(dir, paste0("D77_All_", form, ".rds")))
  fit <- if (inherits(o, "stanfit")) o else o$fit
  ll <- extract_log_lik(fit, parameter_name = "logLikelihood", merge_chains = FALSE)
  r_eff <- relative_eff(exp(ll))
  res[[form]] <- loo(ll, r_eff = r_eff)
  cat(form, "\n"); print(res[[form]])
  rm(o, fit, ll); gc()
}
print(loo_compare(res))
