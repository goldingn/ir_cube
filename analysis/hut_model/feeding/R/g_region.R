# Unused-net pyrethroid hazard by region, g_r(k) at k = 0.2, 0.5, 0.8 (and 1): West and Central g(k); East
# exp(log g(1) + rho_E (log g(k) - log g(1))), rho_E = exp(log_rhoE) (reg_res; 1 without it). Posterior median (95% CrI).
#   Rscript g_region.R <fit> ...
suppressMessages(library(tidyverse))
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
SV <- file.path(HUT, "share_v1"); source(file.path(SV, "pyr_hazard.R"))
q <- function(x) sprintf("%.3f (%.3f-%.3f)", median(x), quantile(x, 0.025), quantile(x, 0.975))
for (fit in commandArgs(TRUE)) {
  d <- readRDS(file.path(SV_OUT, "fits", paste0(fit, ".rds")))$draws
  for (v in names(d)) if (length(dim(d[[v]])) == 1) d[[v]] <- as.vector(d[[v]])
  rho <- if (is.null(d$log_rhoE)) rep(1, length(d$alpha)) else exp(d$log_rhoE)
  lg1 <- d$c_spl[, ncol(d$c_spl)]
  cat("\n==", fit, "; rho_E", q(rho), "\n")
  for (k in c(0.2, 0.5, 0.8, 1)) {
    g <- pyr_h(d, k); gE <- exp(lg1 + rho * (log(g) - lg1))
    cat(sprintf("  k = %.1f  West and Central %s   East %s\n", k, q(g), q(gE)))
  }
}
