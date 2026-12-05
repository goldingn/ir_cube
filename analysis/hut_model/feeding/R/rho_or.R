# reg_res 2 fits: the five log rho_or (kill East; feed WC, East; enter WC, East; rho_kill,WC = 1), R_or(k) = exp(rho_or s(k)),
# s(k) = log g(k) - log g(1), at k = 0.2, 0.5, 0.8 by outcome and region, and the posterior correlation of log rho_feed,r
# with the feeding power gam_fed (Nick's zeta) and log gam_fed. Posterior median (95% CrI).   Rscript rho_or.R <fit>
suppressMessages(library(tidyverse))
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
SV <- file.path(HUT, "share_v1"); source(file.path(SV, "pyr_hazard.R"))
q <- function(x) sprintf("%.3f (%.3f-%.3f)", median(x), quantile(x, 0.025), quantile(x, 0.975))
fit <- commandArgs(TRUE)[1]
d <- readRDS(file.path(SV_OUT, "fits", paste0(fit, ".rds")))$draws
for (v in names(d)) if (length(dim(d[[v]])) == 1) d[[v]] <- as.vector(d[[v]])
L <- cbind(0, d$log_rho_or); colnames(L) <- c("kill WC", "kill East", "feed WC", "feed East", "enter WC", "enter East")
cat("log rho_or:\n"); for (j in 2:6) cat(sprintf("  %-11s %s   rho %s\n", colnames(L)[j], q(L[, j]), q(exp(L[, j]))))
lg1 <- d$c_spl[, ncol(d$c_spl)]
cat("R_or(k) = exp(rho_or s(k)):\n")
for (k in c(0.2, 0.5, 0.8)) {
  s <- log(pyr_h(d, k)) - lg1
  cat(sprintf("  k = %.1f: s(k) %s\n", k, q(s)))
  for (j in 1:6) cat(sprintf("    %-11s %s\n", colnames(L)[j], q(exp(exp(L[, j]) * s))))
}
if (!is.null(d$gam_fed)) cat("posterior correlation with gam_fed (log gam_fed): feed WC", sprintf("%.2f (%.2f)", cor(L[, 3], d$gam_fed), cor(L[, 3], log(d$gam_fed))),
    "; feed East", sprintf("%.2f (%.2f)", cor(L[, 4], d$gam_fed), cor(L[, 4], log(d$gam_fed))), "\n")
