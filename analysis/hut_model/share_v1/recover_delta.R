# delta_k was not in the saved draws of j_f3a_splT (pod_fit_cond.R's parameter list). Recover it per draw from a
# deltamethrin pyrethroid-only new-net arm a:  L72_a = exp(alpha + sigma_0 z_r0[site] + sigma_eps0 z_eps0[j])
#   + exp(sigma_x z_rx[site] + sigma_epsx z_epsx[j]) exp(delta) exp(s(k_a))   (age 0, so no decay)
# Checked on all such arms: the recovered values must agree across arms to rounding.
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
suppressMessages(library(tidyverse))
SV <- file.path(HUT, "share_v1")
source(file.path(SV, "pyr_hazard.R"))
d <- readRDS(file.path(SV_OUT, "fits/f3a_splT.rds"))$draws; sd <- readRDS(file.path(SV_OUT, "runpod/data/f3a_splT.rds"))
arms <- which(sd$delta_a == 1 & sd$type_a == 1 & sd$age_a == 0)
rec <- sapply(arms, function(a) {
  j <- sd$trial_a[a]; s <- sd$site_t[j]
  bg <- exp(d$alpha + d$sigma_0 * d$z_r0[, s] + d$sigma_eps0 * d$z_eps0[, j])
  E <- exp(d$sigma_x * d$z_rx[, s] + d$sigma_epsx * d$z_epsx[, j])
  ka <- d$k[, sd$lat_a[a]]
  lam <- exp(rowSums(d$c_spl * t(sapply(ka, function(x) spline_basis(x, ncol(d$c_spl))))))
  log((d$L72[, a] - bg) / (E * lam))
})
cat("arms", length(arms), "; max spread across arms within a draw", signif(max(apply(rec, 1, function(r) diff(range(r)))), 3), "\n")
x <- rec[, 1]
q <- quantile(x, c(0.5, 0.025, 0.975))
cat("delta median", round(q[1], 3), "95%", round(q[2], 3), round(q[3], 3), "; exp(delta)", round(exp(q), 2), "; P(delta > 0)", round(mean(x > 0), 3), "\n")
saveRDS(x, file.path(SV_OUT, "fits/f3a_splT_delta.rds"))
