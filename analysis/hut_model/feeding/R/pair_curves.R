# The model's between-net mortality log ratio for unused nets against bioassay mortality k (#75, 6 Dec 2026), for a
# typical trial of each region: log of the first net's insecticide killing hazard over the second's (each floored at
# FL = 0.02, as check_panel.R), at 72 h and at 24 h (24 h: the net's 24 h hazard minus its untreated arm's), both nets
# at the same k; background and 24 h share as fitted, product effects 0. Returns posterior mean and pointwise 95% on a k
# grid, and the draws (for inversion).
#   source(); pc <- pair_curves(fit)   pc$curves (region, pair, time, k, m, lo, hi)
suppressMessages(library(tidyverse))
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R")); source(file.path(HUT, "share_v1", "pyr_hazard.R"))
pair_curves <- function(fit, FL = 0.02, nd = 2000) {
  sd <- readRDS(file.path(SV_OUT, "runpod/data", paste0(fit, ".rds"))); D <- readRDS(file.path(SV_OUT, "fits", paste0(fit, ".rds")))$draws
  set.seed(1); i <- sample(length(D$alpha), nd)
  kg <- seq(0.005, 0.995, by = 0.01); cs <- D$c_spl[i, ]; lg <- cs %*% t(spline_basis(kg, ncol(cs))); cN <- cs[, ncol(cs)]; g1 <- exp(cN)
  bg <- exp(as.vector(D$alpha[i])); fsh <- plogis(D$beta_f[i, ])   # 24 h share by type: untreated, pyrethroid-only, PBO, dual-AI
  pairs <- list(`PBO / Pyrethroid-only` = c(3, 2), `Dual-AI / Pyrethroid-only` = c(4, 2), `Dual-AI / PBO` = c(4, 3))
  curves <- map_dfr(c("East", "West and Central"), function(rg) {
    R <- exp((if (rg == "East") exp(D$log_rho_or[i, 1]) else 1) * (lg - cN)); ph <- as.vector(if (rg == "East") D$phi_E[i] else D$phi[i])
    H <- list(0 * R, g1 * R, as.vector(D$ell_B[i]) * g1 * R + ph * g1 * (1 - R), g1 * R + as.vector(D$eta_chl[i]))
    ins24 <- lapply(1:4, function(ty) -log(1 - fsh[, ty] * (1 - exp(-(bg + H[[ty]])))) + log(1 - fsh[, 1] * (1 - exp(-bg))))
    imap_dfr(pairs, function(pp, nm) {
      r72 <- log(pmax(H[[pp[1]]], FL)) - log(pmax(H[[pp[2]]], FL)); r24 <- log(pmax(ins24[[pp[1]]], FL)) - log(pmax(ins24[[pp[2]]], FL))
      bind_rows(tibble(time = "72 h", k = kg, m = colMeans(r72), lo = apply(r72, 2, quantile, 0.025), hi = apply(r72, 2, quantile, 0.975)),
                tibble(time = "24 h", k = kg, m = colMeans(r24), lo = apply(r24, 2, quantile, 0.025), hi = apply(r24, 2, quantile, 0.975))) %>% mutate(pair = nm)
    }) %>% mutate(region = rg)
  })
  list(curves = curves, sd = sd, D = D, i = i, pairs = pairs)
}
