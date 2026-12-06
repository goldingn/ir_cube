# Ratio of the feeding-prevention effect of a new dual-AI net to a new pyrethroid-only net against bioassay mortality k,
# for hut-model fits compared (#75, Nick 6 Dec 2026): typical trial (exposure 1: site, trial and product effects 0, era
# 0), each region's feeding resistance scaling. Feeding insecticide hazard (the term in -log P(fed)):
#   pyrethroid-only F_p = lam_fed P^a, dual-AI F_d = lam_fed P^a + lam_fed_c C^b, P = g(1) R_feed,r(k), C = eta_chl
#   (fed_pow 1: a = b = gam_fed; fed_pow 3: a, b = zeta_fc; fed_pow 0: a = b = 1).
# Reported: hazard ratio F_d / F_p, and the ratio of feeding prevented, (1 - exp(-F_d)) / (1 - exp(-F_p)); posterior
# median (95% CrI).
#   Rscript analysis/hut_model/feeding/R/fed_ratio.R <fit> <fit> ...
suppressMessages(library(tidyverse))
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R")); source(file.path(HUT, "share_v1", "pyr_hazard.R"))
kk <- c(0.1, 0.3, 0.5, 0.7, 0.9)
res <- map_dfr(commandArgs(TRUE), function(fit) {
  D <- readRDS(file.path(SV_OUT, "fits", paste0(fit, ".rds")))$draws; sd <- readRDS(file.path(SV_OUT, "runpod/data", paste0(fit, ".rds")))
  cs <- D$c_spl; lg <- cs %*% t(spline_basis(kk, ncol(cs))); cN <- cs[, ncol(cs)]
  pw <- switch(as.character(sd$fed_pow), `0` = cbind(1, 1), `1` = cbind(as.vector(D$gam_fed), as.vector(D$gam_fed)), `3` = D$zeta_fc)
  map_dfr(c("East", "West and Central"), function(rg) {
    psi <- exp(D$log_rho_or[, if (rg == "East") 3 else 2])
    P <- exp(cN + psi * (lg - cN)); C <- as.vector(D$eta_chl)
    Fp <- as.vector(D$lam_fed) * P^pw[, 1]; Fd <- Fp + as.vector(D$lam_fed_c) * C^pw[, 2]
    q <- function(x) apply(x, 2, quantile, c(0.5, 0.025, 0.975))
    hr <- q(Fd / Fp); pr <- q((1 - exp(-Fd)) / (1 - exp(-Fp)))
    tibble(fit = str_remove(fit, "f3a_splPDENL_v7_"), region = rg, k = kk,
           hazard_ratio = sprintf("%.2f (%.2f-%.2f)", hr[1, ], hr[2, ], hr[3, ]), prevented_ratio = sprintf("%.2f (%.2f-%.2f)", pr[1, ], pr[2, ], pr[3, ]))
  })
})
options(width = 200); print(as.data.frame(res %>% arrange(region, k, fit)))
