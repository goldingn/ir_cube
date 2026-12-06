# Centring constants for the feeding and entering insecticide terms of feedfin (model.R): each term is
# lam x^zeta, and for the pyrethroid terms log x = L0 + rho D, with L0 the log of the term without resistance scaling
# (log exposure + log product effect + log g(1) + log decay) and D = log g(k) - log g(1) <= 0 scaled by
# rho = exp(lr_outcome + lr_east east + lr_funestus funestus). The sampler takes log lam' = log lam + zeta (a + exp(lr) b)
# (pyrethroid terms) or log lam + zeta a (chlorfenapyr terms) in place of log lam, with a and b fixed: the means of
# L0 and D (or of log x) over the treated observations and the Stan fit's posterior draws. Any constants give the same
# model (the prior of lam' given zeta and lr is lam's shifted); these only make lam' nearly independent of zeta and lr.
# Plain R.
#   Rscript analysis/hut_model/greta_final/centring_constants.R   (from the repository root)
# Adds `centre` to data/f3a_splPDENL_v7_feedfin.rds: a named vector (fed_a, fed_b, fed_c, det_a, det_b, det_c).
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
GF <- file.path(HUT_OUT, "greta_final")
fit_name <- "f3a_splPDENL_v7_feedfin"
d <- readRDS(file.path(GF, "data", paste0(fit_name, ".rds")))
s <- readRDS(file.path(SV_OUT, "fits", paste0(fit_name, ".rds")))$draws
rows <- round(seq(1, nrow(s$k), length.out = 500))

# the cubic B-spline basis (joint_cond.stan's bspline3), in R
bspline3 <- function(x0, kn, nb) {
  nk <- length(kn)
  x <- min(max(x0, kn[1]), kn[nk] - 1e-10)
  B <- as.numeric(x >= kn[-nk] & x < kn[-1])
  for (p in 1:3) for (i in seq_len(nk - 1 - p)) {
    a <- if (kn[i + p] > kn[i]) (x - kn[i]) / (kn[i + p] - kn[i]) * B[i] else 0
    b <- if (kn[i + p + 1] > kn[i + 1]) (kn[i + p + 1] - x) / (kn[i + p + 1] - kn[i + 1]) * B[i + 1] else 0
    B[i] <- a + b
  }
  B[seq_len(nb)]
}

constants <- function(arm, lrc_offset) {
  type <- d$type_a[arm]
  pyr <- arm[type %in% c(1, 3)]                      # pyrethroid-only and dual-AI (PBO nets' terms differ in form)
  dual <- arm[type == 3]
  site <- d$site_t[d$trial_a]
  cell <- 2 * d$east_s[site] + d$fun_t[d$trial_a]   # Stan's region and species cell
  L0 <- D <- matrix(NA, length(rows), length(pyr))
  for (r in seq_along(rows)) {
    i <- rows[r]
    lg <- vapply(s$k[i, d$lat_a[pyr]], function(k) sum(bspline3(k, d$knots_s, d$NBS) * s$c_spl[i, ]), 1)
    D[r, ] <- lg - s$c_spl[i, d$NBS]
    rho <- exp(s$lrc[i, lrc_offset + cell[pyr]])
    H <- if (lrc_offset == 5) s$Hf else s$Hd           # the net hazard with the outcome's pyrethroid term
    L0[r, ] <- log(H[i, pyr] - s$Hc[i, pyr]) - rho * D[r, ]
  }
  c(a = mean(L0), b = mean(D), c = mean(log(s$Hc[rows, dual])))
}
fed <- constants(d$a_f, 5)
det <- constants(d$a_d, 9)
d$centre <- c(fed_a = fed[["a"]], fed_b = fed[["b"]], fed_c = fed[["c"]],
              det_a = det[["a"]], det_b = det[["b"]], det_c = det[["c"]])
print(d$centre)
saveRDS(d, file.path(GF, "data", paste0(fit_name, ".rds")))
