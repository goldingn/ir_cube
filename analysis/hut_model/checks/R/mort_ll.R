# Pointwise mortality log likelihood per arm of a hut-model fit (any k form), from the saved L72 (cumulative 72 h
# hazard, background included where the k form has it) and lf (logit 24 h share), with the Dirichlet-multinomial
# factorisation of the model; the arms whose mortality carries no likelihood in the fit are the caller's to drop. x24, x72
# are survivor counts: survivors to 72 h ~ BB(n, 1 - m); deaths by 24 h among the deaths by 72 h ~ BB(n - x72, f,
# 1 / (1 + kappa m)); 24 h-only arms: survivors to 24 h ~ BB(n, 1 - f m).
#   mort_ll(d, sd)   d: the fit's draws, sd: its Stan data; returns draws x arms
lbb_m <- function(x, n, p, phi) {   # beta-binomial log pmf, draws x arms matrices p, phi; x, n vectors over arms
  p <- pmin(pmax(p, 1e-12), 1 - 1e-12); a <- p * phi; b <- (1 - p) * phi
  sweep(lbeta(sweep(a, 2, x, "+"), sweep(b, 2, n - x, "+")) - lbeta(a, b), 2, lchoose(n, x), "+")
}
mort_ll <- function(d, sd) {
  m <- 1 - exp(-d$L72); f <- plogis(d$lf); rh <- as.vector(d$rho_h); kap <- (1 - rh) / rh
  phi <- matrix(kap, nrow(m), ncol(m))
  both <- sd$has24 == 1 & sd$has72 == 1; o72 <- sd$has72 == 1 & sd$has24 == 0; o24 <- sd$has24 == 1 & sd$has72 == 0
  ll <- matrix(0, nrow(m), ncol(m))
  ll[, both | o72] <- lbb_m(sd$x72[both | o72], sd$n_a[both | o72], 1 - m[, both | o72, drop = FALSE], phi[, both | o72, drop = FALSE])
  bd <- which(both & sd$n_a - sd$x72 > 0)
  ll[, bd] <- ll[, bd] + lbb_m(sd$n_a[bd] - sd$x24[bd], sd$n_a[bd] - sd$x72[bd], f[, bd, drop = FALSE], kap * m[, bd, drop = FALSE])
  ll[, o24] <- lbb_m(sd$x24[o24], sd$n_a[o24], 1 - f[, o24, drop = FALSE] * m[, o24, drop = FALSE], phi[, o24, drop = FALSE])
  ll
}
