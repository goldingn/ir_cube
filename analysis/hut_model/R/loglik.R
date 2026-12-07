# Log-likelihoods of the hut-trial counts of a fit, as draws x observations matrices, from its draws d (or the
# quantities of model/hut_model.R's m$likelihood at each draw); sd is the fit's model data.
#   lbb(x, n, p, phi)  the beta-binomial log pmf of x of n with mean p and concentration phi (intra-class correlation
#                      1 / (1 + phi)), elementwise; p clamped by clamp_prob()
#   mort_ll(d, sd)     mortality per arm, from L72 (cumulative 72 h hazard, background included), lf (logit 24 h share)
#                      and rho_h, with the Dirichlet-multinomial factorisation of the model: survivors to 72 h
#                      ~ BB(n, 1 - m); deaths by 24 h among the deaths by 72 h ~ BB(n - x72, f, 1 / (1 + kappa m));
#                      24 h-only arms: survivors to 24 h ~ BB(n, 1 - f m)
#   fed_ll(d, sd)      feeding, from p_fed and rho_fed
#   entry_ll(d, sd)    entry, from log_mean_d and isp_det
#   hut_ll(d, sd)      the hut-trial log-likelihood of each draw (a vector): mortality of the arms in the likelihood (PBO
#                      arms only with pbo_likelihood), feeding and entry
# p clamped to [P_FLOOR, 1 - P_FLOOR], as the model's beta-binomial clamps it (model/greta_extensions.R's p_floor), so
# that both beta shapes stay positive
P_FLOOR <- 1e-12
clamp_prob <- function(p) pmin(pmax(p, P_FLOOR), 1 - P_FLOOR)
lbb <- function(x, n, p, phi) {
  p <- clamp_prob(p); a <- p * phi; b <- (1 - p) * phi
  lbeta(x + a, n - x + b) - lbeta(a, b) + lchoose(n, x)
}
# data v at every draw: draws x length(v), for draws x observations matrices of nr rows
by_draw <- function(v, nr) matrix(v, nr, length(v), byrow = TRUE)
mort_ll <- function(d, sd) {
  m <- -expm1(-d$L72); f <- plogis(d$lf); kap <- (1 - d$rho_h) / d$rho_h; nr <- nrow(m)
  h72 <- which(sd$has72 == 1); o24 <- which(sd$has24 == 1 & sd$has72 == 0)
  bd <- which(sd$has24 == 1 & sd$has72 == 1 & sd$n_a - sd$x72 > 0)
  ll <- matrix(0, nr, ncol(m))
  ll[, h72] <- lbb(by_draw(sd$x72[h72], nr), by_draw(sd$n_a[h72], nr), 1 - m[, h72, drop = FALSE], kap)
  ll[, bd] <- ll[, bd] + lbb(by_draw(sd$n_a[bd] - sd$x24[bd], nr), by_draw(sd$n_a[bd] - sd$x72[bd], nr),
                             f[, bd, drop = FALSE], kap * m[, bd, drop = FALSE])
  ll[, o24] <- lbb(by_draw(sd$x24[o24], nr), by_draw(sd$n_a[o24], nr), 1 - f[, o24, drop = FALSE] * m[, o24, drop = FALSE],
                   kap)
  ll
}
fed_ll <- function(d, sd) {
  rho <- d$rho_fed[, sd$hut_f, drop = FALSE]
  nr <- nrow(rho)
  lbb(by_draw(sd$y_f, nr), by_draw(sd$n_f, nr), d$p_fed, (1 - rho) / rho)
}
entry_ll <- function(d, sd) {
  y <- by_draw(sd$y_d, nrow(d$log_mean_d))
  matrix(dnbinom(y, size = 1 / d$isp_det^2, mu = exp(d$log_mean_d), log = TRUE), nrow(y))
}
hut_ll <- function(d, sd) {
  in_likelihood <- sd$type_a != 2 | sd$pbo_likelihood == 1
  feeding_entry <- if (!is.null(sd$y_f)) rowSums(fed_ll(d, sd)) + rowSums(entry_ll(d, sd)) else 0
  rowSums(mort_ll(d, sd)[, in_likelihood, drop = FALSE]) + feeding_entry
}
