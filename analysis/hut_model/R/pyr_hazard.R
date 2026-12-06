# Hazards of an unused net against bioassay mortality k, per posterior draw (draws in rows, k in columns), for the k
# forms of model/hut_model.stan.
#   spline           log lambda_pyr(k) = sum_j B_j(k) c_j, cubic B-splines on the clamped knots of spline_knots() (as
#                    the Stan function bspline3)
#   linear           lambda_pyr(k) = eta0 + eta1 k
#   Churcher et al.  pyrethroid-only hut mortality P(k) = 1 / (1 + (k / b)^-a), dual-AI D(k) = inv_logit(alpha_1 +
#                    alpha_2 P(k)), as hazards -log(1 - P), -log(1 - D)
#   Nash et al.      as Churcher et al., with the logistic P(k) = inv_logit(beta_N (k - alpha_N))
# d: a fit's draws (read_draws() in fit_data.R). pyr_h() and pbo_h() return the draws x k matrix as a vector (column-major;
# one value per draw at a single k).
spline_knots <- function(nb = 12) c(rep(0, 4), seq(0, 1, length.out = nb - 2)[-c(1, nb - 2)], rep(1, 4))
spline_basis <- function(k, nb = 12) splines::splineDesign(spline_knots(nb), pmin(pmax(k, 0), 1), ord = 4, outer.ok = TRUE)
# pyrethroid hazard lambda_pyr(k): spline (draws with c_spl) or linear (eta0, eta1)
pyr_h <- function(d, k) {
  as.vector(if (!is.null(d$c_spl)) exp(d$c_spl %*% t(spline_basis(k, ncol(d$c_spl)))) else d$eta0 + outer(d$eta1, k))
}
# hazard PBO restores per unit phi: lambda_pyr(1) - lambda_pyr(k)
pbo_h <- function(d, k) pyr_h(d, 1) - pyr_h(d, k)
# Churcher et al.'s curves as hazards, from a matrix cf of (a, b, alpha_1, alpha_2), one row per draw: pyrethroid-only
# HP and dual-AI HD
churcher_h <- function(cf, k) {
  P <- plogis(cf[, 1] * outer(-log(cf[, 2]), log(k), "+"))
  list(HP = -log1p(-P), HD = -log1p(-plogis(cf[, 3] + cf[, 4] * P)))
}
# the same with Nash et al.'s logistic P(k), cf a matrix of (beta_N, alpha_N, alpha_1, alpha_2) (nash_beta, nash_alpha,
# chf_al1, chf_al2)
nash_h <- function(cf, k) {
  P <- plogis(cf[, 1] * outer(-cf[, 2], k, "+"))
  list(HP = -log1p(-P), HD = -log1p(-plogis(cf[, 3] + cf[, 4] * P)))
}
