# share_v1: pyrethroid hazard of an unused net at bioassay mortality k, per posterior draw, for the k forms of
# joint_cond.stan: log hazard (pyr_form 3) exp(a + b Phi^-1(k)); power (4) eta0 + eta1 k^gamma_k; monotone spline (5)
# exp(sum_j B_j(k) c_j), cubic B-splines on the clamped knots of spline_knots() (as the Stan function bspline3).
spline_knots <- function(nb = 12) c(rep(0, 4), seq(0, 1, length.out = nb - 2)[-c(1, nb - 2)], rep(1, 4))
spline_basis <- function(k, nb = 12) splines::splineDesign(spline_knots(nb), pmin(pmax(k, 0), 1), ord = 4, outer.ok = TRUE)
pyr_h <- function(d, k) {
  if (!is.null(d$c_spl)) return(exp(as.vector(d$c_spl %*% t(spline_basis(k, ncol(d$c_spl))))))
  if (!is.null(d$gamma_k)) return(d$eta0 + d$eta1 * k^d$gamma_k)
  exp(d$a_probit + d$b_probit * qnorm(k))
}
# PBO hazard per unit phi, unused net: lambda_pyr(1) - lambda_pyr(k) (spline, power); eta1 (1 - k) (log hazard)
pbo_h <- function(d, k) {
  if (!is.null(d$c_spl) || !is.null(d$gamma_k)) return(pyr_h(d, 1) - pyr_h(d, k))
  d$eta1 * (1 - k)
}
