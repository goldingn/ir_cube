# The spline k form of the hut model: cubic B-splines on clamped knots with uniform interior knots, the basis of
# model/greta_extensions.R's bspline_basis(). The pyrethroid hazard of an unused net at bioassay mortality k is
# exp(sum_j B_j(k) c_j).
spline_knots <- function(nb = 12) c(rep(0, 4), seq(0, 1, length.out = nb - 2)[-c(1, nb - 2)], rep(1, 4))
spline_basis <- function(k, nb = 12) splines::splineDesign(spline_knots(nb), pmin(pmax(k, 0), 1), ord = 4, outer.ok = TRUE)
