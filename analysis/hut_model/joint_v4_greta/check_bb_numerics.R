# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# greta's beta-binomial at small rho: the log density and its derivative with respect to log rho, from greta's
# beta_binomial() (lbeta as lgamma(a) + lgamma(b) - lgamma(a + b)) and from model.R's betabinomial_p_rho_limit() (the
# same, with the binomial limit below rho = 1e-8, as joint_v4.stan), against an exact reference computed without
# cancellation: with a = q phi, b = (1 - q) phi, phi = (1 - rho) / rho,
#   log BB = log Bin(x | n, q) + sum_{i < x} log1p(i / a) + sum_{j < n - x} log1p(j / b) - sum_{k < n} log1p(k / phi)
#   d log BB / d phi = (- sum_i i / (a + i) - sum_j j / (b + j) + sum_k k / (phi + k)) / phi
# Arm sizes as the data (hut arms 4 to 3,804 mosquitoes; bioassays 50 to 401). Small: 1 TensorFlow thread.
#   Rscript check_bb_numerics.R    -> outputs/check_bb_numerics.csv and a summary by rho
G <- "/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/joint_v4_greta"
source("/home/nick/Dropbox/github/ir_cube/R/greta_setup.R")
start_greta(threads = 1)
source(file.path(G, "model.R"))
tf <- tensorflow::tf
`%as%` <- tensorflow::`%as%`

cases <- expand.grid(rho = 10^-(1:14), n = c(50, 500, 4000), surv = c(0.02, 0.3, 0.9), q = c(0.03, 0.5, 0.95))
cases$x <- round(cases$n * cases$surv)

exact <- with(cases, t(mapply(function(rho, n, x, q) {
  phi <- (1 - rho) / rho
  a <- q * phi
  b <- (1 - q) * phi
  i <- seq_len(x) - 1
  j <- seq_len(n - x) - 1
  k <- seq_len(n) - 1
  c(lp = dbinom(x, n, q, log = TRUE) + sum(log1p(i / a)) + sum(log1p(j / b)) - sum(log1p(k / phi)),
    dlp_dphi = (-sum(i / (a + i)) - sum(j / (b + j)) + sum(k / (phi + k))) / phi)
}, rho, n, x, q)))
cases$exact <- exact[, "lp"]
# d / d log rho = (d phi / d log rho) d / d phi, with d phi / d log rho = -1 / rho
cases$exact_dlogrho <- -exact[, "dlp_dphi"] / cases$rho
cases$binomial <- dbinom(cases$x, cases$n, cases$q, log = TRUE)

# log density and d / d log rho from a greta distribution class, its parameters as tensors
as_tf <- function(x) tf$constant(x, dtype = tf$float64)
greta_lp <- function(class, make_parameters) {
  log_rho <- tf$Variable(log(cases$rho), dtype = tf$float64)
  with(tf$GradientTape() %as% tape, {
    lp <- class$public_methods$tf_distrib(make_parameters(tf$exp(log_rho)), NULL)$log_prob(as_tf(cases$x))
  })
  list(lp = as.numeric(lp), d = as.numeric(tape$gradient(lp, log_rho)))
}
default <- greta_lp(greta::.internals$nodes$distribution_classes$beta_binomial_distribution, function(rho) {
  phi <- (1 - rho) / rho
  list(size = as_tf(cases$n), alpha = as_tf(cases$q) * phi, beta = (1 - as_tf(cases$q)) * phi)
})
helper <- greta_lp(betabinomial_p_rho_limit_distribution, function(rho) {
  list(size = as_tf(cases$n), p = as_tf(cases$q), rho = rho)
})
cases$greta_default <- default$lp
cases$greta_default_dlogrho <- default$d
cases$helper <- helper$lp
cases$helper_dlogrho <- helper$d

dir.create(file.path(G, "outputs"), showWarnings = FALSE)
write.csv(cases, file.path(G, "outputs", "check_bb_numerics.csv"), row.names = FALSE)
# by rho: the largest absolute error (nats) of each against the exact log density, and of the binomial limit; the
# largest absolute error of d / d log rho
summary <- do.call(rbind, lapply(split(cases, cases$rho), function(s) data.frame(
  rho = s$rho[1],
  greta_default = max(abs(s$greta_default - s$exact)),
  helper = max(abs(s$helper - s$exact)),
  binomial_limit = max(abs(s$binomial - s$exact)),
  dlogrho_exact_max = max(abs(s$exact_dlogrho)),
  dlogrho_greta_default_err = max(abs(s$greta_default_dlogrho - s$exact_dlogrho)),
  dlogrho_helper_err = max(abs(s$helper_dlogrho - s$exact_dlogrho)))))
summary <- summary[order(-summary$rho), ]
write.csv(summary, file.path(G, "outputs", "check_bb_numerics_summary.csv"), row.names = FALSE)
options(width = 150)
print(signif(summary, 3), row.names = FALSE)
