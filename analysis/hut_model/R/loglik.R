# Log-likelihoods of the hut-trial counts of a fit, as draws x observations matrices, from its draws d (or the
# quantities of model/hut_model.R's m$likelihood at each draw); sd is the fit's model data. Mortality per arm is
# checks/R/mort_ll.R's mort_ll(d, sd).
#   fed_ll(d, sd)     feeding, from p_fed and rho_fed
#   entry_ll(d, sd)   entry, from log_mean_d and isp_det
#   hut_ll(d, sd)     the hut-trial log-likelihood of each draw (a vector): mortality of the arms in the likelihood (PBO
#                     arms only with pbo_likelihood), feeding and entry
source(file.path(HUT, "checks/R/mort_ll.R"))
fed_ll <- function(d, sd) {
  rho <- as.matrix(d$rho_fed)[, sd$hut_f, drop = FALSE]
  lbb_m(sd$y_f, sd$n_f, d$p_fed, (1 - rho) / rho)
}
entry_ll <- function(d, sd) {
  y <- matrix(sd$y_d, nrow(d$log_mean_d), sd$ND, byrow = TRUE)
  matrix(dnbinom(y, size = 1 / as.vector(d$isp_det)^2, mu = exp(d$log_mean_d), log = TRUE), nrow(y))
}
hut_ll <- function(d, sd) {
  in_likelihood <- sd$type_a != 2 | sd$pbo_likelihood == 1
  feeding_entry <- if (sd$NF > 0) rowSums(fed_ll(d, sd)) + rowSums(entry_ll(d, sd)) else 0
  rowSums(mort_ll(d, sd)[, in_likelihood, drop = FALSE]) + feeding_entry
}
