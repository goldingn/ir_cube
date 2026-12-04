# share_v1 conditional-share models (#75): Stan data for joint_cond.stan, log-hazard k form, from stage 2's
# nb25w3_form3 data. Writes runpod/data/<model>.rds: f1_log (one aged shift), f2_log (aged shift by type),
# f3_log (f2 + trial effect on logit share).
source("/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/share_v1/pyr_hazard.R")
S2 <- "/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/nearby_v2/stage2/runpod/data"
OUT <- "/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/share_v1/runpod/data"
d <- readRDS(file.path(S2, "nb25w3_form3.rds"))
stopifnot(d$pyr_form == 3, d$NN > 0, d$use_e == 0)
both <- d$has24 == 1 & d$has72 == 1
stopifnot(all(d$x24[both] >= d$x72[both]))
# f2a_log, f3a_log: as f2/f3 with gamma times net age in years (age_lin = 1)
for (f in list(c("f1_log", 0, 0, 0), c("f2_log", 1, 0, 0), c("f3_log", 1, 1, 0), c("f2a_log", 1, 0, 1), c("f3a_log", 1, 1, 1))) {
  x <- d; x$temper_untr <- 1; x$gamma_by_type <- as.integer(f[2]); x$trial_f <- as.integer(f[3]); x$age_lin <- as.integer(f[4])
  saveRDS(x, file.path(OUT, paste0(f[1], ".rds")))
}
# f2a_pow: F2a with the power k form (pyr_form 4) on the linear-form data (nb25w3: identical apart from pyr_form)
x <- readRDS(file.path(S2, "nb25w3.rds")); stopifnot(x$pyr_form == 0)
x$pyr_form <- 4L; x$temper_untr <- 1; x$gamma_by_type <- 1L; x$trial_f <- 0L; x$age_lin <- 1L
saveRDS(x, file.path(OUT, "f2a_pow.rds"))

# S0t: S0 (s0_log) + trial effect on log kappa; f3a_pow: F3a with the power k form
x <- readRDS(file.path(OUT, "s0_log.rds")); x$kappa_trial <- 1L; saveRDS(x, file.path(OUT, "s0t_log.rds"))
x <- readRDS(file.path(OUT, "f2a_pow.rds")); x$trial_f <- 1L; saveRDS(x, file.path(OUT, "f3a_pow.rds"))

# spline data (joint_cond.stan pyr_form 5) added to every data set (unused unless pyr_form 5); c1_mean: log pyrethroid
# hazard of the F3a log-hazard fit at k = 0.1 (posterior means of a, b: -0.99 + 1.02 qnorm(0.1) = -2.30)
for (f in list.files(OUT, "^f.*\\.rds$", full.names = TRUE)) {
  x <- readRDS(f); x$NBS <- 12L; x$knots_s <- spline_knots(12); x$c1_mean <- -0.99 + 1.02 * qnorm(0.1); saveRDS(x, f)
}
x <- readRDS(file.path(OUT, "f3a_log.rds")); x$pyr_form <- 5L; saveRDS(x, file.path(OUT, "f3a_spl.rds"))
