# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# nearby_km = 0 fit against joint_v5's same-seed fit (fit.R 1000 2000 2026 drop_pbo=1). rstan::extract returns the
# draws in a random order, so each parameter's sorted draws are compared
a <- readRDS("/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/joint_v5/fits/v5_ell_dual0_drop_pbo.rds")
b <- readRDS("/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/joint_v5_nearby/fits/v5_ell_dual0_drop_pbo.rds")
common <- intersect(names(a$draws), names(b$draws))
d <- sapply(common, function(p) {
  x <- as.matrix(a$draws[[p]]); y <- as.matrix(b$draws[[p]])
  max(abs(apply(x, 2, sort) - apply(y, 2, sort)))
})
cat(length(common), "parameter arrays, max abs difference of sorted draws:", max(d), "\n")
cat("min ESS", a$min_ess, b$min_ess, "max Rhat", a$max_rhat, b$max_rhat, "divergent", a$divergent, b$divergent, "\n")
