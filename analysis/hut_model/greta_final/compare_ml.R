# Stepping-stone log marginal likelihoods, greta (stepping_stone.R, jobs/ss_<fit>/) against Stan (share_v1's
# pod_ss_cond.R, share_v1/jobs/box_kform_fin/ml/): the totals with their SEs, greta minus Stan over the combined SE, the
# differences from the spline model, and per step (step-wise z-scores). Plain R.
#   Rscript analysis/hut_model/greta_final/compare_ml.R   (from the repository root)
# Writes outputs/ml_comparison.csv and outputs/ml_steps.csv.
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
GF <- file.path(HUT_OUT, "greta_final")
fits <- c(spline = "kf_spl_fin", linear = "kf_lin_fin", churcher_fixed = "kf_cfix_fin", churcher_refit = "kf_cfree_fin")
jobs <- c(kf_spl_fin = "ss_kf_spl", kf_lin_fin = "ss_kf_lin", kf_cfix_fin = "ss_kf_cfix", kf_cfree_fin = "ss_kf_cfree")
stan_ml <- file.path(SV_OUT, "jobs/box_kform_fin/ml")
steps <- do.call(rbind, lapply(fits, function(f) {
  g <- read.csv(file.path(GF, "jobs", jobs[[f]], "steps.csv"))
  s <- read.csv(file.path(stan_ml, paste0("steps_", f, ".csv")))
  g <- g[order(g$step), ]
  m <- merge(g[, c("step", "power", "log_r", "se", "ess", "rejections")],
             s[, c("step", "log_r", "se", "ess", "divergent")], by = "step", suffixes = c("_greta", "_stan"))
  m$z <- (m$log_r_greta - m$log_r_stan) / sqrt(m$se_greta^2 + m$se_stan^2)
  cbind(fit = f, m)
}))
write.csv(steps, file.path(GF, "outputs", "ml_steps.csv"), row.names = FALSE)
total <- do.call(rbind, lapply(fits, function(f) {
  x <- steps[steps$fit == f, ]
  data.frame(fit = f, steps = nrow(x),
             greta = sum(x$log_r_greta), greta_se = sqrt(sum(x$se_greta^2)),
             stan = sum(x$log_r_stan), stan_se = sqrt(sum(x$se_stan^2)),
             greta_min_ess = min(x$ess_greta), greta_rejections = sum(x$rejections),
             stan_divergent = sum(x$divergent), steps_beyond_2 = sum(abs(x$z) > 2))
}))
total$diff <- total$greta - total$stan
total$z <- total$diff / sqrt(total$greta_se^2 + total$stan_se^2)
ref <- total$fit == "kf_spl_fin"
total$greta_minus_spline <- total$greta - total$greta[ref]
total$stan_minus_spline <- total$stan - total$stan[ref]
write.csv(total, file.path(GF, "outputs", "ml_comparison.csv"), row.names = FALSE)
options(width = 200)
print(total, digits = 6, row.names = FALSE)
cat("\nsteps with |z| > 2:\n")
print(steps[abs(steps$z) > 2, ], digits = 4, row.names = FALSE)
