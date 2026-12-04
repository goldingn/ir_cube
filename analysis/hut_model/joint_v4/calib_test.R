# Calibration test of the out-of-sample predictions of the hut arms (1 Dec 2026), allowing for the correlation of
# arms within a trial and for testing five panels (untreated, pyrethroid-only, PBO, dual-AI, field-aged).
# Predictions from predict.R (each population a new population at a new site, given its bioassays); x_rep[s, ] is
# one joint draw of every arm's counts.
# Statistic: per panel, the Kolmogorov-Smirnov distance of the arms' randomised PITs from uniform.
# Null distribution: B replicate datasets, each one posterior-predictive draw x_rep[s, ] (same s for every trial)
# scored exactly as the data (PIT of each arm against its other predictive draws), so replicates carry the within-
# trial correlation the model implies. Per panel p = share of replicates with a KS distance at least the data's.
# Familywise (Westfall-Young single-step min-p): adjusted p of a panel = share of replicates whose smallest panel p
# is at most that panel's p. Arguments: fits, each a name in fits/ or label=path.
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
source(file.path(HUT, "joint_v4/predict.R"))
fits <- commandArgs(TRUE)
set.seed(2026)
B <- 2000
ks_by_panel <- function(pit) vapply(panels, function(k) suppressWarnings(ks.test(pit[panel == k], "punif")$statistic), 0)
res <- map_dfr(fits, function(arg) {
  name <- fit_label(arg)
  X <- predict_arms(read_fit(arg))
  ks_obs <- ks_by_panel(pits(X, x_obs))
  ks_rep <- t(vapply(sample(n_draws, B, replace = TRUE), function(s) ks_by_panel(pits(X, X[s, ], skip = s)), ks_obs))
  p_obs <- colMeans(sweep(ks_rep, 2, ks_obs, ">="))
  p_rep <- apply(ks_rep, 2, function(v) vapply(v, function(x) mean(v >= x), 0))
  min_p <- apply(p_rep, 1, min)
  naive <- vapply(panels, function(k) suppressWarnings(ks.test(pits(X, x_obs)[panel == k], "punif")$p.value), 0)
  n_arms <- as.vector(table(panel))
  tibble(fit = name, panel = factor(panels, levels = panels), arms = n_arms, ks = round(ks_obs, 3),
         p_naive = signif(naive, 2), p_dependence = round(p_obs, 3),
         p_familywise = round(vapply(p_obs, function(q) mean(min_p <= q), 0), 3))
})
print(res, n = 50)
write_csv(res, file.path(V4, "ppc", "calib_test.csv"))
