# share_v1: tests of new-trial PIT residuals, shared by the residual figures.
# Each test: Kolmogorov-Smirnov test of a group's PITs against uniform(0, 1) (randomised PITs, so continuous under the
# model). Familywise threshold (min-p, Westfall and Young): simulate every residual of the figure as an independent
# uniform, recompute all of the figure's tests on the same groups, and take the 5% quantile of the smallest p-value;
# a test fails at the adjusted level when its p-value is below that threshold (familywise error rate 0.05 over the
# figure's tests, allowing for groups that share residuals). Independence is the null used here; new-trial PITs of
# arms in the same trial are not independent under the model (shared trial effects).
ks_p <- function(u) suppressWarnings(ks.test(u, "punif")$p.value)

# groups: list of integer index vectors into the figure's residuals (length n_res); returns the adjusted threshold
minp_threshold <- function(groups, n_res, nsim = 2000, seed = 2026, alpha = 0.05) {
  set.seed(seed)
  minp <- replicate(nsim, { u <- runif(n_res); min(vapply(groups, \(g) ks_p(u[g]), numeric(1))) })
  unname(quantile(minp, alpha))
}

# test table: one row per group, with p, and fail flags at 0.05 and at the adjusted threshold
test_groups <- function(tab, pit) {
  # tab: tibble with a list column `idx` (indices into pit)
  tab$n <- lengths(tab$idx)
  tab$p <- vapply(tab$idx, \(g) ks_p(pit[g]), numeric(1))
  thr <- minp_threshold(tab$idx, length(pit))
  tab$fail <- factor(case_when(tab$p < thr ~ "Fails (adjusted)", tab$p < 0.05 ~ "Fails (0.05)", TRUE ~ "Passes"),
                     c("Passes", "Fails (0.05)", "Fails (adjusted)"))
  attr(tab, "threshold") <- thr
  tab
}
fail_fill <- c(Passes = NA, `Fails (0.05)` = "#FDD9A0", `Fails (adjusted)` = "#F4A6A6")
fmt_p <- function(p) if_else(p < 0.001, formatC(p, format = "e", digits = 0), formatC(p, format = "f", digits = 3))
