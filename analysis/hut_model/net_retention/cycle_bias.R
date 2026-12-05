# Illustration (5 Dec 2026): how MITN-style attrition (all reported nets arrive, fast loss) distorts the crop and access
# profile over a campaign cycle, against an alternative that fits the same long-run crop: only a share p of reported nets
# is ever counted, and counted nets follow the PMI DM all-cause cohort curve. Steady repeated campaigns every `gap` years,
# 0.556 reported nets per person per campaign (one per 1.8 people), plus optional continuous routine inflow.
# Access from NPC: illustrative saturating map access = 1 - exp(-1.8 NPC) (slope 1.8 at 0, as Tan et al. 2026 report).
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
S_c <- function(t, h, k) { l <- h / sqrt(log(2) / (k + log(2))); u <- pmin(t / l, 1); ifelse(u >= 1, 0, exp(k - k / (1 - u^2))) }
f_mitn <- function(t) S_c(t, 1.78, 18.6)                    # Tan 2026 Africa-wide LLIN curve
f_dm   <- function(t) S_c(t, 2.50, 20)                      # PMI DM all-cause pooled
mean_ret <- function(f) integrate(f, 0, 30, subdivisions = 2000)$value
p <- mean_ret(f_mitn) / mean_ret(f_dm)                      # share of reported nets ever counted, matching long-run crop
acc <- function(npc) 1 - exp(-1.8 * npc)
crop <- function(t, f, scale, gap, camp = 0.556, routine = 0) {
  # crop at time t (years since the latest campaign) in steady state; routine = continuous nets per person per year
  k <- 0:20; sum(scale * camp * f(t + k * gap)) + scale * routine * integrate(f, 0, 30)$value
}
run <- function(gap, routine, label) {
  tg <- seq(0, gap - 1e-6, length.out = 400)
  cm <- sapply(tg, crop, f = f_mitn, scale = 1, gap = gap, routine = routine)
  cd <- sapply(tg, crop, f = f_dm, scale = p, gap = gap, routine = routine)
  at <- c(0.01, 1, 2, gap - 0.01)
  data.frame(scenario = label, t_years = round(at, 2),
             npc_mitn = round(sapply(at, crop, f = f_mitn, scale = 1, gap = gap, routine = routine), 3),
             npc_alt = round(sapply(at, crop, f = f_dm, scale = p, gap = gap, routine = routine), 3),
             access_mitn = round(acc(sapply(at, crop, f = f_mitn, scale = 1, gap = gap, routine = routine)), 3),
             access_alt = round(acc(sapply(at, crop, f = f_dm, scale = p, gap = gap, routine = routine)), 3),
             cycle_mean_npc_mitn = round(mean(cm), 3), cycle_mean_npc_alt = round(mean(cd), 3),
             cycle_mean_access_mitn = round(mean(acc(cm)), 3), cycle_mean_access_alt = round(mean(acc(cd)), 3))
}
cat("p (share of reported nets counted) =", round(p, 3), "\n")
out <- rbind(run(3, 0, "3-y campaigns only"), run(3, 0.05, "3-y campaigns + routine 0.05/person/y"),
             run(4, 0, "4-y gap (delayed campaign)"))
print(out, row.names = FALSE)
write.csv(out, file.path(HUT_OUT, "net_retention/cycle_bias.csv"), row.names = FALSE)
