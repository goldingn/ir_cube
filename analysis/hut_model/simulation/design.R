# The simulation design (settings.R): per stratum, n_burn_ins burn-ins at log EIRs and bioassay mortalities k from a
# scrambled 2-D Sobol sequence, ordered by their Sobol index (burn_in_index), so that the first n of each stratum are a
# space-filling design on their own; each branching into no campaign at the switch (branch 0) and n_nets nets placed by
# a scrambled 4-D Sobol sequence over s_n0, q_kill, the half-life and rnm. Each burn-in has its own seed; its branches
# add their branch number to it.
#
# The history's net at each burn-in's k is the hut model's posterior-mean pyrethroid-only net: the means over
# net_draws.R's draws of dn0, rn0, the decay rate 1 / gamman (gamman is its inverse; the mean of gamman itself is
# dominated by the few draws whose killing barely decays) and rnm, in each region (net_draws_<region>.csv), then the
# mean of the two regions, which differ by less than region_tolerance in dn0 and s_n0 at every k (checked here), linearly interpolated
# between the draws' k. So net_draws.R runs first.
# Writes <HUT_OUT>/sim/design.csv (the burn-in's history net in hist_dn0, hist_rn0, hist_gamman, hist_rnm) and
# <HUT_OUT>/sim/history_nets.csv (the posterior-mean pyrethroid-only net by region and k; rate = 1 / gamman, per day).
#   Rscript analysis/hut_model/simulation/design.R
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "simulation/settings.R"))
region_tolerance <- 0.02

# the posterior-mean pyrethroid-only net by region and k
history_nets <- do.call(rbind, lapply(c("east", "west"), function(r) {
  d <- read.csv(file.path(fig5_dir, paste0("net_draws_", r, ".csv")))
  m <- aggregate(cbind(dn0 = dn0_pyr, rn0 = rn0_pyr, s_n0 = s_pyr, rate = 1 / gamman_pyr, rnm = rnm_pyr) ~ k, d, mean)
  cbind(region = r, m)
}))
write.csv(history_nets, file.path(sim_dir, "history_nets.csv"), row.names = FALSE)
east <- history_nets[history_nets$region == "east", ]
west <- history_nets[history_nets$region == "west", ]
stopifnot(identical(east$k, west$k))
diff_dn0 <- max(abs(east$dn0 - west$dn0)); diff_s <- max(abs(east$s_n0 - west$s_n0))
cat("posterior-mean pyrethroid-only net, largest East - West difference over k: dn0", signif(diff_dn0, 3), "; s_n0",
    signif(diff_s, 3), "\n")
stopifnot(diff_dn0 < region_tolerance, diff_s < region_tolerance)
history_net <- function(k, name) approx(east$k, (east[[name]] + west[[name]]) / 2, xout = k)$y

burn_ins <- do.call(rbind, lapply(strata$stratum, function(s) {
  range <- log_eir_ranges[[strata$seasonality[s]]]
  u <- sobol_4d_owen(n_burn_ins, seed = 1000 + s)[, 1:2, drop = FALSE]
  data.frame(stratum = s,
             burn_in_index = seq_len(n_burn_ins),
             burn_in = sprintf("s%d_b%02d", s, seq_len(n_burn_ins)),
             log_eir = range[1] + u[, 1] * diff(range),
             k = u[, 2],
             seed = 100000 * s + 100 * seq_len(n_burn_ins))
}))
for (name in c("dn0", "rn0", "rnm")) {
  burn_ins[[paste0("hist_", name)]] <- history_net(burn_ins$k, name)
}
burn_ins$hist_gamman <- 1 / history_net(burn_ins$k, "rate")
log_h <- log(half_life_range)
design <- do.call(rbind, lapply(seq_len(nrow(burn_ins)), function(i) {
  b <- burn_ins[i, ]
  u <- sobol_4d_owen(n_sobol, seed = 5000 + 100 * b$stratum + b$burn_in_index)[seq_len(n_nets), ]
  s <- c(NA, s_max * u[, 1])
  q <- c(NA, q_max * u[, 2])
  half_life <- c(NA, exp(log_h[1] + u[, 3] * diff(log_h)))
  rnm <- c(NA, rnm_range[1] + u[, 4] * diff(rnm_range))
  data.frame(b[rep(1, n_nets + 1), ], branch = 0:n_nets,
             s_n0 = s, q_kill = q, dn0 = q * (1 - s), rn0 = (1 - q) * (1 - s),
             half_life_years = half_life, gamman_days = year * half_life / log(2), rnm = rnm,
             row.names = NULL)
}))
design$run <- sprintf("%s_n%d", design$burn_in, design$branch)
stopifnot(!anyDuplicated(design$run), all(design$dn0 + design$rn0 <= 1, na.rm = TRUE),
          all(design$hist_dn0 + design$hist_rn0 <= 1))
write.csv(design, file.path(sim_dir, "design.csv"), row.names = FALSE)
cat("design:", nrow(design), "runs,", length(unique(design$burn_in)), "burn-ins\n")
