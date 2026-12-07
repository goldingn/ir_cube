# The simulation design (settings.R): per stratum, n_burn_ins burn-ins at log EIRs from a scrambled 1-D Sobol sequence,
# ordered by their Sobol index (burn_in_index), so that the first n of each stratum are a space-filling design on
# their own; each branching into no nets (branch 0) and n_nets nets placed by a scrambled 4-D Sobol sequence over
# s_n0, q_kill, the half-life and rnm. Each burn-in has its own seed; its branches add their branch number to it.
# Writes <HUT_OUT>/sim/design.csv.
#   Rscript analysis/hut_model/simulation/design.R
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "simulation/settings.R"))

burn_ins <- do.call(rbind, lapply(strata$stratum, function(s) {
  range <- log_eir_ranges[[strata$seasonality[s]]]
  u_eir <- sobol_4d_owen(n_burn_ins, seed = 1000 + s)[, 1]
  data.frame(stratum = s,
             burn_in_index = seq_len(n_burn_ins),
             burn_in = sprintf("s%d_b%02d", s, seq_len(n_burn_ins)),
             log_eir = range[1] + u_eir * diff(range),
             seed = 100000 * s + 100 * seq_len(n_burn_ins))
}))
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
stopifnot(!anyDuplicated(design$run), all(design$dn0 + design$rn0 <= 1, na.rm = TRUE))
write.csv(design, file.path(sim_dir, "design.csv"), row.names = FALSE)
cat("design:", nrow(design), "runs,", length(unique(design$burn_in)), "burn-ins\n")
