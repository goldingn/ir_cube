# The fifth simulation design (malariasimulation, 5 Dec 2026): nets described directly by the probabilities that a new
# net kills (dn0) or repels (rn0) a mosquito attempting to feed, from the hut model of killing, feeding and entry
# (doc/supp_hut_trial_model.md, "Probabilities that a net kills, repels or allows feeding"; East African huts, feeding
# success without a net 0.699), instead of hut mortality through Churcher et al.'s relationships. The minimum repelling of
# an old net, rnm, is that model's untreated net, 0.619 (posterior median; feedpw3), for every net (column rnm,
# run_malsim_group.R). Retention as the third design (logistic, half-life 2.5 y, k 20).
# The first design's 320 burn-ins (40 log EIRs per stratum, same seeds), each branching into no nets (branch 0) and
# n_nets_v5 nets placed by a scrambled 3-D Sobol sequence over
#   s   probability of successful feeding under a new net, s_n0, uniform on [0, s_max]
#   q   share of the blocked attempts that are killed, dn0 / (dn0 + rn0), uniform on [0, q_max]
#   H   half-life of the insecticidal decay, log-uniform on half_life_range (years), gamman_days = 365 H / log 2
# so dn0 = q (1 - s), rn0 = (1 - q)(1 - s). The ranges cover the hut model's draws for every net type and bioassay
# mortality (s_n0 at most 0.41, q at most about 0.7). The Sobol points are the first n_nets_v5 of n_sobol, so the
# design can be extended with points n_nets_v5 + 1, ... of the same sequences.
# Writes results/design_v5.csv; runs go to results/malariasimulation_v5/.
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
source(file.path(HUT, "mint_sim/common.R"))
n_nets_v5 <- 24
n_sobol <- 64
s_max <- 0.5
q_max <- 0.8
rnm_v5 <- 0.619
burn_ins <- read.csv(file.path(mint_sim_dir, "results", "design.csv"))
burn_ins <- burn_ins[burn_ins$branch == 0, c("stratum", "burn_in_index", "burn_in", "log_eir", "seed")]
stopifnot(nrow(burn_ins) == nrow(strata) * n_burn_ins)
log_h <- log(half_life_range)
design <- do.call(rbind, lapply(seq_len(nrow(burn_ins)), function(i) {
  b <- burn_ins[i, ]
  u <- sobol_3d_owen(n_sobol, seed = 5000 + 100 * b$stratum + b$burn_in_index)[seq_len(n_nets_v5), ]
  s <- c(NA, s_max * u[, 1]); q <- c(NA, q_max * u[, 2])
  half_life <- c(NA, exp(log_h[1] + u[, 3] * diff(log_h)))
  data.frame(b[rep(1, n_nets_v5 + 1), ], branch = 0:n_nets_v5,
             s_n0 = s, q_kill = q, dn0 = q * (1 - s), rn0 = (1 - q) * (1 - s),
             half_life_years = half_life, gamman_days = year * half_life / log(2),
             retention = "logistic", retention_half_life_days = 2.5 * year, retention_k = 20, rnm = rnm_v5,
             row.names = NULL)
}))
design$run <- sprintf("%s_n%d", design$burn_in, design$branch)
stopifnot(!anyDuplicated(design$run), all(design$dn0 + design$rn0 <= 1, na.rm = TRUE))
write.csv(design, file.path(mint_sim_dir, "results", "design_v5.csv"), row.names = FALSE)
cat("design v5:", nrow(design), "runs,", length(unique(design$burn_in)), "burn-ins\n")
