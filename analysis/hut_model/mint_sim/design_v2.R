# The second simulation design (malariasimulation, 4 Dec 2026): the first
# design's 320 burn-ins (results/design.csv: per stratum 40 log EIRs from a
# scrambled 1-D Sobol sequence, same seeds), each branching into no nets
# (branch 0) and n_nets_v2 nets (branches 1-12) placed by a scrambled 2-D
# Sobol sequence, one scramble per burn-in, over
#   m          hut mortality of a new net, uniform on [0, m_max]
#   half-life  of its insecticidal decay, log-uniform on half_life_range
#              (years), passed as gamman_days = 365 H / log 2
# All nets retained along the MITN loss curve (retention "logistic",
# common.R). Writes results/design_v2.csv; the runs go to
# results/malariasimulation_v2/ (run_malsim_group.R <design> <burn_in>
# malariasimulation_v2).
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
source(file.path(HUT, "mint_sim/common.R"))

burn_ins <- read.csv(file.path(mint_sim_dir, "results", "design.csv"))
burn_ins <- burn_ins[burn_ins$branch == 0,
                     c("stratum", "burn_in_index", "burn_in", "log_eir",
                       "seed")]
stopifnot(nrow(burn_ins) == nrow(strata) * n_burn_ins)

log_h <- log(half_life_range)
design <- do.call(rbind, lapply(seq_len(nrow(burn_ins)), function(i) {
  b <- burn_ins[i, ]
  u <- sobol_2d_owen(n_nets_v2, seed = 3000 + 100 * b$stratum +
                       b$burn_in_index)
  half_life <- c(NA, exp(log_h[1] + u[, 2] * diff(log_h)))
  data.frame(b[rep(1, n_nets_v2 + 1), ],
             branch = 0:n_nets_v2,
             m = c(NA, m_max * u[, 1]),
             half_life_years = half_life,
             gamman_days = year * half_life / log(2),
             retention = "logistic",
             row.names = NULL)
}))
design$run <- sprintf("%s_n%d", design$burn_in, design$branch)
stopifnot(!anyDuplicated(design$run))
write.csv(design, file.path(mint_sim_dir, "results", "design_v2.csv"),
          row.names = FALSE)
cat("design v2:", nrow(design), "runs,", length(unique(design$burn_in)),
    "burn-ins\n")
