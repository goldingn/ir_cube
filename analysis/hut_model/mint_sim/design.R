# The simulation design, shared by both simulators: per stratum, n_burn_ins
# burn-ins at log EIRs from a scrambled 1-D Sobol sequence, each branching
# into no nets (branch 0) and n_nets nets of hut mortality m stratified over
# [0, m_max] (branches 1-8). Writes results/design.csv.
#
# log EIR ranges: from a malariasimple scan without nets
# (results/eir_range_scan_malariasimple.csv; prevalence depends on EIR and
# seasonality, not on the biting settings, before any nets), so that the
# annual mean PfPR2-10 before distribution spans about 3-70%:
#   seasonal   EIR 0.4-250 infectious bites per person per year (2.8-72%)
#   perennial  EIR 0.3-130 (2.9-73%)
# malariasimulation gives a little more prevalence at the same EIR (0.31 vs
# 0.30 PfPR0-5 at EIR 20.8 in the scoping benchmark), well inside the margin.
# Burn-ins are ordered by their Sobol index (burn_in_index): the first n of
# each stratum are a space-filling design on their own, so a partly finished
# run is still usable.
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
source(file.path(HUT, "mint_sim/common.R"))

log_eir_ranges <- list(seasonal = log(c(0.4, 250)),
                       perennial = log(c(0.3, 130)))

design <- do.call(rbind, lapply(strata$stratum, function(s) {
  range <- log_eir_ranges[[strata$seasonality[s]]]
  u_eir <- sobol_1d_owen(n_burn_ins, seed = 1000 + s)
  set.seed(2000 + s)
  u_m <- runif(n_burn_ins)
  do.call(rbind, lapply(seq_len(n_burn_ins), function(i) {
    data.frame(
      stratum = s,
      burn_in_index = i,
      burn_in = sprintf("s%d_b%02d", s, i),
      log_eir = range[1] + u_eir[i] * diff(range),
      branch = 0:n_nets,
      m = c(NA, m_max * ((seq_len(n_nets) - 1) + u_m[i]) / n_nets),
      seed = 100000 * s + 100 * i
    )
  }))
}))
design$run <- sprintf("%s_n%d", design$burn_in, design$branch)
stopifnot(!anyDuplicated(design$run))
write.csv(design, file.path(mint_sim_dir, "results", "design.csv"),
          row.names = FALSE)
cat("design:", nrow(design), "runs,", length(unique(design$burn_in)),
    "burn-ins\n")
