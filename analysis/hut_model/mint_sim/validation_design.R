# Validation design: runs at MINT's own net parameters, to compare with MINT's
# tables at matching settings. Per stratum, 3 burn-ins at the log EIR giving
# PfPR0-5 of 10, 30 and 50% (annual mean in the year before distribution:
# MINT's nominal prevalence is close to that, dual_ai/mint_rerun/
# mint_calibration_timing.csv), from the malariasimple no-net scan
# (results/eir_range_scan_malariasimple.csv, interpolated on logit PfPR).
# Each branches into no nets (branch 0), pyrethroid-only nets at bioassay
# mortality k = 1, 0.8, ..., 0 (branches 1-6) and pyrethroid-pyrrole nets at
# the same k (7-12): the medians dn0_med, rn0_med, gamman_med of
# Mosq-Net-Efficacy parameters/pyrethroid_only_nets.csv and
# pyrethroid_pyrrole_nets.csv (May 2022, the MINT v2 era). gamman_med is a
# half-life in years; passed as 365 gamman_med days, as MINT v2 probably did
# (unlike the main design, which converts the half-life to a mean lifetime),
# to reproduce MINT. Writes results/validation_design.csv.
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
source(file.path(HUT, "mint_sim/common.R"))

scan <- read.csv(file.path(mint_sim_dir, "results",
                           "eir_range_scan_malariasimple.csv"))
scan$seasonality <- strata$seasonality[match(scan$stratum, strata$stratum)]
targets <- c(0.1, 0.3, 0.5)
eir_for <- function(seasonality, p) {
  d <- scan[scan$seasonality == seasonality, ]
  approx(qlogis(d$pfpr_0_5_mean365), d$log_eir, qlogis(p))$y
}

tables <- list(
  pyr = read.csv(file.path(mne_dir, "parameters/pyrethroid_only_nets.csv")),
  dual = read.csv(file.path(mne_dir, "parameters/pyrethroid_pyrrole_nets.csv"))
)
k_levels <- c(1, 0.8, 0.6, 0.4, 0.2, 0)
nets <- do.call(rbind, lapply(names(tables), function(type) {
  t <- tables[[type]]
  rows <- match(k_levels, round(t$bioassay_mortality, 2))
  data.frame(net = type, k = k_levels, dn0 = t$dn0_med[rows],
             rn0 = t$rn0_med[rows], gamman_days = 365 * t$gamman_med[rows])
}))

design <- do.call(rbind, lapply(strata$stratum, function(s) {
  do.call(rbind, lapply(seq_along(targets), function(i) {
    burn_in <- sprintf("v%d_p%02d", s, round(100 * targets[i]))
    rbind(
      data.frame(stratum = s, burn_in = burn_in, target_pfpr_0_5 = targets[i],
                 log_eir = eir_for(strata$seasonality[s], targets[i]),
                 branch = 0, net = "none", k = NA, dn0 = NA, rn0 = NA,
                 gamman_days = NA),
      data.frame(stratum = s, burn_in = burn_in, target_pfpr_0_5 = targets[i],
                 log_eir = eir_for(strata$seasonality[s], targets[i]),
                 branch = seq_len(nrow(nets)), nets)
    )
  }))
}))
design$burn_in_index <- match(design$target_pfpr_0_5, targets)
design$seed <- 900000 + 1000 * design$stratum + 10 * design$burn_in_index
design$m <- NA
design$run <- sprintf("%s_n%02d", design$burn_in, design$branch)
write.csv(design, file.path(mint_sim_dir, "results", "validation_design.csv"),
          row.names = FALSE)
cat("validation design:", nrow(design), "runs,",
    length(unique(design$burn_in)), "burn-ins\n")
print(unique(design[, c("stratum", "burn_in", "log_eir")]))
