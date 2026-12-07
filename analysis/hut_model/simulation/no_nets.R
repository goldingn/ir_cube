# Simulations without nets, for the relation between EIR and prevalence without vector control that takes a map
# cell's PfPR2-10 in 2000 to the log EIR of the simulations (emulator.R). Each run is malariasimulation.R's setting
# (species, treatment, seasonality, 100,000 people) without any nets, from equilibrium at its EIR, for no_net_years
# years; its prevalence is the annual mean PfPR2-10 (microscopy) in the last year, and its drift that minus the year
# before. Without nets, a stratum's biting on people and indoors matters only through its EIR, so the runs are per
# seasonality (strata 1 and 5, high biting on people and indoors), at n_no_net log EIRs from a scrambled 1-D Sobol
# sequence over the seasonality's log_eir_range (settings.R). A check: stratum 4 (seasonal, low biting on people and
# indoors) at the first n_check of stratum 1's log EIRs, with the same seeds, printed against stratum 1.
# Writes <HUT_OUT>/sim/no_nets/<run>.rds (one row: stratum, seasonality, run, log_eir, seed, pfpr_2_10_last,
# pfpr_2_10_before, seconds). Finished runs are skipped. Runs in parallel on `cores` cores.
#   Rscript analysis/hut_model/simulation/no_nets.R
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "simulation/settings.R"))
source(file.path(HUT, "simulation/malariasimulation.R"))
no_net_dir <- out_dir("sim", "no_nets")
n_no_net <- 40
n_check <- 8
no_net_years <- 6
cores <- 4

# malsim_parameters() with its nets switched off: malariasimulation then distributes no nets, and its equilibrium does
# not depend on nets. The history net passed is a placeholder that set_bednets() accepts; it is never used
no_net_parameters <- function(stratum, log_eir) {
  p <- malsim_parameters(stratum, log_eir, history = list(dn0 = 0.3, rn0 = 0.5, gamman = 1000, rnm = 0.4))
  p$bednets <- FALSE
  p
}

seasonal_points <- function(stratum, seed) {
  range <- log_eir_ranges[[strata$seasonality[stratum]]]
  range[1] + sobol_4d_owen(n_no_net, seed = seed)[, 1] * diff(range)
}
design <- rbind(
  data.frame(stratum = 1, log_eir = seasonal_points(1, 9001), seed = 900000 + seq_len(n_no_net)),
  data.frame(stratum = 5, log_eir = seasonal_points(5, 9005), seed = 950000 + seq_len(n_no_net)),
  data.frame(stratum = 4, log_eir = seasonal_points(1, 9001)[seq_len(n_check)], seed = 900000 + seq_len(n_check))
)
design$seasonality <- strata$seasonality[design$stratum]
design$run <- sprintf("s%d_e%02d", design$stratum, ave(design$stratum, design$stratum, FUN = seq_along))
run_file <- function(run) file.path(no_net_dir, paste0(run, ".rds"))

# the annual mean PfPR2-10 in a year (0 = the first) of a run's output
annual_pfpr <- function(data, y) {
  rows <- data$timestep > y * year & data$timestep <= (y + 1) * year
  mean(data$n_detect_lm_730_3650[rows] / data$n_age_730_3650[rows])
}
run_one <- function(i) {
  d <- design[i, ]
  set.seed(d$seed)
  t0 <- Sys.time()
  sim <- malariasimulation::run_simulation(no_net_years * year, no_net_parameters(d$stratum, d$log_eir))
  saveRDS(cbind(d, pfpr_2_10_last = annual_pfpr(sim, no_net_years - 1),
                pfpr_2_10_before = annual_pfpr(sim, no_net_years - 2),
                seconds = as.numeric(difftime(Sys.time(), t0, units = "secs"))),
          run_file(d$run))
  cat(format(Sys.time(), "%H:%M:%S"), d$run, "done\n")
}
todo <- which(!file.exists(run_file(design$run)))
invisible(parallel::mclapply(todo, run_one, mc.cores = cores, mc.preschedule = FALSE))

runs <- do.call(rbind, lapply(run_file(design$run), readRDS))
cat(nrow(runs), "runs; seconds per run: median", round(median(runs$seconds)), ", max", round(max(runs$seconds)), "\n")
drift <- qlogis(runs$pfpr_2_10_last) - qlogis(runs$pfpr_2_10_before)
cat("Drift in logit PfPR2-10, last year minus the year before: mean", signif(mean(drift), 3), ", SD",
    signif(sd(drift), 3), ", largest absolute", signif(max(abs(drift)), 3), "\n")
check <- merge(runs[runs$stratum == 1, ], runs[runs$stratum == 4, ], by = c("log_eir", "seed"),
               suffixes = c("_1", "_4"))
cat("Check, stratum 4 against stratum 1 at the same log EIRs and seeds (PfPR2-10, last year):\n")
print(data.frame(eir = signif(exp(check$log_eir), 3), pfpr_1 = round(check$pfpr_2_10_last_1, 4),
                 pfpr_4 = round(check$pfpr_2_10_last_4, 4),
                 logit_difference = round(qlogis(check$pfpr_2_10_last_4) - qlogis(check$pfpr_2_10_last_1), 3)),
      row.names = FALSE)
cat("Range of PfPR2-10 by seasonality:\n")
print(aggregate(pfpr_2_10_last ~ seasonality, runs, range))
