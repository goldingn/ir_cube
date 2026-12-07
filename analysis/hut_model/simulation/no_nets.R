# Simulations without nets, for the relation between the no-intervention EIR (malariasimulation's init_EIR, which
# fixes the mosquito population) and prevalence at the no-intervention equilibrium, which takes a map cell's PfPR2-10
# in 2000 to the log EIR of the simulations (emulator.R). Each run is malariasimulation.R's setting (species,
# treatment, seasonality, 100,000 people) without any nets, from equilibrium at its EIR, for no_net_years years; its
# prevalence is the annual mean PfPR2-10 (microscopy) in the last year, and its drift that minus the year before.
# Runs are per stratum: biting on people changes prevalence without nets at the same EIR (low against high biting on
# people and indoors, at the same EIRs and seeds: logit PfPR2-10 0.04-0.31 higher, more at low EIR), so one relation
# per seasonality is not enough. (Indoor biting alone changes nothing without nets: strata differing only in it give
# the same prevalence.) Each stratum has n_no_net log EIRs evenly spaced over no_net_eir_range,
# wider than the burn-ins' (prevalence without nets is higher than under the history at the same EIR), with the same
# seeds in the strata of a seasonality.
# Writes <HUT_OUT>/sim/no_nets/<run>.rds (one row: stratum, log_eir, seasonality, seed, run, pfpr_2_10_last,
# pfpr_2_10_before, seconds). Finished runs are skipped. Runs in parallel on `cores` cores.
#   Rscript analysis/hut_model/simulation/no_nets.R
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "simulation/settings.R"))
source(file.path(HUT, "simulation/malariasimulation.R"))
no_net_dir <- out_dir("sim", "no_nets")
n_no_net <- 50
no_net_eir_range <- c(0.02, 1000)
no_net_years <- 6
cores <- 4

# malsim_parameters() with its nets switched off: malariasimulation then distributes no nets, and its equilibrium does
# not depend on nets. The history net passed is a placeholder that set_bednets() accepts; it is never used
no_net_parameters <- function(stratum, log_eir) {
  p <- malsim_parameters(stratum, log_eir, history = list(dn0 = 0.3, rn0 = 0.5, gamman = 1000, rnm = 0.4))
  p$bednets <- FALSE
  p
}

log_eirs <- seq(log(no_net_eir_range[1]), log(no_net_eir_range[2]), length.out = n_no_net)
design <- expand.grid(i = seq_len(n_no_net), stratum = strata$stratum)
design$log_eir <- log_eirs[design$i]
design$seasonality <- strata$seasonality[design$stratum]
design$seed <- ifelse(design$seasonality == "seasonal", 900000, 950000) + design$i
design$run <- sprintf("s%d_e%02d", design$stratum, design$i)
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
  saveRDS(cbind(d[setdiff(names(d), "i")], pfpr_2_10_last = annual_pfpr(sim, no_net_years - 1),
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
cat("Range of PfPR2-10 by stratum:\n")
print(aggregate(pfpr_2_10_last ~ stratum, runs, range))
