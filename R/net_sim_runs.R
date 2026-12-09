# The malariasimulation runs behind Fig. 5 (#75), with the settings and
# malsim_parameters() of R/net_sim_functions.R, from the repository root:
#   Rscript R/net_sim_runs.R burn_in <burn_in>   one burn-in of the design
#                                                (R/net_sim_setup.R design) and
#                                                its branches; run on RunPod
#                                                pods (docker/README.md)
#   Rscript R/net_sim_runs.R no_nets             the runs without nets, in
#                                                parallel on this machine
source("R/net_sim_functions.R")
args <- commandArgs(trailingOnly = TRUE)
stage <- args[1]
stopifnot(stage %in% c("burn_in", "no_nets"))

# ---- a burn-in and its branches ----------------------------------------------
# One burn-in of the design and its branches, resumable: the rows of
# temporary/hut_model/sim/design.csv with this burn_in (branch 0 has no campaign
# at the switch; dn0 NA). Writes to temporary/hut_model/sim/:
#   runs/<run>.rds           one row per branch: the design row, cases, net use,
#                            timing
#   burn_ins/<burn_in>.rds   the burn-in's prevalence, net use and timing
#   state/<burn_in>.rds      the burn-in's saved state, deleted once every
#                            branch is done (SIM_STATE_DIR if set, e.g. a pod's
#                            local disk)
# Finished branches are skipped, and the burn-in is not rerun while its state
# file exists, so a killed job resumes where it stopped.
if (stage == "burn_in") {
  burn_in <- args[2]
  design <- read.csv(file.path(sim_dir, "design.csv"))
  group <- design[design$burn_in == burn_in, ]
  stopifnot(nrow(group) > 0, length(unique(group$log_eir)) == 1)

  state_dir <- Sys.getenv("SIM_STATE_DIR", file.path(sim_dir, "state"))
  for (d in c(file.path(sim_dir, c("runs", "burn_ins")), state_dir)) {
    dir.create(d, recursive = TRUE, showWarnings = FALSE)
  }
  run_file <- function(run) file.path(sim_dir, "runs", paste0(run, ".rds"))
  state_file <- file.path(state_dir, paste0(burn_in, ".rds"))
  burn_file <- file.path(sim_dir, "burn_ins", paste0(burn_in, ".rds"))
  todo <- group[!file.exists(run_file(group$run)), ]
  stamp <- function(...) cat(format(Sys.time(), "%H:%M:%S"), burn_in, ..., "\n")
  if (nrow(todo) == 0) {
    stamp("all branches done")
    quit(save = "no")
  }

  stratum <- group$stratum[1]
  log_eir <- group$log_eir[1]
  history <- list(
    dn0 = group$hist_dn0[1],
    rn0 = group$hist_rn0[1],
    gamman = group$hist_gamman[1],
    rnm = group$hist_rnm[1]
  )
  no_switch <- malsim_parameters(stratum, log_eir, history)

  # the burn-in, or its saved state
  if (file.exists(state_file) && file.exists(burn_file)) {
    state <- readRDS(state_file)
    stamp("burn-in state read")
  } else {
    set.seed(group$seed[1])
    t0 <- Sys.time()
    burn <- malariasimulation::run_resumable_simulation(t_dist - 1, no_switch)
    seconds <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
    state <- burn$state
    saveRDS(state, state_file, compress = FALSE)
    saveRDS(
      cbind(
        group[1, c("stratum", "burn_in", "log_eir", "k", "seed")],
        malsim_prevalence(burn$data),
        malsim_use_history(burn$data),
        burn_seconds = seconds
      ),
      burn_file
    )
    stamp("burn-in done in", round(seconds), "s")
    rm(burn)
  }

  # the branches
  for (i in seq_len(nrow(todo))) {
    d <- todo[i, ]
    params <- if (d$branch == 0) {
      no_switch
    } else {
      malsim_parameters(
        stratum,
        log_eir,
        history,
        switch = list(
          dn0 = d$dn0,
          rn0 = d$rn0,
          gamman = d$gamman_days,
          rnm = d$rnm
        )
      )
    }
    set.seed(d$seed + d$branch)
    t0 <- Sys.time()
    sim <- malariasimulation::run_resumable_simulation(
      t_end,
      params,
      initial_state = state,
      restore_random_state = TRUE
    )
    seconds <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
    saveRDS(
      cbind(
        d,
        malsim_cases(sim$data),
        malsim_use_branch(sim$data),
        branch_seconds = seconds
      ),
      run_file(d$run)
    )
    stamp("branch", d$branch, "done in", round(seconds), "s")
    rm(sim)
    invisible(gc())
  }
  if (all(file.exists(run_file(group$run)))) {
    unlink(state_file)
  }
}

# ---- runs without nets -------------------------------------------------------
# Simulations without nets, for the relation between the no-intervention EIR
# (malariasimulation's init_EIR, which fixes the mosquito population) and
# prevalence at the no-intervention equilibrium, which takes a map cell's
# PfPR2-10 in 2000 to the log EIR of the simulations (R/net_sim_emulator.R).
# Each run is R/net_sim_functions.R's setting (species, treatment, seasonality,
# 100,000 people) without any nets, from equilibrium at its EIR, for
# no_net_years years; its prevalence is the annual mean PfPR2-10 (microscopy) in
# the last year, and its drift that minus the year before. Runs are per stratum:
# biting on people changes prevalence without nets at the same EIR (low against
# high biting on people and indoors, at the same EIRs and seeds: logit PfPR2-10
# 0.04-0.31 higher, more at low EIR), so one relation per seasonality is not
# enough. (Indoor biting alone changes nothing without nets: strata differing
# only in it give the same prevalence.) Each stratum has n_no_net log EIRs
# evenly spaced over no_net_eir_range, wider than the burn-ins' (prevalence
# without nets is higher than under the history at the same EIR), with the same
# seeds in the strata of a seasonality.
# Writes temporary/hut_model/sim/no_nets/<run>.rds (one row: stratum, log_eir,
# seasonality, seed, run, pfpr_2_10_last, pfpr_2_10_before, seconds). Finished
# runs are skipped. Runs in parallel on `cores` cores.
if (stage == "no_nets") {
  no_net_dir <- file.path(HUT_TMP, "sim", "no_nets")
  n_no_net <- 50
  no_net_eir_range <- c(0.02, 1000)
  no_net_years <- 6
  cores <- 4

  # malsim_parameters() with its nets switched off: malariasimulation then
  # distributes no nets, and its equilibrium does not depend on nets. The
  # history net passed is a placeholder that set_bednets() accepts; it is never
  # used
  no_net_parameters <- function(stratum, log_eir) {
    p <- malsim_parameters(
      stratum,
      log_eir,
      history = list(dn0 = 0.3, rn0 = 0.5, gamman = 1000, rnm = 0.4)
    )
    p$bednets <- FALSE
    p
  }

  log_eirs <- seq(
    log(no_net_eir_range[1]),
    log(no_net_eir_range[2]),
    length.out = n_no_net
  )
  design <- expand.grid(i = seq_len(n_no_net), stratum = strata$stratum)
  design$log_eir <- log_eirs[design$i]
  design$seasonality <- strata$seasonality[design$stratum]
  design$seed <- ifelse(design$seasonality == "seasonal", 900000, 950000) +
    design$i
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
    sim <- malariasimulation::run_simulation(
      no_net_years * year,
      no_net_parameters(d$stratum, d$log_eir)
    )
    saveRDS(
      cbind(
        d[setdiff(names(d), "i")],
        pfpr_2_10_last = annual_pfpr(sim, no_net_years - 1),
        pfpr_2_10_before = annual_pfpr(sim, no_net_years - 2),
        seconds = as.numeric(difftime(Sys.time(), t0, units = "secs"))
      ),
      run_file(d$run)
    )
    cat(format(Sys.time(), "%H:%M:%S"), d$run, "done\n")
  }
  todo <- which(!file.exists(run_file(design$run)))
  invisible(parallel::mclapply(
    todo,
    run_one,
    mc.cores = cores,
    mc.preschedule = FALSE
  ))

  runs <- do.call(rbind, lapply(run_file(design$run), readRDS))
  cat(
    nrow(runs),
    "runs; seconds per run: median",
    round(median(runs$seconds)),
    ", max",
    round(max(runs$seconds)),
    "\n"
  )
  drift <- qlogis(runs$pfpr_2_10_last) - qlogis(runs$pfpr_2_10_before)
  cat(
    "Drift in logit PfPR2-10, last year minus the year before: mean",
    signif(mean(drift), 3),
    ", SD",
    signif(sd(drift), 3),
    ", largest absolute",
    signif(max(abs(drift)), 3),
    "\n"
  )
  cat("Range of PfPR2-10 by stratum:\n")
  print(aggregate(pfpr_2_10_last ~ stratum, runs, range))
}
