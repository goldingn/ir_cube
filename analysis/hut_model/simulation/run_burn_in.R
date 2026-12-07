# One burn-in of the design and its branches, resumable: the rows of <HUT_OUT>/sim/design.csv with this burn_in (branch
# 0 has no campaign at the switch; dn0 NA). Writes to <HUT_OUT>/sim/:
#   runs/<run>.rds           one row per branch: the design row, cases, net use, timing
#   burn_ins/<burn_in>.rds   the burn-in's prevalence, net use and timing
#   state/<burn_in>.rds      the burn-in's saved state, deleted once every branch is done (SIM_STATE_DIR if set,
#                            e.g. a pod's local disk)
# Finished branches are skipped, and the burn-in is not rerun while its state file exists, so a killed job resumes
# where it stopped.
#   Rscript analysis/hut_model/simulation/run_burn_in.R <burn_in>
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "simulation/settings.R"))
source(file.path(HUT, "simulation/malariasimulation.R"))
burn_in <- commandArgs(trailingOnly = TRUE)[1]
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
history <- list(dn0 = group$hist_dn0[1], rn0 = group$hist_rn0[1], gamman = group$hist_gamman[1],
                rnm = group$hist_rnm[1])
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
  saveRDS(cbind(group[1, c("stratum", "burn_in", "log_eir", "k", "seed")], malsim_prevalence(burn$data),
                malsim_use_history(burn$data), burn_seconds = seconds),
          burn_file)
  stamp("burn-in done in", round(seconds), "s")
  rm(burn)
}

# the branches
for (i in seq_len(nrow(todo))) {
  d <- todo[i, ]
  params <- if (d$branch == 0) {
    no_switch
  } else {
    malsim_parameters(stratum, log_eir, history,
                      switch = list(dn0 = d$dn0, rn0 = d$rn0, gamman = d$gamman_days, rnm = d$rnm))
  }
  set.seed(d$seed + d$branch)
  t0 <- Sys.time()
  sim <- malariasimulation::run_resumable_simulation(t_end, params, initial_state = state,
                                                      restore_random_state = TRUE)
  seconds <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  saveRDS(cbind(d, malsim_cases(sim$data), malsim_use_branch(sim$data), branch_seconds = seconds), run_file(d$run))
  stamp("branch", d$branch, "done in", round(seconds), "s")
  rm(sim)
  invisible(gc())
}
if (all(file.exists(run_file(group$run)))) {
  unlink(state_file)
}
