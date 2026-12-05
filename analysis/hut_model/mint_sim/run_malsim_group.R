# One malariasimulation burn-in and its branches, resumable. Rows of the
# design file with this burn_in: columns stratum, log_eir, seed, branch, run,
# and either m (hut mortality; dn0 and rn0 from net_params(), gamman
# net_gamman_days, or the design's gamman_days if it has that column: the
# second design) or dn0, rn0 and gamman_days (validation runs at MINT's own
# net parameters); m and dn0 NA for the no-net branch. Net retention from the
# design's column retention if it has one ("exponential" or "logistic",
# sim_malariasimulation.R), else exponential. Writes to
# results/<results folder>/ (argument 3, default malariasimulation):
#   runs/<run>.rds           one row per branch (cases, timing)
#   burn_ins/<burn_in>.rds   the burn-in's prevalence and timing
#   state/<burn_in>.rds      the burn-in's saved state, deleted once every
#                            branch is done
# Finished branches are skipped, and the burn-in is not rerun while its state
# file exists, so a killed job resumes where it stopped.
# The state is written to MINT_STATE_DIR if set (a pod's local disk), else
# to state/ there.
# Usage: Rscript run_malsim_group.R <design.csv> <burn_in> [results folder]
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
source(file.path(HUT, "mint_sim/common.R"))
source(file.path(HUT, "mint_sim", "sim_malariasimulation.R"))
args <- commandArgs(trailingOnly = TRUE)
design <- read.csv(args[1])
group <- design[design$burn_in == args[2], ]
stopifnot(nrow(group) > 0, length(unique(group$log_eir)) == 1)
# the logistic retention's half-life (days) and k from the design, if given
# (design_v3.R), else common.R's (the MITN curve)
if ("retention_half_life_days" %in% names(group)) {
  net_logistic_half_life_days <- group$retention_half_life_days[1]
  net_logistic_k <- group$retention_k[1]
}
# the minimum repelling of an old net from the design, if given (design_v5.R), else common.R's 0.24
if ("rnm" %in% names(group)) net_rnm <- group$rnm[1]

out <- results_dir(if (length(args) > 2) args[3] else "malariasimulation")
state_dir <- Sys.getenv("MINT_STATE_DIR", file.path(out, "state"))
for (d in c(file.path(out, c("runs", "burn_ins")), state_dir)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}
run_file <- function(run) file.path(out, "runs", paste0(run, ".rds"))
state_file <- file.path(state_dir, paste0(args[2], ".rds"))
burn_file <- file.path(out, "burn_ins", paste0(args[2], ".rds"))
todo <- group[!file.exists(run_file(group$run)), ]
stamp <- function(...) cat(format(Sys.time(), "%H:%M:%S"), args[2], ..., "\n")
if (nrow(todo) == 0) {
  stamp("all branches done")
  quit(save = "no")
}

stratum <- group$stratum[1]
log_eir <- group$log_eir[1]
none <- malsim_parameters(stratum, log_eir)

# the burn-in, or its saved state
if (file.exists(state_file) && file.exists(burn_file)) {
  state <- readRDS(state_file)
  stamp("burn-in state read")
} else {
  set.seed(group$seed[1])
  t0 <- Sys.time()
  burn <- malariasimulation::run_resumable_simulation(t_dist - 1, none)
  seconds <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  state <- burn$state
  saveRDS(state, state_file, compress = FALSE)
  saveRDS(cbind(group[1, c("stratum", "burn_in", "log_eir", "seed")],
                malsim_prevalence(burn$data), burn_seconds = seconds),
          burn_file)
  stamp("burn-in done in", round(seconds), "s")
  rm(burn)
}

# the branches
net_columns <- c("dn0", "rn0", "gamman_days")
for (i in seq_len(nrow(todo))) {
  d <- todo[i, ]
  if (all(net_columns %in% names(d))) {
    net <- list(dn0 = d$dn0, rn0 = d$rn0, gamman_days = d$gamman_days)
  } else if (is.na(d$m)) {
    net <- list(dn0 = NA, rn0 = NA, gamman_days = net_gamman_days)
  } else {
    p <- net_params(d$m)
    net <- list(dn0 = p$dn0, rn0 = p$rn0,
                gamman_days = if ("gamman_days" %in% names(d)) d$gamman_days
                              else net_gamman_days)
  }
  retention <- if ("retention" %in% names(d)) d$retention else "exponential"
  params <- if (is.na(net$dn0)) none else
    malsim_parameters(stratum, log_eir, net$dn0, net$rn0, net$gamman_days,
                      retention)
  set.seed(d$seed + d$branch)
  t0 <- Sys.time()
  sim <- malariasimulation::run_resumable_simulation(
    t_end, params, initial_state = state, restore_random_state = TRUE)
  seconds <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  saveRDS(cbind(d, net_dn0 = net$dn0, net_rn0 = net$rn0,
                net_gamman_days = net$gamman_days,
                malsim_cases(sim$data), branch_seconds = seconds),
          run_file(d$run))
  stamp("branch", d$branch, "done in", round(seconds), "s")
  rm(sim)
  invisible(gc())
}
if (all(file.exists(run_file(group$run)))) {
  unlink(state_file)
}
