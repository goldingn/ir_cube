# Pilot check: a no-net run straight through (same seed as the burn-in)
# against the burn-in plus its no-net branch, which restores the burn-in's
# random state: they should give the same cases, if branches share the
# burn-in's state and random numbers.
# Usage: Rscript pilot_continuous.R <burn_in in pilot_design.csv>
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
source(file.path(HUT, "mint_sim/common.R"))
source(file.path(HUT, "mint_sim", "sim_malariasimulation.R"))
b <- commandArgs(trailingOnly = TRUE)[1]
design <- read.csv(file.path(mint_sim_dir, "results", "pilot_design.csv"))
g <- design[design$burn_in == b, ][1, ]
set.seed(g$seed)
t0 <- Sys.time()
sim <- malariasimulation::run_resumable_simulation(
  t_end, malsim_parameters(g$stratum, g$log_eir))
res <- cbind(g[, c("stratum", "burn_in", "log_eir", "seed")],
             malsim_prevalence(sim$data), malsim_cases(sim$data),
             seconds = as.numeric(difftime(Sys.time(), t0, units = "secs")))
print(res)
saveRDS(res, file.path(results_dir("malariasimulation"), paste0(b, "_continuous.rds")))
