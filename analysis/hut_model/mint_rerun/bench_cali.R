# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# Benchmark: model runs and time for one cali calibration of a MINT-like
# setting (no prior nets) to a target PfPR in children under 5, averaged over
# the last burn-in year.
# Usage: Rscript bench_cali.R <population> <target_pfpr> <seasonality>
source("/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/mint_rerun/bench_common.R")
library(cali)
args <- commandArgs(trailingOnly = TRUE)
population <- as.numeric(args[1])
target <- as.numeric(args[2])
seasonality <- args[3]
set.seed(1)

p <- mint_parameters(population, seasonality)
p$timesteps <- burn_in_years * year
summary_last_year <- function(x) {
  pfpr_0_5(x, burn_in_years * year - year + 1, burn_in_years * year)
}
# count the model runs cali makes
n_runs <- 0
counted <- trace(malariasimulation::run_simulation,
                 tracer = quote(n_runs <<- n_runs + 1), print = FALSE,
                 where = asNamespace("malariasimulation"))
t <- system.time(
  eir <- calibrate(parameters = p, target = target,
                   summary_function = summary_last_year,
                   eq_prevalence = target, eq_ft = 0.416,
                   human_population = population)
)
# check the fitted EIR with one more run
check <- run_simulation(p$timesteps, set_equilibrium(p, init_EIR = eir))
res <- data.frame(population = population, target = target,
                  seasonality = seasonality, eir = eir, model_runs = n_runs,
                  seconds = unname(t["elapsed"]),
                  check_pfpr = summary_last_year(check))
print(res)
out <- "/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/mint_rerun/bench_cali_results.csv"
write.table(res, out, sep = ",", row.names = FALSE,
            col.names = !file.exists(out), append = file.exists(out))
