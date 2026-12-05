# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# Benchmark: seconds per simulated year of a MINT-like malariasimulation run,
# by population and EIR, with nets distributed on day 1 (60% use).
# Usage: Rscript bench_scale.R <population> <init_EIR> <years>
source("/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/mint_rerun/bench_common.R")
args <- commandArgs(trailingOnly = TRUE)
population <- as.numeric(args[1])
eir <- as.numeric(args[2])
years <- as.numeric(args[3])
set.seed(1)
p <- mint_parameters(population, "seasonal") |>
  add_nets(day = 1) |>
  set_equilibrium(init_EIR = eir)
r <- timed(run_simulation(years * year, p))
res <- data.frame(population = population, init_EIR = eir, years = years,
                  seconds = r$seconds,
                  seconds_per_year = r$seconds / years,
                  pfpr_0_5 = pfpr_0_5(r$value, 1, years * year))
print(res)
out <- "/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/mint_rerun/bench_scale_results.csv"
write.table(res, out, sep = ",", row.names = FALSE,
            col.names = !file.exists(out), append = file.exists(out))
