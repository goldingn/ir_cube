# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# Benchmark: one MINT-like malariasimulation run, and the same run split into a
# shared burn-in plus branches (no nets / nets) with the random state restored.
# Usage: Rscript bench_malsim.R <population> <init_EIR> <seasonality>
source("/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/mint_rerun/bench_common.R")
args <- commandArgs(trailingOnly = TRUE)
population <- as.numeric(args[1])
eir <- as.numeric(args[2])
seasonality <- args[3]
set.seed(1)

t_end <- (burn_in_years + post_years) * year
t_dist <- burn_in_years * year + 1

base <- mint_parameters(population, seasonality)
with_nets <- add_nets(base, day = t_dist)
base <- set_equilibrium(base, init_EIR = eir)
with_nets <- set_equilibrium(with_nets, init_EIR = eir)

# 1. one full run with nets (burn-in + 3 years), as MINT runs each table row
full <- timed(run_simulation(t_end, with_nets))

# 2. shared burn-in, then branch to no nets and to nets from the same state
#    (nets can be added on resuming: malariasimulation tests/test-resume.R)
burn <- timed(run_resumable_simulation(t_dist - 1, base))
branch_none <- timed(run_resumable_simulation(
  t_end, base, initial_state = burn$value$state, restore_random_state = TRUE))
branch_nets <- timed(run_resumable_simulation(
  t_end, with_nets, initial_state = burn$value$state,
  restore_random_state = TRUE))

post <- c(t_dist, t_end)
res <- data.frame(
  population = population, init_EIR = eir, seasonality = seasonality,
  full_run_s = full$seconds,
  burn_in_s = burn$seconds,
  branch_none_s = branch_none$seconds,
  branch_nets_s = branch_nets$seconds,
  pfpr_0_5_year_before = pfpr_0_5(burn$value$data, t_dist - year, t_dist - 1),
  cases_none = cases_per_person_year(branch_none$value$data, post[1], post[2]),
  cases_nets = cases_per_person_year(branch_nets$value$data, post[1], post[2]),
  cases_nets_full_run = cases_per_person_year(full$value, post[1], post[2])
)
print(res)
out <- "/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/mint_rerun/bench_malsim_results.csv"
write.table(res, out, sep = ",", row.names = FALSE,
            col.names = !file.exists(out), append = file.exists(out))
