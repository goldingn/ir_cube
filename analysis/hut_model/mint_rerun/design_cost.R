# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# CPU-hour estimates for the proposed design and alternatives, from the
# single-thread benchmarks on the Linux box (30 Nov 2026, 18:25-18:39 AWST).
dir <- "/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/mint_rerun"
ms <- read.csv(file.path(dir, "bench_malsim_results.csv"))   # 10k, 3 species
sp <- read.csv(file.path(dir, "bench_species_results.csv"))  # 50k, 3 species
sc <- read.csv(file.path(dir, "bench_scale_results.csv"))    # 100k nets

# seconds per simulated year = fixed + per_person * population
line_through <- function(n1, s1, n2, s2) {
  b <- (s2 - s1) / (n2 - n1)
  c(fixed = s1 - b * n1, per_person = b)
}
no_nets <- line_through(1e4, ms$burn_in_s / 6, 5e4, sp$burn_s / 6)
pop <- 1e5
s_year_none <- unname(no_nets["fixed"] + no_nets["per_person"] * pop)
s_year_nets <- sc$seconds_per_year[sc$population == 1e5] # measured at 100k
eir_factor <- 1.15 # higher EIR runs slower: 10k, EIR 100 vs 10, x1.1-1.3
burn_years <- 6; post_years <- 3

cost <- function(burn_ins, none_branches, net_branches) {
  s <- burn_ins * burn_years * s_year_none +
    none_branches * post_years * s_year_none +
    net_branches * post_years * s_year_nets
  s * eir_factor / 3600
}
strata <- 8; groups <- 40; nets_per_group <- 8
design <- cost(strata * groups, strata * groups, strata * groups * nets_per_group)
validation <- cost(strata * 6 * 3, strata * 6 * 3, strata * 6 * 3 * 2)
# MINT-style grid for one set of curves: 56 settings x 6 k x 3 arms x 3 reps,
# each run with its own burn-in; plus cali (3 burn-in runs) per setting x k
mint_grid <- cost(56 * 6 * 3 * 3, 56 * 6 * 3, 56 * 6 * 3 * 2) +
  cost(56 * 6 * 3, 0, 0)
simple_s_run <- 1.0 # malariasimple, deterministic, 9 years (bench_simple.R)
out <- data.frame(
  item = c("s_per_year_100k_no_nets", "s_per_year_100k_nets",
           "design_cpu_hours", "pilot_one_stratum_cpu_hours",
           "validation_cpu_hours", "mint_grid_one_curve_set_cpu_hours",
           "malariasimple_design_cpu_hours",
           "malariasimple_dense_grid_cpu_hours"),
  value = c(s_year_none, s_year_nets, design, design / strata, validation,
            mint_grid,
            strata * groups * (1 + nets_per_group) * simple_s_run / 3600,
            strata * 30 * (1 + 21 * 5) * simple_s_run / 3600))
print(out, digits = 3)
write.csv(out, file.path(dir, "design_cost.csv"), row.names = FALSE)
