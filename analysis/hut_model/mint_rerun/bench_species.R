# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# Does a single weighted-average species (as malariasimple and the stateMINT
# training runs use) give the same net effect as MINT's three-species mix?
# malariasimulation, three species 50/25/25, otherwise as bench_simple.R (one
# drug, AL at 41.6%), same init EIR; compare with bench_simple_comparison.csv.
# Usage: Rscript bench_species.R <population> <init_EIR>
source("/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/mint_rerun/bench_common.R")
args <- commandArgs(trailingOnly = TRUE)
population <- as.numeric(args[1])
eir <- as.numeric(args[2])
set.seed(1)

n_days <- (burn_in_years + post_years) * year
t_dist <- burn_in_years * year + 1
s <- mint_seasonality$seasonal
ft <- 0.416
net <- list(dn0 = 0.3408, rn0 = 0.6371, gamman = 2.64)

p <- get_parameters(overrides = list(
  human_population = population,
  prevalence_rendering_min_ages = 0,
  prevalence_rendering_max_ages = 5 * year,
  clinical_incidence_rendering_min_ages = 0,
  clinical_incidence_rendering_max_ages = 100 * year,
  model_seasonality = TRUE, g0 = s[1], g = s[2:4], h = s[5:7]))
p <- set_species(p, species = list(gamb_params, arab_params, fun_params),
                 proportions = c(0.5, 0.25, 0.25))
p <- set_drugs(p, list(AL_params))
p <- set_clinical_treatment(p, drug = 1, timesteps = 1, coverages = ft)
p_nets <- add_nets(p, day = t_dist, dn0 = net$dn0, rn0 = net$rn0,
                   gamman = net$gamman)
p <- set_equilibrium(p, init_EIR = eir)
p_nets <- set_equilibrium(p_nets, init_EIR = eir)
burn <- timed(run_resumable_simulation(t_dist - 1, p))
none <- timed(run_resumable_simulation(
  n_days, p, initial_state = burn$value$state, restore_random_state = TRUE))
nets <- timed(run_resumable_simulation(
  n_days, p_nets, initial_state = burn$value$state,
  restore_random_state = TRUE))
res <- data.frame(
  model = "malariasimulation_3species", population = population,
  burn_s = burn$seconds, none_s = none$seconds, nets_s = nets$seconds,
  pfpr_0_5_year_before = pfpr_0_5(burn$value$data, t_dist - year, t_dist - 1),
  cases_none = cases_per_person_year(none$value$data, t_dist, n_days),
  cases_nets = cases_per_person_year(nets$value$data, t_dist, n_days))
res$cases_averted <- res$cases_none - res$cases_nets
res$relative_reduction <- res$cases_averted / res$cases_none
print(res)
write.csv(res, "/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/mint_rerun/bench_species_results.csv",
          row.names = FALSE)
