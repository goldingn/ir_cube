# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# Benchmark malariasimple (deterministic and stochastic) against
# malariasimulation for one MINT-like setting with a single, weighted-average
# vector species (malariasimple has one species): cases in the 3 years after a
# 60% pyrethroid-only net distribution, and without nets.
# Usage: Rscript bench_simple.R <malariasimulation_population> <init_EIR>
source("/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/mint_rerun/bench_common.R")
args <- commandArgs(trailingOnly = TRUE)
population <- as.numeric(args[1])
eir <- as.numeric(args[2])
set.seed(1)

n_days <- (burn_in_years + post_years) * year
t_dist <- burn_in_years * year + 1
s <- mint_seasonality$seasonal
# 50/25/25 gambiae/arabiensis/funestus means of malariasimulation's params
species <- list(Q0 = 0.8725, phi_bednets = 0.82, phi_indoors = 0.8825,
                mum = 0.127)
ft <- 0.416 # AL + SP-AQ coverage in the MINT-like setup, as one drug
net <- list(dn0 = 0.3408, rn0 = 0.6371, gamman = 2.64)

## malariasimple
simple_params <- function(with_nets, stochastic = FALSE) {
  p <- malariasimple::get_parameters(
    n_days = n_days, stochastic = stochastic, human_pop = population,
    Q0 = species$Q0, phi_bednets = species$phi_bednets,
    phi_indoors = species$phi_indoors, mum = species$mum, daily_ft = ft,
    prevalence_rendering_min_ages = 0,
    prevalence_rendering_max_ages = 5 * year,
    clin_inc_rendering_min_ages = 0,
    clin_inc_rendering_max_ages = Inf) |>
    malariasimple::set_seasonality(g0 = s[1], g = s[2:4], h = s[5:7])
  if (with_nets) {
    p <- malariasimple::set_bednets(
      p, days = t_dist, coverages = 0.6, gamman = net$gamman * year,
      retention = 5 * year, dn0 = net$dn0, rn = net$rn0, rnm = 0.24)
  }
  malariasimple::set_equilibrium(p, init_EIR = eir)
}
t_simple_none <- timed(malariasimple::run_simulation(simple_params(FALSE)))
t_simple_nets <- timed(malariasimple::run_simulation(simple_params(TRUE)))
t_simple_stoch <- timed(malariasimple::run_simulation(
  simple_params(TRUE, stochastic = TRUE), n_particles = 1))
saveRDS(list(none = as.data.frame(t_simple_none$value),
             nets = as.data.frame(t_simple_nets$value)),
        "/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/mint_rerun/bench_simple_out.rds")

## malariasimulation, the same single species, one drug (AL)
gen <- gamb_params
gen$Q0 <- species$Q0
gen$phi_bednets <- species$phi_bednets
gen$phi_indoors <- species$phi_indoors
gen$mum <- species$mum
p <- get_parameters(overrides = list(
  human_population = population,
  prevalence_rendering_min_ages = 0,
  prevalence_rendering_max_ages = 5 * year,
  clinical_incidence_rendering_min_ages = 0,
  clinical_incidence_rendering_max_ages = 100 * year,
  model_seasonality = TRUE, g0 = s[1], g = s[2:4], h = s[5:7]))
p <- set_species(p, species = list(gen), proportions = 1)
p <- set_drugs(p, list(AL_params))
p <- set_clinical_treatment(p, drug = 1, timesteps = 1, coverages = ft)
p_nets <- set_bednets(
  p, timesteps = t_dist, coverages = 0.6, retention = 5 * year,
  dn0 = matrix(net$dn0), rn = matrix(net$rn0), rnm = matrix(0.24),
  gamman = net$gamman * year)
p <- set_equilibrium(p, init_EIR = eir)
p_nets <- set_equilibrium(p_nets, init_EIR = eir)
burn <- timed(run_resumable_simulation(t_dist - 1, p))
none <- timed(run_resumable_simulation(
  n_days, p, initial_state = burn$value$state, restore_random_state = TRUE))
nets <- timed(run_resumable_simulation(
  n_days, p_nets, initial_state = burn$value$state,
  restore_random_state = TRUE))
saveRDS(list(burn = burn$value$data, none = none$value$data,
             nets = nets$value$data),
        "/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/mint_rerun/bench_simple_malsim_out.rds")
cat("malariasimple columns:\n")
print(head(names(as.data.frame(t_simple_nets$value)), 60))
res <- data.frame(
  population = population, init_EIR = eir,
  simple_det_none_s = t_simple_none$seconds,
  simple_det_nets_s = t_simple_nets$seconds,
  simple_stoch_nets_s = t_simple_stoch$seconds,
  malsim_burn_s = burn$seconds, malsim_none_s = none$seconds,
  malsim_nets_s = nets$seconds,
  malsim_pfpr_year_before = pfpr_0_5(burn$value$data, t_dist - year,
                                     t_dist - 1),
  malsim_cases_none = cases_per_person_year(none$value$data, t_dist, n_days),
  malsim_cases_nets = cases_per_person_year(nets$value$data, t_dist, n_days)
)
print(res)
write.csv(res, "/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/mint_rerun/bench_simple_results.csv",
          row.names = FALSE)
