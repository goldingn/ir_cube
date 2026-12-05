# MINT-like malariasimulation setup shared by the benchmarks.
# Settings follow the public traces of the MINT v2 pipeline:
# - species 50% An. gambiae s.s., 25% An. arabiensis, 25% An. funestus
#   (MINT v2 user guide; malariasimulation's gamb/arab/fun_params, unmodified:
#   MINT's high/low biting variants are not public)
# - seasonal / perennial Fourier coefficients from CosmoNaught/MINT
#   src/simulation_controller/set_seasonality.R
# - treatment: AL 24.2%, SP-AQ 17.4% (mrc-ide/africa_LSM_impact, "In the MINT
#   tool we simulate the 42% of people receive treatment")
# - one mass distribution at the end of a 6-year burn-in, 60% use, retention
#   5 years (africa_LSM_impact; user guide: about half still use nets after 3
#   years), rnm 0.24
# - pyrethroid-only net at 0% bioassay survival, Mosq-Net-Efficacy
#   parameters/pyrethroid_only_nets.csv (May 2022) medians
library(malariasimulation)

year <- 365
burn_in_years <- 6
post_years <- 3

mint_seasonality <- list(
  seasonal = c(0.285505, -0.1328150, 0.0109352, 0.0139190,
               0.3253520, -0.1046750, 0.0779865),
  perennial = c(0.285277, -0.0216681, 0.0529426, 0.0073646,
                0.0248801, 0.0242904, -0.0168910)
)

mint_parameters <- function(population, seasonality = "seasonal") {
  s <- mint_seasonality[[seasonality]]
  p <- get_parameters(overrides = list(
    human_population = population,
    prevalence_rendering_min_ages = 0,
    prevalence_rendering_max_ages = 5 * year,
    clinical_incidence_rendering_min_ages = 0,
    clinical_incidence_rendering_max_ages = 100 * year,
    model_seasonality = TRUE,
    g0 = s[1], g = s[2:4], h = s[5:7],
    individual_mosquitoes = FALSE
  ))
  p <- set_species(p, species = list(gamb_params, arab_params, fun_params),
                   proportions = c(0.5, 0.25, 0.25))
  p <- set_drugs(p, list(AL_params, SP_AQ_params))
  p <- set_clinical_treatment(p, drug = 1, timesteps = 1, coverages = 0.242)
  p <- set_clinical_treatment(p, drug = 2, timesteps = 1, coverages = 0.174)
  p
}

# one mass distribution at `day`; dn0, rn0 and gamman (years) for one net
add_nets <- function(p, day, use = 0.6, dn0 = 0.3408, rn0 = 0.6371,
                     gamman = 2.64) {
  n_species <- 3
  set_bednets(
    p,
    timesteps = day,
    coverages = use,
    retention = 5 * year,
    dn0 = matrix(dn0, nrow = 1, ncol = n_species),
    rn = matrix(rn0, nrow = 1, ncol = n_species),
    rnm = matrix(0.24, nrow = 1, ncol = n_species),
    gamman = gamman * year
  )
}

# mean clinical cases per person per year, all ages, over days `from`..`to`
cases_per_person_year <- function(out, from, to) {
  w <- out$timestep >= from & out$timestep <= to
  sum(out$n_inc_clinical_0_36500[w]) / mean(out$n_age_0_36500[w]) /
    ((to - from + 1) / year)
}

pfpr_0_5 <- function(out, from, to) {
  w <- out$timestep >= from & out$timestep <= to
  mean(out$n_detect_lm_0_1825[w] / out$n_age_0_1825[w])
}

timed <- function(expr) {
  t <- system.time(value <- expr)
  list(value = value, seconds = unname(t["elapsed"]))
}
