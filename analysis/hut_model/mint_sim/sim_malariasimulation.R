# malariasimulation (3.0.1) runs: settings from common.R. Three species
# (gamb_params, arab_params, fun_params at MINT's 50/25/25, each stratum's
# Q0, phi_indoors and phi_bednets from stratum_species()), compartmental
# mosquitoes (individual_mosquitoes = FALSE, as africa_LSM_impact), 100,000
# people, AL and SP-AQ treatment. A burn-in runs from equilibrium to day
# t_dist - 1 with run_resumable_simulation(); each branch resumes from its
# saved state with restore_random_state = TRUE, so all branches of a burn-in
# share its state and its random numbers (common random numbers).

malsim_population <- 100000

# parameters for one stratum, without nets (dn0 = NA) or with one mass
# distribution at t_dist of a net with these dn0, rn0 and gamman (days, the
# mean lifetime of its efficacy), retained as an exponential of mean
# net_retention_years ("exponential", the first design) or along the MITN
# loss curve ("logistic", design_v2.R; common.R)
malsim_parameters <- function(stratum, log_eir, dn0 = NA, rn0 = NA,
                              gamman_days = net_gamman_days,
                              retention = "exponential") {
  stopifnot(retention %in% c("exponential", "logistic"))
  sp <- stratum_species(stratum)
  s <- mint_seasonality[[strata$seasonality[strata$stratum == stratum]]]
  p <- malariasimulation::get_parameters(overrides = list(
    human_population = malsim_population,
    prevalence_rendering_min_ages = c(2, 0) * year,
    prevalence_rendering_max_ages = c(10, 5) * year,
    clinical_incidence_rendering_min_ages = 0,
    clinical_incidence_rendering_max_ages = 100 * year,
    model_seasonality = TRUE,
    g0 = s[1], g = s[2:4], h = s[5:7],
    individual_mosquitoes = FALSE
  ))
  base <- list(malariasimulation::gamb_params, malariasimulation::arab_params,
               malariasimulation::fun_params)
  species <- lapply(seq_along(base), function(i) {
    x <- base[[i]]
    stopifnot(x$species == sp$species[i])
    x$Q0 <- sp$Q0[i]
    x$phi_indoors <- sp$phi_indoors[i]
    x$phi_bednets <- sp$phi_bednets[i]
    x
  })
  p <- malariasimulation::set_species(p, species = species,
                                      proportions = sp$proportion)
  p <- malariasimulation::set_drugs(
    p, list(malariasimulation::AL_params, malariasimulation::SP_AQ_params))
  p <- malariasimulation::set_clinical_treatment(
    p, drug = 1, timesteps = 1, coverages = treatment[["AL"]])
  p <- malariasimulation::set_clinical_treatment(
    p, drug = 2, timesteps = 1, coverages = treatment[["SP_AQ"]])
  if (!is.na(dn0)) {
    n_species <- length(species)
    nets <- list(
      parameters = p,
      timesteps = t_dist,
      coverages = net_use,
      dn0 = matrix(dn0, nrow = 1, ncol = n_species),
      rn = matrix(rn0, nrow = 1, ncol = n_species),
      rnm = matrix(net_rnm, nrow = 1, ncol = n_species),
      gamman = gamman_days
    )
    nets <- c(nets, if (retention == "exponential") {
      list(retention = net_retention_years * year)
    } else {
      list(logistic_half_life = net_logistic_half_life_days,
           logistic_k = net_logistic_k)
    })
    # malariasimulation 3.0.1's set_bednets() requires rnm < rn, i.e. repelling that falls as the net ages. In the
    # fifth design a net can repel less when new than when old (dual-AI: its insecticides kill mosquitoes the untreated
    # net would repel), and prob_repelled_bednets(), (rn - rnm) decay + rnm, is valid either way; so pass a smaller
    # rnm to the check and set the intended one after it (dn0 + rn <= 1 keeps dn + rn <= 1 at every age)
    rnm_set <- nets$rnm
    if (any(nets$rnm >= nets$rn)) nets$rnm <- nets$rn / 2
    p <- do.call(malariasimulation::set_bednets, nets)
    p$bednet_rnm <- rnm_set
  }
  malariasimulation::set_equilibrium(p, init_EIR = exp(log_eir))
}

# prevalence 2-10 and 0-5 (microscopy) before distribution, from the
# burn-in's output
malsim_prevalence <- function(data) {
  res <- list()
  for (w in names(prevalence_windows)) {
    rows <- data$timestep %in% prevalence_windows[[w]]
    res[[paste0("pfpr_2_10_", w)]] <- mean(
      data$n_detect_lm_730_3650[rows] / data$n_age_730_3650[rows])
    res[[paste0("pfpr_0_5_", w)]] <- mean(
      data$n_detect_lm_0_1825[rows] / data$n_age_0_1825[rows])
  }
  as.data.frame(res)
}

# cases per person per year, all ages, over t_dist..t_end, and in each year
malsim_cases <- function(data) {
  per_year <- function(from, to) {
    rows <- data$timestep >= from & data$timestep <= to
    sum(data$n_inc_clinical_0_36500[rows]) /
      mean(data$n_age_0_36500[rows]) / ((to - from + 1) / year)
  }
  starts <- t_dist + (seq_len(post_years) - 1) * year
  res <- data.frame(cases = per_year(t_dist, t_end))
  for (y in seq_len(post_years)) {
    res[[paste0("cases_year", y)]] <- per_year(starts[y], starts[y] + year - 1)
  }
  res
}
