# malariasimulation (3.0.1) runs, with the settings of settings.R. Three species (gamb_params, arab_params, fun_params
# at MINT's 50/25/25, each stratum's Q0, phi_indoors and phi_bednets from stratum_species()), compartmental mosquitoes
# (individual_mosquitoes = FALSE, as africa_LSM_impact), 100,000 people, AL and SP-AQ treatment. A burn-in runs from
# equilibrium without nets, through the history's campaigns, to day t_dist - 1 with run_resumable_simulation(); each
# branch, with or without the switch's campaign, resumes from its saved state with
# restore_random_state = TRUE, so all branches of a burn-in share its state and its random numbers (common random
# numbers).

# parameters for one stratum: the history's campaigns (history_campaign_days) of the net history, and, if switch is
# given, the switch's campaign at t_dist of that net; each net a list of dn0, rn0, gamman (days, the mean lifetime of
# its insecticidal effect) and rnm (the repelling of a net with no insecticide left); campaign coverages and the
# logistic retention of settings.R
malsim_parameters <- function(stratum, log_eir, history, switch = NULL) {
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
  base <- list(malariasimulation::gamb_params, malariasimulation::arab_params, malariasimulation::fun_params)
  species <- lapply(seq_along(base), function(i) {
    x <- base[[i]]
    stopifnot(x$species == sp$species[i])
    x$Q0 <- sp$Q0[i]
    x$phi_indoors <- sp$phi_indoors[i]
    x$phi_bednets <- sp$phi_bednets[i]
    x
  })
  p <- malariasimulation::set_species(p, species = species, proportions = sp$proportion)
  p <- malariasimulation::set_drugs(p, list(malariasimulation::AL_params, malariasimulation::SP_AQ_params))
  p <- malariasimulation::set_clinical_treatment(p, drug = 1, timesteps = 1, coverages = treatment[["AL"]])
  p <- malariasimulation::set_clinical_treatment(p, drug = 2, timesteps = 1, coverages = treatment[["SP_AQ"]])
  campaigns <- c(rep(list(history), length(history_campaign_days)), if (!is.null(switch)) list(switch))
  n_species <- length(species)
  net_matrix <- function(name) {
    matrix(rep(sapply(campaigns, `[[`, name), n_species), nrow = length(campaigns), ncol = n_species)
  }
  nets <- list(
    parameters = p,
    timesteps = campaign_days[seq_along(campaigns)],
    coverages = campaign_cov[seq_along(campaigns)],
    dn0 = net_matrix("dn0"),
    rn = net_matrix("rn0"),
    rnm = net_matrix("rnm"),
    gamman = sapply(campaigns, `[[`, "gamman"),
    logistic_half_life = net_retention_half_life_days,
    logistic_k = net_retention_k
  )
  p <- set_bednets_any_rnm(nets)
  malariasimulation::set_equilibrium(p, init_EIR = exp(log_eir))
}

# set_bednets() for nets whose repelling may rise with age. malariasimulation 3.0.1's set_bednets() requires rnm < rn,
# i.e. repelling that falls as the net ages. A net can repel less when new than when old (a dual-AI net's
# chlorfenapyr kills mosquitoes the untreated net would repel), and prob_repelled_bednets(), (rn - rnm) decay + rnm,
# is valid either way; so pass a smaller rnm to the check and set the intended one after it (dn0 + rn <= 1 keeps
# dn + rn <= 1 at every age). nets: set_bednets()'s arguments
set_bednets_any_rnm <- function(nets) {
  rnm <- nets$rnm
  if (any(nets$rnm >= nets$rn)) nets$rnm <- nets$rn / 2
  p <- do.call(malariasimulation::set_bednets, nets)
  p$bednet_rnm <- rnm
  p
}

# prevalence 2-10 and 0-5 (microscopy) before the switch, from the burn-in's output
malsim_prevalence <- function(data) {
  res <- list()
  for (w in names(prevalence_windows)) {
    rows <- data$timestep %in% prevalence_windows[[w]]
    res[[paste0("pfpr_2_10_", w)]] <- mean(data$n_detect_lm_730_3650[rows] / data$n_age_730_3650[rows])
    res[[paste0("pfpr_0_5_", w)]] <- mean(data$n_detect_lm_0_1825[rows] / data$n_age_0_1825[rows])
  }
  as.data.frame(res)
}

# cases per person per year, all ages, over t_dist..t_end, and in each year
malsim_cases <- function(data) {
  per_year <- function(from, to) {
    rows <- data$timestep >= from & data$timestep <= to
    sum(data$n_inc_clinical_0_36500[rows]) / mean(data$n_age_0_36500[rows]) / ((to - from + 1) / year)
  }
  starts <- t_dist + (seq_len(post_years) - 1) * year
  res <- data.frame(cases = per_year(t_dist, t_end))
  for (y in seq_len(post_years)) {
    res[[paste0("cases_year", y)]] <- per_year(starts[y], starts[y] + year - 1)
  }
  res
}

# net use (the share of people using a net) on the given days
malsim_net_use <- function(data, days, names) {
  use <- data$n_use_net[match(days, data$timestep)] / malsim_population
  setNames(as.data.frame(as.list(use)), names)
}

# the burn-in's net use: the day after each history campaign, and the day before the switch
malsim_use_history <- function(data) {
  malsim_net_use(data, c(history_campaign_days + 1, t_dist - 1),
                 c(paste0("use_after_y", (history_campaign_days - 1) / year), "use_before_switch"))
}

# a branch's net use: the day after the switch, at t_end, and averaged over t_dist..t_end
malsim_use_branch <- function(data) {
  rows <- data$timestep >= t_dist & data$timestep <= t_end
  cbind(malsim_net_use(data, c(t_dist + 1, t_end), c("use_after_switch", "use_end")),
        use_mean = mean(data$n_use_net[rows]) / malsim_population)
}
