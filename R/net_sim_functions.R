# Settings and helpers of the transmission simulations behind Fig. 5 (#75):
# malariasimulation 3.0.1 runs of a switch of net type at a mass campaign, after
# a history of pyrethroid-only net campaigns, in MINT's eight settings other
# than prevalence (Churcher et al. 2024), over a design of transmission
# intensities, bioassay mortalities and nets, and the emulator and effectiveness
# curves fitted to them. We follow Churcher et al. (2024); where their
# description is unclear, MINT's current simulation code (CosmoNaught/MINT
# src/simulation_controller/set_bednets.R, commit d1bef8d). Every setting is
# listed here with its source; then the malariasimulation runs
# (malsim_parameters() and the outputs of a run) and the effectiveness curves
# from the emulator. Base R where sourced (the simulation code runs on pods with
# a minimal library); the emulator, curves and figure scripts use the tidyverse
# and mgcv.
source("R/hut_model_functions.R")
# design, simulation runs and burn-ins, emulator
sim_dir <- file.path(HUT_TMP, "sim")
# net draws, effectiveness curves, ratio panel, tornado
fig5_dir <- file.path(HUT_TMP, "fig5")

year <- 365
# the simulated population (malsim_parameters(), below)
malsim_population <- 100000

# --- timing -------------------------------------------------------------------
# From malariasimulation's equilibrium without nets at the burn-in's EIR (day 1
# = 1 January of year 0): pyrethroid-only net campaigns on 1 January of years 0,
# 3 and 6 (history_campaign_days), then the switch, a campaign on 1 January of
# year 9 (t_dist), and cases over the 3 years after it, to day t_end (MINT:
# campaigns on day 1 of years 0, 3, 6 and 9 of a 12-year run; cases over the 3
# years after the switch). The burn-in runs to day t_dist - 1
history_campaign_days <- 1 + year * c(0, 3, 6)
burn_in_years <- 9
post_years <- 3
t_dist <- burn_in_years * year + 1
t_end <- (burn_in_years + post_years) * year

# --- strata -------------------------------------------------------------------
# MINT's 8 settings other than prevalence: human biting (bitingPeople) high or
# low, indoor biting (bitingIndoors) high or low, seasonal or perennial (MINT v2
# user guide = Churcher 2024 appendix 6, sections 2.1.2-2.1.5):
#   human biting: 94% (high) or 61% (low) of bites on humans before
#   interventions: the abundance-weighted mean of Q0 indoor biting: 97% (high)
#   or 78% (low) of bites taken when people are indoors: the abundance-weighted
#   mean of
#     phi_indoors
# Both are weighted means over An. gambiae s.s. 50%, An. arabiensis 25%, An.
# funestus 25% (same guide)
strata <- expand.grid(
  biting_people = c("high", "low"),
  biting_indoors = c("high", "low"),
  seasonality = c("seasonal", "perennial"),
  stringsAsFactors = FALSE
)
strata$stratum <- seq_len(nrow(strata))
strata$Q0_target <- ifelse(strata$biting_people == "high", 0.94, 0.61)
strata$phi_indoors_target <- ifelse(strata$biting_indoors == "high", 0.97, 0.78)

# MINT's seasonal and perennial Fourier coefficients (g0, g1-3, h1-3), from
# CosmoNaught/MINT src/simulation_controller/set_seasonality.R
mint_seasonality <- list(
  seasonal = c(
    0.285505,
    -0.1328150,
    0.0109352,
    0.0139190,
    0.3253520,
    -0.1046750,
    0.0779865
  ),
  perennial = c(
    0.285277,
    -0.0216681,
    0.0529426,
    0.0073646,
    0.0248801,
    0.0242904,
    -0.0168910
  )
)

# --- vector species -----------------------------------------------------------
# malariasimulation 3.0.1's gamb_params, arab_params and fun_params, in MINT's
# proportions. MINT's per-species values for its high/low settings are not
# public, so each stratum's species are moved to its weighted targets by one
# shift on the logit scale, common to the three species (keeps each in (0, 1)
# and their order): logit Q0 to the Q0 target; logit phi_indoors to the indoor
# target. MINT's "indoor biting" is one input (africa_LSM_impact's
# biting_inbed_indoors), so phi_bednets moves with it: each species keeps its
# default ratio phi_bednets / phi_indoors (0.94, 0.93, 0.90)
species_proportions <- c(gamb = 0.5, arab = 0.25, fun = 0.25)
species_defaults <- data.frame(
  species = c("gamb", "arab", "fun"),
  Q0 = c(0.92, 0.71, 0.94),
  phi_indoors = c(0.9, 0.86, 0.87),
  phi_bednets = c(0.85, 0.8, 0.78)
)

# the common logit shift that takes the weighted mean of p to target
logit_shift_to_mean <- function(p, weights, target) {
  f <- function(delta) sum(weights * plogis(qlogis(p) + delta)) - target
  delta <- uniroot(f, c(-10, 10), tol = 1e-10)$root
  plogis(qlogis(p) + delta)
}

# one stratum's species bionomics (data frame, one row per species)
stratum_species <- function(stratum) {
  s <- strata[strata$stratum == stratum, ]
  sp <- species_defaults
  w <- species_proportions[sp$species]
  ratio <- sp$phi_bednets / sp$phi_indoors
  sp$Q0 <- logit_shift_to_mean(sp$Q0, w, s$Q0_target)
  sp$phi_indoors <- logit_shift_to_mean(sp$phi_indoors, w, s$phi_indoors_target)
  sp$phi_bednets <- sp$phi_indoors * ratio
  sp$proportion <- w
  sp
}

# --- treatment ----------------------------------------------------------------
# MINT: 42% of clinical cases treated, AL 24.2% and SP-AQ 17.4% of cases
# (mrc-ide/africa_LSM_impact malaria_simulation_setup.R: "In the MINT tool we
# simulate the 42% of people receive treatment")
treatment <- c(AL = 0.242248865, SP_AQ = 0.17369117)

# --- nets ---------------------------------------------------------------------
# Mass campaigns only, no routine distribution (Churcher et al. 2024, appendix
# 6: "All ITNs are assumed to be distributed through mass campaigns"). Each
# campaign gives nets to a random share of people (malariasimulation's default
# correlation 0, as MINT); a person who already holds a net swaps it for the new
# one. The share is MINT's top-up rule, (target - current) / (1 - current), with
# current the expected use just before the campaign under the retention below
# (campaign_coverages()), so that use the night after the campaign is the
# target:
#   history_use  40%, after each history campaign
#   net_use      70%, after the switch: the mean, over the 13 PMI
#                durability-monitoring cohorts, of access at the campaign
#                (back-cast from the first survey with the retention below)
#                times the share of people with access who used a net
# Each net is described by the probabilities that a new net kills (dn0) or
# repels (rn0) a mosquito attempting to feed, the mean lifetime gamman (days) of
# its insecticidal effect and the repelling rnm of a net with no insecticide
# left: malariasimulation decays killing as dn0 exp(-t / gamman) and repelling
# as (rn0 - rnm) exp(-t / gamman) + rnm. The history's nets are the hut model's
# posterior-mean pyrethroid-only net at the burn-in's bioassay mortality k
# (R/net_sim_setup.R design); the switch's net is the branch's design net
# (below).
#   retention  the share of nets still held, malariasimulation's logistic
#              retention (Bhatt et al. 2015's compact sigmoid) with half-life
#              2.5 years and k 20, for every net: the all-cause median of the
#              PMI durability-monitoring campaign cohorts (R/net_sim_setup.R
#              retention), whose pooled fit is steeper still; k 20 fits the
#              cohorts' shares held at 1-3 years within 0.01
history_use <- 0.4
net_use <- 0.7
net_retention_half_life_days <- 2.5 * year
net_retention_k <- 20

# Bhatt et al. (2015)'s compact sigmoid, malariasimulation's logistic retention:
# the share of nets still held at time t after distribution, with shape k, all
# nets lost by time l (in t's units), and l for a half-life h
compact_sigmoid <- function(t, k, l) {
  u <- pmin(t / l, 1)
  ifelse(u >= 1, 0, exp(k * (1 - 1 / (1 - u^2))))
}
compact_sigmoid_end <- function(h, k) h / sqrt(log(2) / (k + log(2)))
# the share of nets still held t days after distribution: malariasimulation's
# logistic_net_retention_time()
net_retained <- function(t) {
  compact_sigmoid(
    t,
    net_retention_k,
    compact_sigmoid_end(net_retention_half_life_days, net_retention_k)
  )
}

# the share of people given nets at campaigns on days times, each to bring use
# to its target (MINT's top-up rule). A person uses the net of the last campaign
# that gave them one, if still held; so use just before campaign i is sum_j<i
# c_j prod_j<l<i (1 - c_l) S(t_i - t_j)
campaign_coverages <- function(times, targets) {
  cov <- numeric(length(times))
  for (i in seq_along(times)) {
    before <- 0
    for (j in seq_len(i - 1)) {
      later <- if (j + 1 <= i - 1) prod(1 - cov[(j + 1):(i - 1)]) else 1
      before <- before + cov[j] * later * net_retained(times[i] - times[j])
    }
    cov[i] <- (targets[i] - before) / (1 - before)
  }
  cov
}
campaign_days <- c(history_campaign_days, t_dist)
campaign_cov <- campaign_coverages(
  campaign_days,
  c(rep(history_use, length(history_campaign_days)), net_use)
)

# --- design -------------------------------------------------------------------
# Per stratum, n_burn_ins burn-ins placed by a scrambled 2-D Sobol sequence (the
# first two dimensions of sobol_4d_owen()) over
#   log EIR  the stratum's log_eir_range (seasonal: EIR 0.4-1000 infectious
#            bites per person per year; perennial: 0.3-600), so that the annual
#            mean PfPR2-10 before the switch spans the curves' prevalence
#            levels: over each stratum's burn-ins it was 0.02-0.85% at the
#            lowest and 77-83% at the highest (R/net_sim_emulator.R prints it)
#   k        the bioassay mortality of the setting's mosquitoes, uniform on [0,
#            1], which sets the history's nets
# Each burn-in branches into no campaign at the switch (branch 0) and n_nets
# nets placed by a scrambled 4-D Sobol sequence (the first n_nets of n_sobol
# points, so that the design can be extended with the next points of the same
# sequences) over
#   s    the probability that a mosquito attempting to feed under a new net
#        feeds successfully, s_n0, uniform on [0, s_max]
#   q    the share of the blocked attempts that are killed, dn0 / (dn0 + rn0),
#        uniform on [0, q_max]
#   H    the half-life of the insecticidal decay, log-uniform on half_life_range
#        (years), gamman = 365 H / log 2 days
#   rnm  the repelling of a net with no insecticide left, uniform on rnm_range
# so dn0 = q (1 - s), rn0 = (1 - q)(1 - s). The ranges of s and q cover the hut
# model's draws for every net type, region and bioassay mortality (s_n0 at most
# 0.36, q at most 0.73); rnm_range bounds the fit of rnm in R/net_sim_setup.R
# nets and holds Churcher et al. (2024)'s rnm 0.24; the curves clamp draws to
# them
n_burn_ins <- 80
log_eir_ranges <- list(
  seasonal = log(c(0.4, 1000)),
  perennial = log(c(0.3, 600))
)
n_nets <- 48
n_sobol <- 64
s_max <- 0.5
q_max <- 0.8
half_life_range <- c(0.5, 25)
rnm_range <- c(0.20, 0.95)

# The first n points of the 4-D Sobol sequence, each dimension with Owen's
# nested uniform scrambling (each binary digit flipped by a random bit drawn
# once for each prefix of the digits before it): n x 4. Dimension 1 is the van
# der Corput sequence (the 1-D Sobol sequence); dimensions 2-4 have Joe and
# Kuo's direction numbers v_c = m_c / 2^c from the primitive polynomials x + 1
# (s = 1, a = 0, m_1 = 1, then m_c = 2 m_(c-1) XOR m_(c-1): 1, 3, 5, 15, ...),
# x^2 + x + 1 (s = 2, a = 1, m_1 = 1, m_2 = 3, then m_c = 2 m_(c-1) XOR 4
# m_(c-2) XOR m_(c-2): 1, 3, 3, 9, ...) and x^3 + x + 1 (s = 3, a = 1, m_1 = 1,
# m_2 = 3, m_3 = 1, then m_c = 4 m_(c-2) XOR 8 m_(c-3) XOR m_(c-3): 1, 3, 1, 5,
# 31, ...), so binary digit j of point i is the XOR over the bits c >= j of i of
# bit c - j of m_c
sobol_4d_owen <- function(n, seed, bits = 30) {
  set.seed(seed)
  index_bits <- t(sapply(seq_len(n) - 1, function(i) {
    as.integer(intToBits(i))[seq_len(bits)]
  }))
  generator <- function(m) {
    outer(seq_len(bits), seq_len(bits), function(j, c) {
      ifelse(c >= j, bitwAnd(bitwShiftR(m[c], pmax(c - j, 0)), 1), 0)
    })
  }
  m2 <- numeric(bits)
  m2[1] <- 1
  for (c in seq_len(bits)[-1]) {
    m2[c] <- bitwXor(2 * m2[c - 1], m2[c - 1])
  }
  m3 <- numeric(bits)
  m3[1:2] <- c(1, 3)
  for (c in 3:bits) {
    m3[c] <- bitwXor(bitwXor(2 * m3[c - 1], 4 * m3[c - 2]), m3[c - 2])
  }
  m4 <- numeric(bits)
  m4[1:3] <- c(1, 3, 1)
  for (c in 4:bits) {
    m4[c] <- bitwXor(bitwXor(4 * m4[c - 2], 8 * m4[c - 3]), m4[c - 3])
  }
  digits <- list(
    index_bits,
    (index_bits %*% t(generator(m2))) %% 2,
    (index_bits %*% t(generator(m3))) %% 2,
    (index_bits %*% t(generator(m4))) %% 2
  )
  sapply(digits, function(d) {
    flips <- new.env()
    out <- numeric(n)
    for (i in seq_len(n)) {
      x <- 0
      for (j in seq_len(bits)) {
        key <- paste0("p", paste(d[i, seq_len(j - 1)], collapse = ""))
        if (is.null(flips[[key]])) {
          flips[[key]] <- sample(0:1, 1)
        }
        x <- x + bitwXor(d[i, j], flips[[key]]) / 2^j
      }
      out[i] <- x
    }
    out
  })
}

# --- outputs ------------------------------------------------------------------
# cases: mean clinical cases per person per year, all ages, over days t_dist to
# t_end. Prevalence (detected by microscopy) in ages 2-10 (the PfPR2-10 maps)
# and 0-5 (MINT's measure), before the switch: on day t_dist - 1, and averaged
# over the 30 and 365 days before it (R/net_sim_emulator.R prints the range of
# the annual mean PfPR2-10). Net use (the share of people using a net) the day
# after each campaign, just before the switch, and averaged over t_dist to t_end
prevalence_windows <- list(
  point = t_dist - 1,
  mean30 = (t_dist - 30):(t_dist - 1),
  mean365 = (t_dist - 365):(t_dist - 1)
)

# --- curves -------------------------------------------------------------------
# MINT's prevalence levels, read as PfPR2-10 (each map cell takes the level
# nearest its PfPR in 2000); the grid of bioassay mortality k
prevalence_levels <- c(0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6)
k_grid <- seq(0, 1, by = 0.01)

# ---- malariasimulation runs --------------------------------------------------
# malariasimulation (3.0.1) runs, with the settings above. Three species
# (gamb_params, arab_params, fun_params at MINT's 50/25/25, each stratum's Q0,
# phi_indoors and phi_bednets from stratum_species()), compartmental mosquitoes
# (individual_mosquitoes = FALSE, as africa_LSM_impact), 100,000 people, AL and
# SP-AQ treatment. A burn-in runs from equilibrium without nets, through the
# history's campaigns, to day t_dist - 1 with run_resumable_simulation(); each
# branch, with or without the switch's campaign, resumes from its saved state
# with restore_random_state = TRUE, so all branches of a burn-in share its state
# and its random numbers (common random numbers).

# parameters for one stratum: the history's campaigns (history_campaign_days) of
# the net history, and, if switch is given, the switch's campaign at t_dist of
# that net; each net a list of dn0, rn0, gamman (days, the mean lifetime of its
# insecticidal effect) and rnm (the repelling of a net with no insecticide
# left); campaign coverages and the logistic retention above
malsim_parameters <- function(stratum, log_eir, history, switch = NULL) {
  sp <- stratum_species(stratum)
  s <- mint_seasonality[[strata$seasonality[strata$stratum == stratum]]]
  p <- malariasimulation::get_parameters(
    overrides = list(
      human_population = malsim_population,
      prevalence_rendering_min_ages = c(2, 0) * year,
      prevalence_rendering_max_ages = c(10, 5) * year,
      clinical_incidence_rendering_min_ages = 0,
      clinical_incidence_rendering_max_ages = 100 * year,
      model_seasonality = TRUE,
      g0 = s[1],
      g = s[2:4],
      h = s[5:7],
      individual_mosquitoes = FALSE
    )
  )
  base <- list(
    malariasimulation::gamb_params,
    malariasimulation::arab_params,
    malariasimulation::fun_params
  )
  species <- lapply(seq_along(base), function(i) {
    x <- base[[i]]
    stopifnot(x$species == sp$species[i])
    x$Q0 <- sp$Q0[i]
    x$phi_indoors <- sp$phi_indoors[i]
    x$phi_bednets <- sp$phi_bednets[i]
    x
  })
  p <- malariasimulation::set_species(
    p,
    species = species,
    proportions = sp$proportion
  )
  p <- malariasimulation::set_drugs(
    p,
    list(malariasimulation::AL_params, malariasimulation::SP_AQ_params)
  )
  p <- malariasimulation::set_clinical_treatment(
    p,
    drug = 1,
    timesteps = 1,
    coverages = treatment[["AL"]]
  )
  p <- malariasimulation::set_clinical_treatment(
    p,
    drug = 2,
    timesteps = 1,
    coverages = treatment[["SP_AQ"]]
  )
  campaigns <- c(
    rep(list(history), length(history_campaign_days)),
    if (!is.null(switch)) list(switch)
  )
  n_species <- length(species)
  net_matrix <- function(name) {
    matrix(
      rep(sapply(campaigns, `[[`, name), n_species),
      nrow = length(campaigns),
      ncol = n_species
    )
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

# set_bednets() for nets whose repelling may rise with age. malariasimulation
# 3.0.1's set_bednets() requires rnm < rn, i.e. repelling that falls as the net
# ages. A net can repel less when new than when old (a dual-AI net's
# chlorfenapyr kills mosquitoes the untreated net would repel), and
# prob_repelled_bednets(), (rn - rnm) decay + rnm, is valid either way; so pass
# a smaller rnm to the check and set the intended one after it (dn0 + rn <= 1
# keeps dn + rn <= 1 at every age). nets: set_bednets()'s arguments
set_bednets_any_rnm <- function(nets) {
  rnm <- nets$rnm
  if (any(nets$rnm >= nets$rn)) {
    nets$rnm <- nets$rn / 2
  }
  p <- do.call(malariasimulation::set_bednets, nets)
  p$bednet_rnm <- rnm
  p
}

# prevalence 2-10 and 0-5 (microscopy) before the switch, from the burn-in's
# output
malsim_prevalence <- function(data) {
  res <- list()
  for (w in names(prevalence_windows)) {
    rows <- data$timestep %in% prevalence_windows[[w]]
    res[[paste0("pfpr_2_10_", w)]] <- mean(
      data$n_detect_lm_730_3650[rows] / data$n_age_730_3650[rows]
    )
    res[[paste0("pfpr_0_5_", w)]] <- mean(
      data$n_detect_lm_0_1825[rows] / data$n_age_0_1825[rows]
    )
  }
  as.data.frame(res)
}

# cases per person per year, all ages, over t_dist..t_end, and in each year
malsim_cases <- function(data) {
  per_year <- function(from, to) {
    rows <- data$timestep >= from & data$timestep <= to
    sum(data$n_inc_clinical_0_36500[rows]) /
      mean(data$n_age_0_36500[rows]) /
      ((to - from + 1) / year)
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

# the burn-in's net use: the day after each history campaign, and the day before
# the switch
malsim_use_history <- function(data) {
  malsim_net_use(
    data,
    c(history_campaign_days + 1, t_dist - 1),
    c(
      paste0("use_after_y", (history_campaign_days - 1) / year),
      "use_before_switch"
    )
  )
}

# a branch's net use: the day after the switch, at t_end, and averaged over
# t_dist..t_end
malsim_use_branch <- function(data) {
  rows <- data$timestep >= t_dist & data$timestep <= t_end
  cbind(
    malsim_net_use(
      data,
      c(t_dist + 1, t_end),
      c("use_after_switch", "use_end")
    ),
    use_mean = mean(data$n_use_net[rows]) / malsim_population
  )
}

# ---- effectiveness curves from the emulator ----------------------------------
# Effectiveness curves from the emulator (R/net_sim_emulator.R), shared by
# R/net_sim_emulator.R curves, R/net_sim_emulator.R ratio_panel,
# R/fig_epi_impact_supplement.R tornado and R/fig_epi_impact_supplement.R
# ratio_churcher. Needs the tidyverse and mgcv, and the settings above. log EIR
# is the log no-intervention EIR (malariasimulation's init_EIR;
# R/net_sim_emulator.R).

# the net draws of a region's file (R/net_sim_setup.R nets) in long form: one
# row per draw, k and net type, with the new net's feeding success s_n0, killed
# share of blocked attempts q_kill, log gamman and rnm
net_draws_long <- function(hut, types) {
  map_dfr(types, function(tp) {
    # tp, not type: tibble() would read its own column type
    tibble(
      draw = hut$draw,
      k = hut$k,
      type = tp,
      s_n0 = hut[[paste0("s_", tp)]],
      q_kill = hut[[paste0("q_", tp)]],
      log_g = log(hut[[paste0("gamman_", tp)]]),
      rnm = hut[[paste0("rnm_", tp)]]
    )
  })
}

# the emulator (R/net_sim_emulator.R), and the net draws of a set: a region
# (east, west), or a region's draws with PermaNet Dual as the dual-AI net
# (<region>_permanet_dual)
read_emulator <- function() readRDS(file.path(sim_dir, "emulator.rds"))
read_net_draws <- function(set) {
  read_csv(
    file.path(fig5_dir, paste0("net_draws_", set, ".csv")),
    show_col_types = FALSE
  )
}

# the draws clamped to the design's ranges (the emulator is not extrapolated)
clamp_to_design <- function(long, emulator) {
  em <- emulator[[1]]
  mutate(
    long,
    s_n0 = pmin(pmax(s_n0, em$s_range[1]), em$s_range[2]),
    q_kill = pmin(pmax(q_kill, em$q_range[1]), em$q_range[2]),
    log_g = pmin(pmax(log_g, em$log_g_range[1]), em$log_g_range[2]),
    rnm = pmin(pmax(rnm, em$rnm_range[1]), em$rnm_range[2])
  )
}

# the shares of each net type's draw values outside the design, by input
# (clamped by clamp_to_design())
clamped_shares <- function(long, emulator) {
  em <- emulator[[1]]
  long %>%
    group_by(type) %>%
    summarise(
      s_above = mean(s_n0 > em$s_range[2]),
      q_above = mean(q_kill > em$q_range[2]),
      half_life_below = mean(log_g < em$log_g_range[1]),
      half_life_above = mean(log_g > em$log_g_range[2]),
      rnm_below = mean(rnm < em$rnm_range[1]),
      rnm_above = mean(rnm > em$rnm_range[2]),
      .groups = "drop"
    )
}

# a stratum's log EIR at which prevalence without nets is p: the inverse of its
# prevalence smooth (NA outside its range of log EIR)
inverse_prevalence <- function(fit, range, p) {
  f <- function(x) predict(fit, data.frame(log_eir = x)) - qlogis(p)
  if (f(range[1]) > 0 || f(range[2]) < 0) {
    return(NA_real_)
  }
  uniroot(f, range, tol = 1e-8)$root
}

# each stratum's log EIR at each prevalence level: the inverse of its no-net
# prevalence smooth (NA outside the burn-ins' range)
eir_levels <- function(emulator, prevalence) {
  expand_grid(stratum = strata$stratum, prevalence = prevalence) %>%
    mutate(
      log_eir = map2_dbl(stratum, prevalence, function(s, p) {
        inverse_prevalence(
          emulator[[s]]$prevalence,
          emulator[[s]]$log_eir_range,
          p
        )
      })
    )
}

# the emulated y = log(cases with the switch's campaign / without) of a stratum
# at a log EIR, for every row of long. Exact, not discretised, prediction, so
# that a row's prediction does not depend on the other rows; in blocks of 10,000
# rows (each a 10,000 x 1,728 model matrix)
emulated_y <- function(emulator, stratum, long, log_eir) {
  as.vector(predict(
    emulator[[stratum]]$effect,
    mutate(long, log_eir = log_eir),
    discrete = FALSE,
    block.size = 10000
  ))
}

# the share of cases averted A = 1 - exp(y) of each row of long, relative to the
# draw's pyrethroid-only net at k = 1: one row per draw and k, a column per net
# type
relative_averted <- function(long, y) {
  long %>%
    select(draw, k, type) %>%
    mutate(a = 1 - exp(y)) %>%
    pivot_wider(names_from = type, values_from = a) %>%
    group_by(draw) %>%
    mutate(reference = pyr[near(k, 1)]) %>%
    ungroup() %>%
    mutate(across(-c(draw, k, reference), ~ .x / reference)) %>%
    select(-reference)
}

# The effectiveness curves of every stratum and prevalence level of levels
# (eir_levels()): each net type's share of cases averted relative to the draw's
# pyrethroid-only net at k = 1 (relative_averted()), with residuals on y if eps
# is given (columns stratum, prevalence, draw, type, eps). One row per stratum,
# prevalence, draw and k; e (pyr), e_d (dual), e_pbo_east and e_pbo_west (where
# long has those types)
strata_curves <- function(emulator, long, levels, eps = NULL) {
  levels %>%
    pmap_dfr(function(stratum, prevalence, log_eir) {
      y <- emulated_y(emulator, stratum, long, log_eir)
      if (!is.null(eps)) {
        y <- y +
          left_join(
            mutate(
              select(long, draw, type),
              stratum = stratum,
              prevalence = prevalence
            ),
            eps,
            by = c("stratum", "prevalence", "draw", "type")
          )$eps
      }
      relative_averted(long, y) %>%
        mutate(stratum = stratum, prevalence = prevalence) %>%
        select(
          stratum,
          prevalence,
          draw,
          k,
          any_of(c(
            e = "pyr",
            e_d = "dual",
            e_pbo_east = "pbo_east",
            e_pbo_west = "pbo_west"
          ))
        )
    })
}

# strata_curves() of pyrethroid-only and dual-AI nets from a set of net draws
# hut (net_draws_long()'s columns), clamped to the design
pyr_dual_curves <- function(emulator, hut, levels, eps = NULL) {
  strata_curves(
    emulator,
    clamp_to_design(net_draws_long(hut, c("pyr", "dual")), emulator),
    levels,
    eps
  )
}

# Churcher et al. (2024)'s nets (data/raw/churcher2024/: appendix 3,
# pyrethroid-only nets; appendix 5, pyrethroid-pyrrole nets), at resistance 1 -
# k: their dn0 and rn0 as s = 1 - dn0 - rn0 and q = dn0 / (dn0 + rn0), as
# R/net_sim_setup.R nets does; gamman, the mean lifetime of the insecticidal
# effect in years, in days; and their rnm 0.24
churcher_rnm <- 0.24
churcher_net <- function(file, k) {
  tab <- read_csv(
    file.path("data/raw/churcher2024", file),
    show_col_types = FALSE,
    name_repair = "unique_quiet"
  )
  row <- match(round(100 * (1 - k)), round(100 * tab$resistance))
  stopifnot(!anyNA(row))
  tibble(
    s = 1 - tab$dn0[row] - tab$rn0[row],
    q = tab$dn0[row] / (tab$dn0[row] + tab$rn0[row]),
    gamman = year * tab$gamman[row],
    rnm = churcher_rnm
  )
}
# both net types at the switch as Churcher et al.'s, in the columns of
# R/net_sim_setup.R nets: without posterior draws, so one draw
churcher_nets <- function(k) {
  bind_cols(
    tibble(draw = 0L, k = k),
    rename_with(
      churcher_net("pyrethroid_only_nets.csv", k),
      ~ paste0(.x, "_pyr")
    ),
    rename_with(
      churcher_net("pyrethroid_pyrrole_nets.csv", k),
      ~ paste0(.x, "_dual")
    )
  )
}
