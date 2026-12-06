# Settings and helpers of the transmission simulations behind Fig. 5: malariasimulation 3.0.1 runs of one mass net
# distribution in MINT's eight settings other than prevalence (Churcher et al. 2024), over a design of transmission
# intensities and nets, and the emulator and effectiveness curves fitted to them. Every setting is listed here with its
# source. Base R (the simulation code runs on pods with a minimal library); the emulator, curves and figure scripts use
# the tidyverse.
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
sim_dir <- out_dir("sim")     # design, simulation runs and burn-ins, emulator
fig5_dir <- out_dir("fig5")   # net draws, effectiveness curves, ratio panel, tornado
repo_root <- normalizePath(file.path(HUT, "../.."))

year <- 365

# --- timing ------------------------------------------------------------------
# 6-year burn-in from equilibrium at the burn-in's EIR, then one mass net distribution at day t_dist (the first day
# after the burn-in), and 3 years of follow-up (MINT: cases over the 3 years after distribution; burn-in of 6 years as
# mrc-ide/africa_LSM_impact cluster_calibrate.R years_run_past)
burn_in_years <- 6
post_years <- 3
t_dist <- burn_in_years * year + 1
t_end <- (burn_in_years + post_years) * year

# --- strata ------------------------------------------------------------------
# MINT's 8 settings other than prevalence: human biting (bitingPeople) high or low, indoor biting (bitingIndoors) high
# or low, seasonal or perennial (MINT v2 user guide = Churcher 2024 appendix 6, sections 2.1.2-2.1.5):
#   human biting: 94% (high) or 61% (low) of bites on humans before interventions: the abundance-weighted mean of Q0
#   indoor biting: 97% (high) or 78% (low) of bites taken when people are indoors: the abundance-weighted mean of
#     phi_indoors
# Both are weighted means over An. gambiae s.s. 50%, An. arabiensis 25%, An. funestus 25% (same guide)
strata <- expand.grid(
  biting_people = c("high", "low"),
  biting_indoors = c("high", "low"),
  seasonality = c("seasonal", "perennial"),
  stringsAsFactors = FALSE
)
strata$stratum <- seq_len(nrow(strata))
strata$Q0_target <- ifelse(strata$biting_people == "high", 0.94, 0.61)
strata$phi_indoors_target <- ifelse(strata$biting_indoors == "high", 0.97, 0.78)
strata$label <- sprintf("%s people, %s indoors, %s", strata$biting_people, strata$biting_indoors, strata$seasonality)

# MINT's seasonal and perennial Fourier coefficients (g0, g1-3, h1-3), from CosmoNaught/MINT
# src/simulation_controller/set_seasonality.R
mint_seasonality <- list(
  seasonal = c(0.285505, -0.1328150, 0.0109352, 0.0139190, 0.3253520, -0.1046750, 0.0779865),
  perennial = c(0.285277, -0.0216681, 0.0529426, 0.0073646, 0.0248801, 0.0242904, -0.0168910)
)

# --- vector species ----------------------------------------------------------
# malariasimulation 3.0.1's gamb_params, arab_params and fun_params, in MINT's proportions. MINT's per-species values
# for its high/low settings are not public, so each stratum's species are moved to its weighted targets by one shift
# on the logit scale, common to the three species (keeps each in (0, 1) and their order): logit Q0 to the Q0 target;
# logit phi_indoors to the indoor target. MINT's "indoor biting" is one input (africa_LSM_impact's
# biting_inbed_indoors), so phi_bednets moves with it: each species keeps its default ratio phi_bednets / phi_indoors
# (0.94, 0.93, 0.90)
species_proportions <- c(gamb = 0.5, arab = 0.25, fun = 0.25)
species_defaults <- data.frame(
  species = c("gamb", "arab", "fun"),
  Q0 = c(0.92, 0.71, 0.94),
  phi_indoors = c(0.9, 0.86, 0.87),
  phi_bednets = c(0.85, 0.8, 0.78),
  mum = c(0.132, 0.132, 0.112)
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

# --- treatment ---------------------------------------------------------------
# MINT: 42% of clinical cases treated, AL 24.2% and SP-AQ 17.4% of cases (mrc-ide/africa_LSM_impact
# malaria_simulation_setup.R: "In the MINT tool we simulate the 42% of people receive treatment")
treatment <- c(AL = 0.242248865, SP_AQ = 0.17369117)

# --- nets --------------------------------------------------------------------
# One mass distribution at t_dist to 60% use (MINT's reference net use: the share using nets the night after the
# campaign), no nets or IRS before. Each net is described by the probabilities that a new net kills (dn0) or repels
# (rn0) a mosquito attempting to feed, from the hut-trial model of killing, feeding and entry (net_draws.R), and the
# mean lifetime gamman (days) of its insecticidal effect: malariasimulation decays killing as dn0 exp(-t / gamman) and
# repelling as (rn0 - rnm) exp(-t / gamman) + rnm.
#   rnm        the repelling of a net with no insecticide left, for every net: the hut model's untreated net,
#              1 - p_succeed_untreated_net / 0.699. The simulations used 0.619, the posterior median of a fit of the
#              hut model without the resistance scalings by region. Pending: the final fit gives 0.640
#              (95% interval 0.439-0.809, net_draws.R); using it needs the simulations rerun.
#   retention  the share of nets still held, malariasimulation's logistic retention (Bhatt et al. 2015's compact
#              sigmoid) with half-life 2.5 years and k 20: the all-cause median of the PMI durability-monitoring
#              campaign cohorts (retention.R), whose pooled fit is steeper still; k 20 fits the cohorts' shares held at
#              1-3 years within 0.01
net_use <- 0.6
net_rnm <- 0.619
net_retention_half_life_days <- 2.5 * year
net_retention_k <- 20

# --- design ------------------------------------------------------------------
# Per stratum, n_burn_ins burn-ins with log EIR from a scrambled 1-D Sobol sequence over the stratum's log_eir_range,
# so that the annual mean PfPR2-10 before distribution spans about 3-70% (seasonal: EIR 0.4-250 infectious bites per
# person per year; perennial: 0.3-130; prevalence depends on EIR and seasonality, not on the biting settings, before
# any nets). Each burn-in branches into no nets (branch 0) and n_nets nets placed by a scrambled 3-D Sobol sequence
# (the first n_nets of n_sobol points, so that the design can be extended with the next points of the same sequences)
# over
#   s   the probability that a mosquito attempting to feed under a new net feeds successfully, s_n0, uniform on
#       [0, s_max]
#   q   the share of the blocked attempts that are killed, dn0 / (dn0 + rn0), uniform on [0, q_max]
#   H   the half-life of the insecticidal decay, log-uniform on half_life_range (years), gamman = 365 H / log 2 days
# so dn0 = q (1 - s), rn0 = (1 - q)(1 - s). The ranges cover the hut model's draws for every net type and bioassay
# mortality (s_n0 at most 0.45, q at most 0.75); the curves clamp draws to them
n_burn_ins <- 40
log_eir_ranges <- list(seasonal = log(c(0.4, 250)), perennial = log(c(0.3, 130)))
n_nets <- 24
n_sobol <- 64
s_max <- 0.5
q_max <- 0.8
half_life_range <- c(0.5, 25)

# The first n points of the 1-D Sobol sequence (the base-2 van der Corput sequence), with Owen's nested uniform
# scrambling: each binary digit flipped by a random bit drawn once for each prefix of the digits before it
sobol_1d_owen <- function(n, seed, bits = 30) {
  set.seed(seed)
  digits <- t(sapply(seq_len(n) - 1, function(i) {
    as.integer(intToBits(i))[seq_len(bits)]
  }))
  # van der Corput: bit j of i is binary digit j of the point
  flips <- new.env()
  out <- numeric(n)
  for (i in seq_len(n)) {
    x <- 0
    for (j in seq_len(bits)) {
      key <- paste0("p", paste(digits[i, seq_len(j - 1)], collapse = ""))
      if (is.null(flips[[key]])) {
        flips[[key]] <- sample(0:1, 1)
      }
      x <- x + bitwXor(digits[i, j], flips[[key]]) / 2^j
    }
    out[i] <- x
  }
  out
}

# The first n points of the 3-D Sobol sequence, each dimension with Owen's nested uniform scrambling as
# sobol_1d_owen(): n x 3. Dimension 1 is the van der Corput sequence; dimensions 2 and 3 have direction numbers
# v_c = m_c / 2^c from the primitive polynomials x + 1 (m_1 = 1, m_c = 2 m_(c-1) XOR m_(c-1): 1, 3, 5, 15, ...) and
# x^2 + x + 1 (Joe and Kuo: s = 2, a = 1, m_1 = 1, m_2 = 3, then m_c = 2 m_(c-1) XOR 4 m_(c-2) XOR m_(c-2): 1, 3, 3,
# 15, ...), so binary digit j of point i is the XOR over the bits c >= j of i of bit c - j of m_c
sobol_3d_owen <- function(n, seed, bits = 30) {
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
  for (c in seq_len(bits)[-1]) m2[c] <- bitwXor(2 * m2[c - 1], m2[c - 1])
  m3 <- numeric(bits)
  m3[1:2] <- c(1, 3)
  for (c in 3:bits) {
    m3[c] <- bitwXor(bitwXor(2 * m3[c - 1], 4 * m3[c - 2]), m3[c - 2])
  }
  digits <- list(index_bits, (index_bits %*% t(generator(m2))) %% 2,
                 (index_bits %*% t(generator(m3))) %% 2)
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

# --- outputs -----------------------------------------------------------------
# cases: mean clinical cases per person per year, all ages, over days t_dist to t_end. Prevalence (detected by
# microscopy) in ages 2-10 (the PfPR2-10 maps) and 0-5 (MINT's measure), at distribution: on day t_dist - 1, and
# averaged over the 30 and 365 days before distribution. The emulator and curves use the annual mean PfPR2-10
prevalence_windows <- list(point = t_dist - 1,
                           mean30 = (t_dist - 30):(t_dist - 1),
                           mean365 = (t_dist - 365):(t_dist - 1))
prevalence_measure <- "pfpr_2_10_mean365"

# --- curves ------------------------------------------------------------------
# MINT's prevalence levels, read as PfPR2-10 (each map cell takes the level nearest its PfPR in 2000); the grid of
# bioassay mortality k
prevalence_levels <- c(0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6)
k_grid <- seq(0, 1, by = 0.01)
