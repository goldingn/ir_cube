# Settings and helpers shared by the MINT-style simulation pipeline (test run,
# 30 Nov 2026). Replaces the MINT lookup tables behind Fig. 5 (Churcher et al.
# 2024) with our own transmission simulations, for either simulator:
#   malariasimple      deterministic, one vector species (MINT's mix weighted
#                      into one species)
#   malariasimulation  individual-based, stochastic, MINT's three species
# Every setting is listed here with its source. Base R throughout (the
# simulation code); the emulator, curves and figure scripts use the tidyverse.

source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
mint_sim_dir <- MINT_OUT   # results, figures, logs (code: file.path(HUT, "mint_sim"))
checks_dir <- HUT_CHECKS
epi_worktree <- normalizePath(file.path(HUT, "../.."))   # the repository root

year <- 365

# --- timing ------------------------------------------------------------------
# 6-year burn-in from equilibrium at the burn-in's EIR, then one mass net
# distribution at day t_dist (first day after the burn-in, "time 0"), and 3
# years of follow-up (MINT: cases over the 3 years after distribution; burn-in
# of 6 years as mrc-ide/africa_LSM_impact cluster_calibrate.R years_run_past)
burn_in_years <- 6
post_years <- 3
t_dist <- burn_in_years * year + 1
t_end <- (burn_in_years + post_years) * year

# --- strata ------------------------------------------------------------------
# MINT's 8 settings other than prevalence: human biting (bitingPeople) high or
# low, indoor biting (bitingIndoors) high or low, seasonal or perennial
# (MINT v2 user guide = Churcher 2024 appendix 6, sections 2.1.2-2.1.5):
#   human biting: 94% (high) or 61% (low) of bites on humans before
#     interventions: the abundance-weighted mean of Q0
#   indoor biting: 97% (high) or 78% (low) of bites taken when people are
#     indoors: the abundance-weighted mean of phi_indoors
# Both are weighted means over An. gambiae s.s. 50%, An. arabiensis 25%,
# An. funestus 25% (same guide)
strata <- expand.grid(
  biting_people = c("high", "low"),
  biting_indoors = c("high", "low"),
  seasonality = c("seasonal", "perennial"),
  stringsAsFactors = FALSE
)
strata$stratum <- seq_len(nrow(strata))
strata$Q0_target <- ifelse(strata$biting_people == "high", 0.94, 0.61)
strata$phi_indoors_target <- ifelse(strata$biting_indoors == "high", 0.97, 0.78)
strata$label <- sprintf("%s people, %s indoors, %s", strata$biting_people,
                        strata$biting_indoors, strata$seasonality)

# MINT's seasonal and perennial Fourier coefficients (g0, g1-3, h1-3), from
# CosmoNaught/MINT src/simulation_controller/set_seasonality.R (as the
# scoping benchmarks, mint_rerun/bench_common.R)
mint_seasonality <- list(
  seasonal = c(0.285505, -0.1328150, 0.0109352, 0.0139190,
               0.3253520, -0.1046750, 0.0779865),
  perennial = c(0.285277, -0.0216681, 0.0529426, 0.0073646,
                0.0248801, 0.0242904, -0.0168910)
)

# --- vector species ----------------------------------------------------------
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

# MINT's mix weighted into one species (malariasimple has one): the
# abundance-weighted means of the per-species values above
stratum_single_species <- function(stratum) {
  sp <- stratum_species(stratum)
  sapply(c("Q0", "phi_indoors", "phi_bednets", "mum"), function(v) {
    sum(sp$proportion * sp[[v]])
  })
}

# --- treatment ---------------------------------------------------------------
# MINT: 42% of clinical cases treated, AL 24.2% and SP-AQ 17.4% of cases
# (mrc-ide/africa_LSM_impact malaria_simulation_setup.R: "In the MINT tool we
# simulate the 42% of people receive treatment"). malariasimple has one drug:
# daily_ft 0.416, the sum
treatment <- c(AL = 0.242248865, SP_AQ = 0.17369117)

# --- nets --------------------------------------------------------------------
# one mass distribution at t_dist to 60% use (MINT's net use: the share using
# nets the night after the campaign; Fig. 5 reads MINT at 60%), no nets or IRS
# before. Retention: net use decays exponentially with a mean of 5 years, the
# same for every net (africa_LSM_impact; MINT v2's value is not public; the
# v2 guide's "about half still use nets after 3 years" implies about 4.3
# years). rnm 0.24 (MINT; africa_LSM_impact). Net half-life: one value for
# every net in this test, MINT's at susceptibility, H = 2.64 years
# (Mosq-Net-Efficacy parameters/pyrethroid_only_nets.csv gamman at k = 1; the
# pyrethroid-pyrrole table copies the pyrethroid-only half-lives). Both
# simulators decay net efficacy as exp(-t / gamman) (malariasimulation 3.0.1
# bednet_decay; malariasimple set_bednets decay_rate = 1 / gamman), so gamman
# is a mean lifetime: gamman = 365 H / ln 2 days (about 1390). MINT v2
# probably passed 365 H itself (the 2022 validation scripts did), so its nets
# decayed about 31% faster (dual_ai/churcher_chain/README.txt, section 3)
net_use <- 0.6
net_retention_years <- 5
net_rnm <- 0.24
net_half_life_years <- 2.64
net_gamman_days <- year * net_half_life_years / log(2)

# Nets of the second design (design_v2.R; retention "logistic"). Retention:
# the Africa-wide MITN net loss curve (Tan et al. 2026, Nat Commun; MITN run
# 08 LLIN curves, the crop-weighted medians of the country half-lives and
# kappas: dual_ai/net_age/loss_curve/africa_loss_curve.csv), the same for
# every net type, S(t) = exp(kappa - kappa / (1 - (t / l)^2)) for t < l, 0
# after, l = h (log 2 / (kappa + log 2))^(-1/2): malariasimulation 3.0.1's
# logistic_net_retention_time(), with logistic_half_life = h in days and
# logistic_k = kappa. Half-life h 1.78 years, kappa 18.6. Each net's
# insecticidal decay is a design input: half-life H (years) log-uniform over
# half_life_range, passed as the mean lifetime gamman = 365 H / log 2 days
net_logistic_half_life_days <- 648.7944151949606
net_logistic_k <- 18.602930195299088
half_life_range <- c(0.5, 25)
n_nets_v2 <- 12

# Hut mortality m to the model's net parameters (dn0, rn0), one function of m
# for every net type: Churcher's chain in Mosq-Net-Efficacy, "R code/Part 5
# Parameter determination median.R" (resistance_ITN_default_params_2_f), with
# the medians of the Part 3 fits:
#   deterrence  det = e exp(d (1 - exp(c s)) / c), s = 1 - m hut survival
#               (April_2022_ento_deterrence_AllRec_extract.rds: c, d, e)
#   feeding     suc = 1 - exp(g (1 - exp(f s)) / f)
#               (April_2022_ento_feeding_0washes_AllRec_extract.rds: a = f,
#               b = g)
#   repeating   rep = 1 - suc - m
# then n1n0 = 1 - det, kp1 = n1n0 suc (capped at kp0 = 0.699), lp1 = n1n0 m,
# jp1 = n1n0 rep + det, and
#   rn0 = (1 - kp1 / kp0) jp1 / (lp1 + jp1)
#   dn0 = (1 - kp1 / kp0) lp1 / (lp1 + jp1)
mne_dir <- file.path(checks_dir, "nash_replicate/Mosq-Net-Efficacy")
part3_medians <- local({
  det <- readRDS(file.path(mne_dir,
    "stan model outputs/April_2022_ento_deterrence_AllRec_extract.rds"))
  fed <- readRDS(file.path(mne_dir,
    "stan model outputs/April_2022_ento_feeding_0washes_AllRec_extract.rds"))
  c(c = median(det$c), d = median(det$d), e = median(det$e),
    f = median(fed$a), g = median(fed$b))
})
net_params <- function(m, p = part3_medians) {
  s <- 1 - m
  det <- p[["e"]] * exp(p[["d"]] * (1 - exp(p[["c"]] * s)) / p[["c"]])
  suc <- 1 - exp(p[["g"]] * (1 - exp(p[["f"]] * s)) / p[["f"]])
  rep <- 1 - suc - m
  kp0 <- 0.699
  n1n0 <- 1 - det
  kp1 <- pmin(n1n0 * suc, kp0)
  lp1 <- n1n0 * m
  jp1 <- n1n0 * rep + (1 - n1n0)
  data.frame(m = m,
             dn0 = (1 - kp1 / kp0) * lp1 / (lp1 + jp1),
             rn0 = (1 - kp1 / kp0) * jp1 / (lp1 + jp1))
}

# --- design ------------------------------------------------------------------
# per stratum, n_burn_ins burn-ins with log EIR from a scrambled 1-D Sobol
# sequence over log_eir_range (set in design.R so that prevalence at
# distribution spans about 3-70%), each branching into no nets plus n_nets
# nets whose hut mortality is stratified over [0, m_max]: one in each 1/n_nets
# of the range, shifted by one uniform draw per burn-in
n_burn_ins <- 40
n_nets <- 8
m_max <- 0.95

# The first n points of the 1-D Sobol sequence (the base-2 van der Corput
# sequence), with Owen's nested uniform scrambling: each binary digit flipped
# by a random bit drawn once for each prefix of the digits before it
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

# The first n points of the 2-D Sobol sequence, each dimension with Owen's
# nested uniform scrambling as sobol_1d_owen(): n x 2. Dimension 1 is the van
# der Corput sequence; dimension 2 has direction numbers v_c = m_c / 2^c from
# the primitive polynomial x + 1 (m_1 = 1, m_c = 2 m_(c-1) XOR m_(c-1): 1, 3,
# 5, 15, ...), so binary digit j of point i is the XOR over the bits c >= j
# of i of bit c - j of m_c
sobol_2d_owen <- function(n, seed, bits = 30) {
  set.seed(seed)
  index_bits <- t(sapply(seq_len(n) - 1, function(i) {
    as.integer(intToBits(i))[seq_len(bits)]
  }))
  m <- numeric(bits)
  m[1] <- 1
  for (c in seq_len(bits)[-1]) {
    m[c] <- bitwXor(2 * m[c - 1], m[c - 1])
  }
  generator <- outer(seq_len(bits), seq_len(bits), function(j, c) {
    ifelse(c >= j, bitwAnd(bitwShiftR(m[c], pmax(c - j, 0)), 1), 0)
  })
  digits <- list(index_bits, (index_bits %*% t(generator)) %% 2)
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

# The first n points of the 3-D Sobol sequence, each dimension with Owen's
# nested uniform scrambling as sobol_1d_owen(): n x 3. Dimensions 1 and 2 as
# sobol_2d_owen(); dimension 3 has direction numbers from the primitive
# polynomial x^2 + x + 1 (Joe and Kuo: s = 2, a = 1, m_1 = 1, m_2 = 3, then
# m_c = 2 m_(c-1) XOR 4 m_(c-2) XOR m_(c-2): 1, 3, 3, 15, ...)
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
# cases: mean clinical cases per person per year, all ages, over days t_dist
# to t_end. Prevalence (detected by microscopy) in ages 2-10 (our PfPR2-10
# maps) and 0-5 (MINT's), at distribution: on day t_dist - 1, and also
# averaged over the 30 and 365 days before distribution
prevalence_windows <- list(point = t_dist - 1,
                           mean30 = (t_dist - 30):(t_dist - 1),
                           mean365 = (t_dist - 365):(t_dist - 1))

results_dir <- function(simulator) {
  file.path(mint_sim_dir, "results", simulator)
}

# --- curves ------------------------------------------------------------------
# MINT's prevalence levels, read as PfPR2-10 here; k grid; the joint model of
# hut mortality (Nash's logistic form, general scenario F); the break-even
# effectiveness e* (R/net_effectiveness.R break_even, read from the epi-impact
# worktree at run time)
prevalence_levels <- c(0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6)
k_grid <- seq(0, 1, by = 0.01)
joint_fit_file <- file.path(checks_dir, "dual_ai/joint/fit_logistic_F.rds")
n_curve_draws <- 200
