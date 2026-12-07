# Effectiveness curves from the emulator (emulator.R), shared by curves.R, ratio_panel.R and tornado.R. Needs the
# tidyverse and mgcv, and settings.R.

# the net draws of a region's file (net_draws.R) in long form: one row per draw, k and net type, with the new net's
# feeding success s_n0, killed share of blocked attempts q_kill, log gamman and rnm
net_draws_long <- function(hut, types) {
  map_dfr(types, function(tp) {   # tp, not type: tibble() would read its own column type
    tibble(draw = hut$draw, k = hut$k, type = tp,
           s_n0 = hut[[paste0("s_", tp)]],
           q_kill = hut[[paste0("q_", tp)]],
           log_g = log(hut[[paste0("gamman_", tp)]]),
           rnm = hut[[paste0("rnm_", tp)]])
  })
}

# the draws clamped to the design's ranges (the emulator is not extrapolated)
clamp_to_design <- function(long, emulator) {
  em <- emulator[[1]]
  mutate(long,
         s_n0 = pmin(pmax(s_n0, em$s_range[1]), em$s_range[2]),
         q_kill = pmin(pmax(q_kill, em$q_range[1]), em$q_range[2]),
         log_g = pmin(pmax(log_g, em$log_g_range[1]), em$log_g_range[2]),
         rnm = pmin(pmax(rnm, em$rnm_range[1]), em$rnm_range[2]))
}

# the shares of each net type's draw values outside the design, by input (clamped by clamp_to_design())
clamped_shares <- function(long, emulator) {
  em <- emulator[[1]]
  long %>%
    group_by(type) %>%
    summarise(s_above = mean(s_n0 > em$s_range[2]),
              q_above = mean(q_kill > em$q_range[2]),
              half_life_below = mean(log_g < em$log_g_range[1]),
              half_life_above = mean(log_g > em$log_g_range[2]),
              rnm_below = mean(rnm < em$rnm_range[1]),
              rnm_above = mean(rnm > em$rnm_range[2]), .groups = "drop")
}

# a stratum's log EIR at which the history's nets at bioassay mortality k give prevalence p, for each k: the inverse
# in log EIR of its prevalence smooth, by bisection on all k at once (NA where p is outside the smooth's range of
# log EIR)
inverse_prevalence <- function(fit, range, p, k) {
  z <- function(x) as.vector(predict(fit, tibble(log_eir = x, k = k))) - qlogis(p)
  lo <- rep(range[1], length(k))
  hi <- rep(range[2], length(k))
  outside <- z(lo) > 0 | z(hi) < 0
  while (max(hi - lo) > 1e-10) {
    mid <- (lo + hi) / 2
    above <- z(mid) > 0
    hi[above] <- mid[above]
    lo[!above] <- mid[!above]
  }
  if_else(outside, NA_real_, (lo + hi) / 2)
}

# each stratum's log EIR at each prevalence level and each k of k_grid, with the history's nets at that k: one row
# per stratum, prevalence and k
level_eirs <- function(emulator, prevalence) {
  expand_grid(stratum = strata$stratum, prevalence = prevalence) %>%
    mutate(eir = map2(stratum, prevalence, function(s, p) {
      tibble(k = k_grid, log_eir = inverse_prevalence(emulator[[s]]$prevalence, emulator[[s]]$log_eir_range, p, k_grid))
    })) %>%
    unnest(eir)
}

# the emulated y = log(cases with the switch's campaign / without) of a stratum for every row of long, each at the
# log EIR of its k in eir (k, log_eir: one prevalence level's log EIR at each bioassay mortality). Exact, not
# discretised, prediction, so that a row's prediction does not depend on the other rows; in blocks of 10,000 rows
# (each a 10,000 x 1,728 model matrix)
emulated_y <- function(emulator, stratum, long, eir) {
  log_eir <- eir$log_eir[match(round(100 * long$k), round(100 * eir$k))]
  stopifnot(!anyNA(log_eir))
  as.vector(predict(emulator[[stratum]]$effect, mutate(long, log_eir = log_eir), discrete = FALSE,
                    block.size = 10000))
}

# the share of cases averted A = 1 - exp(y) of each row of long, relative to the draw's pyrethroid-only net at k = 1:
# one row per draw and k, a column per net type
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
