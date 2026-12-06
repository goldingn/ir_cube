# Effectiveness curves from the emulator (emulator.R), shared by curves.R, ratio_panel.R and tornado.R. Needs the
# tidyverse and mgcv, and settings.R.

# the net draws of a region's file (net_draws.R) in long form: one row per draw, k and net type, with the new net's
# feeding success s_n0, killed share of blocked attempts q_kill and log gamman
net_draws_long <- function(hut, types) {
  map_dfr(types, function(tp) {   # tp, not type: tibble() would read its own column type
    tibble(draw = hut$draw, k = hut$k, type = tp,
           s_n0 = hut[[paste0("s_", tp)]],
           q_kill = hut[[paste0("q_", tp)]],
           log_g = log(hut[[paste0("gamman_", tp)]]))
  })
}

# the draws clamped to the design's ranges (the emulator is not extrapolated)
clamp_to_design <- function(long, emulator) {
  em <- emulator[[1]]
  mutate(long,
         s_n0 = pmin(pmax(s_n0, em$s_range[1]), em$s_range[2]),
         q_kill = pmin(pmax(q_kill, em$q_range[1]), em$q_range[2]),
         log_g = pmin(pmax(log_g, em$log_g_range[1]), em$log_g_range[2]))
}

# a stratum's log EIR at prevalence p, the inverse of its prevalence smooth (NA outside its range of log EIR)
inverse_prevalence <- function(fit, range, p) {
  f <- function(x) predict(fit, data.frame(log_eir = x)) - qlogis(p)
  if (f(range[1]) > 0 || f(range[2]) < 0) {
    return(NA_real_)
  }
  uniroot(f, range, tol = 1e-8)$root
}

# the emulated y = log(cases with nets / without) of a stratum at a log EIR, for every row of long
emulated_y <- function(emulator, stratum, long, log_eir) {
  as.vector(predict(emulator[[stratum]]$effect, mutate(long, log_eir = log_eir)))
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
