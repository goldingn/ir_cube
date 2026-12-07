# Effectiveness curves from the emulator (emulator.R), shared by curves.R, ratio_panel.R, tornado.R and
# plot_ratio_churcher.R. Needs the tidyverse and mgcv, and settings.R. log EIR is the log no-intervention EIR
# (malariasimulation's init_EIR; emulator.R).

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

# a stratum's log EIR at which prevalence without nets is p: the inverse of its prevalence smooth (NA outside its
# range of log EIR)
inverse_prevalence <- function(fit, range, p) {
  f <- function(x) predict(fit, data.frame(log_eir = x)) - qlogis(p)
  if (f(range[1]) > 0 || f(range[2]) < 0) {
    return(NA_real_)
  }
  uniroot(f, range, tol = 1e-8)$root
}

# each stratum's log EIR at each prevalence level: the inverse of its no-net prevalence smooth (NA outside the
# burn-ins' range)
eir_levels <- function(emulator, prevalence) {
  expand_grid(stratum = strata$stratum, prevalence = prevalence) %>%
    mutate(log_eir = map2_dbl(stratum, prevalence, function(s, p) {
      inverse_prevalence(emulator[[s]]$prevalence, emulator[[s]]$log_eir_range, p)
    }))
}

# the emulated y = log(cases with the switch's campaign / without) of a stratum at a log EIR, for every row of long.
# Exact, not discretised, prediction, so that a row's prediction does not depend on the other rows; in blocks of
# 10,000 rows (each a 10,000 x 1,728 model matrix)
emulated_y <- function(emulator, stratum, long, log_eir) {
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

# The effectiveness curves of every stratum and prevalence level of levels (eir_levels()): each net type's share of
# cases averted relative to the draw's pyrethroid-only net at k = 1 (relative_averted()), with residuals on y if eps is
# given (columns stratum, prevalence, draw, type, eps). One row per stratum, prevalence, draw and k; e (pyr), e_d
# (dual), e_pbo_east and e_pbo_west (where long has those types)
strata_curves <- function(emulator, long, levels, eps = NULL) {
  levels %>%
    pmap_dfr(function(stratum, prevalence, log_eir) {
      y <- emulated_y(emulator, stratum, long, log_eir)
      if (!is.null(eps)) {
        y <- y + left_join(mutate(select(long, draw, type), stratum = stratum, prevalence = prevalence), eps,
                           by = c("stratum", "prevalence", "draw", "type"))$eps
      }
      relative_averted(long, y) %>%
        mutate(stratum = stratum, prevalence = prevalence) %>%
        select(stratum, prevalence, draw, k,
               any_of(c(e = "pyr", e_d = "dual", e_pbo_east = "pbo_east", e_pbo_west = "pbo_west")))
    })
}

# Churcher et al. (2024)'s nets (data/churcher2024/: appendix 3, pyrethroid-only nets; appendix 5, pyrethroid-pyrrole
# nets), at resistance 1 - k: their dn0 and rn0 as s = 1 - dn0 - rn0 and q = dn0 / (dn0 + rn0), as net_draws.R's;
# gamman, the mean lifetime of the insecticidal effect in years, in days; and their rnm 0.24
churcher_rnm <- 0.24
churcher_net <- function(file, k) {
  tab <- read_csv(file.path(HUT, "data/churcher2024", file), show_col_types = FALSE, name_repair = "unique_quiet")
  row <- match(round(100 * (1 - k)), round(100 * tab$resistance))
  stopifnot(!anyNA(row))
  tibble(s = 1 - tab$dn0[row] - tab$rn0[row], q = tab$dn0[row] / (tab$dn0[row] + tab$rn0[row]),
         gamman = year * tab$gamman[row], rnm = churcher_rnm)
}
# both net types at the switch as Churcher et al.'s, in net_draws.R's columns: without posterior draws, so one draw
churcher_nets <- function(k) {
  bind_cols(
    tibble(draw = 0L, k = k),
    rename_with(churcher_net("pyrethroid_only_nets.csv", k), ~ paste0(.x, "_pyr")),
    rename_with(churcher_net("pyrethroid_pyrrole_nets.csv", k), ~ paste0(.x, "_dual"))
  )
}
