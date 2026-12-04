# malariasimple (0.1.0, deterministic) runs for the design: settings from
# common.R, MINT's three species weighted into one (stratum_single_species()).
# Deterministic, so every branch of a burn-in is run from equilibrium for the
# whole 9 years: the burn-in part is identical across branches (checked), so
# they share the burn-in state; there are no random numbers.
# Larval and other bionomics are malariasimple's defaults (those of
# malariasimulation's gamb_params); one drug, daily_ft the sum of MINT's AL
# and SP-AQ coverage.

# parameters for one stratum at one log EIR, without nets (m = NA) or with a
# net of hut mortality m distributed at t_dist; or with a net given as `net`
# (list of dn0, rn0, gamman_days; validation runs); n_days the run's length
simple_parameters <- function(stratum, log_eir, m = NA, n_days = t_end,
                              net = NULL) {
  sp <- stratum_single_species(stratum)
  s <- mint_seasonality[[strata$seasonality[strata$stratum == stratum]]]
  p <- malariasimple::get_parameters(
    n_days = n_days, stochastic = FALSE, human_pop = 100000,
    Q0 = sp[["Q0"]], phi_bednets = sp[["phi_bednets"]],
    phi_indoors = sp[["phi_indoors"]], mum = sp[["mum"]],
    daily_ft = sum(treatment),
    prevalence_rendering_min_ages = c(2, 0) * year,
    prevalence_rendering_max_ages = c(10, 5) * year,
    clin_inc_rendering_min_ages = 0,
    clin_inc_rendering_max_ages = Inf)
  p <- malariasimple::set_seasonality(p, g0 = s[1], g = s[2:4], h = s[5:7])
  if (is.null(net) && !is.na(m)) {
    net <- c(as.list(net_params(m)), gamman_days = net_gamman_days)
  }
  if (!is.null(net)) {
    p <- malariasimple::set_bednets(
      p, days = t_dist, coverages = net_use,
      gamman = net$gamman_days,
      retention = net_retention_years * year,
      dn0 = net$dn0, rn = net$rn0, rnm = net_rnm)
  }
  malariasimple::set_equilibrium(p, init_EIR = exp(log_eir))
}

# summaries of one run's output (matrix, one row per day): prevalence 2-10
# and 0-5 at distribution (prevalence_windows), and if it runs past t_dist,
# cases per person per year over t_dist..t_end, all ages
simple_summary <- function(out, human_pop = 100000) {
  out <- as.data.frame(out)
  prev <- function(num, den, days) {
    w <- out$time %in% days
    mean(out[[num]][w] / out[[den]][w])
  }
  res <- list()
  for (w in names(prevalence_windows)) {
    res[[paste0("pfpr_2_10_", w)]] <-
      prev("n_detect_730_3650", "n_730_3650", prevalence_windows[[w]])
    res[[paste0("pfpr_0_5_", w)]] <-
      prev("n_detect_0_1825", "n_0_1825", prevalence_windows[[w]])
  }
  if (max(out$time) >= t_end) {
    w <- out$time >= t_dist & out$time <= t_end
    res$cases <- sum(out$n_clin_inc_0_Inf[w]) / human_pop / post_years
    res$eir_at_dist <- out$EIR_mean[out$time == t_dist - 1]
  }
  as.data.frame(res)
}

# one burn-in and its branches (rows of the design with this burn_in id):
# returns one row per branch
run_burn_in_simple <- function(design_rows) {
  rows <- lapply(seq_len(nrow(design_rows)), function(i) {
    d <- design_rows[i, ]
    out <- malariasimple::run_simulation(
      simple_parameters(d$stratum, d$log_eir, d$m))
    cbind(d, simple_summary(out))
  })
  res <- do.call(rbind, rows)
  # the branches share the burn-in: identical before distribution (to 1e-3;
  # set_bednets splits the population into net groups at equilibrium, which
  # moves prevalence by about 2e-5)
  stopifnot(diff(range(res$pfpr_2_10_mean365)) < 1e-3)
  res
}

# one validation burn-in (rows of validation_design.csv): branches with MINT's
# own net parameters (dn0, rn0, gamman_days); branch 0 without nets
run_validation_simple <- function(design_rows) {
  rows <- lapply(seq_len(nrow(design_rows)), function(i) {
    d <- design_rows[i, ]
    net <- if (is.na(d$dn0)) NULL else
      list(dn0 = d$dn0, rn0 = d$rn0, gamman_days = d$gamman_days)
    out <- malariasimple::run_simulation(
      simple_parameters(d$stratum, d$log_eir, net = net))
    cbind(d, simple_summary(out))
  })
  do.call(rbind, rows)
}
