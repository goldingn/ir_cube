# Scores of the Churcher 2024 fit bioassays against the two-stage model with
# its fitted iid terms, from iid_draws_<type>.rds. Run from eht_check_iid/:
#   Rscript iid_scores.R
#
# Linear predictor per draw (logit):
#   in sample   m + omega + xi + fitted u + fitted p + fitted sy of the
#               bioassay's own training record
#   out of sample  m + omega + xi at the EHT's cell and year + fitted p of
#               the station pixel (else fresh) + fitted u of that pixel-year
#               (else fresh) + fresh sy (a new study); fresh draws are
#               N(0, SD) at each draw's CCD point, as cell_noise()
# Observation: beta-binomial at the type's external rho with the EHT's n, as
# the cross-validation scoring (ppd_summary()): P(Y <= died) = p_le,
# P(Y >= died) = p_ge, randomised PIT (seeded), and the 95% predictive
# interval of one bioassay's mortality (simulated).
# Writes iid_scores.csv (per bioassay), iid_summary.csv (PIT summaries, with
# the map-only PIT of ../eht_check_churcher for the same bioassays, pit_map,
# and, in sample, map-only at our record's cell and year with fresh u, p and
# sy, pit_map_record) and
# iid_levels.csv (fitted levels near the stations). Mortality in %, iid
# effects on the logit scale.
suppressMessages(library(tidyverse))
here <- getwd()
setwd(file.path(here, "..", "work"))
suppressMessages(source("R/validation_scoring.R"))
setwd(here)
set.seed(string_seed("iid scores"))

files <- list.files(".", "^iid_draws_.*\\.rds$")
score <- function(eta, died, n, rho) {
  p <- plogis(eta)
  s <- ppd_summary(died, n, matrix(p, ncol = 1), rep(rho, length(p)))
  sims <- rbetabinom(length(p), n, p, rho) / n
  tibble(pop_mean = 100 * mean(p),
         pop_q025 = 100 * quantile(p, 0.025, names = FALSE),
         pop_q975 = 100 * quantile(p, 0.975, names = FALSE),
         assay_q025 = 100 * quantile(sims, 0.025, names = FALSE),
         assay_q975 = 100 * quantile(sims, 0.975, names = FALSE),
         p_le = s$cdf_below + s$pmf_at,
         p_ge = 1 - s$cdf_below,
         pit = s$cdf_below + runif(1) * s$pmf_at)
}
summ <- function(x) sprintf("%.2f (%.2f)", mean(x), sd(x))

rows <- list()
levels <- list()
for (file in files) {
  d <- readRDS(file)
  sds <- d$sds
  # in sample: every term fitted
  for (i in seq_len(nrow(d$in_targets))) {
    t <- d$in_targets[i, ]
    eta <- d$in_map[, i] + d$in_iid$u[, i] + d$in_iid$p[, i] +
      d$in_iid$sy[, i]
    # the same record's map with fresh u, p and sy (the earlier map-only
    # comparison, at our record's cell and year)
    eta_fresh <- d$in_map[, i] + rnorm(nrow(sds)) * sds$tau +
      rnorm(nrow(sds)) * sds$sigma_p + rnorm(nrow(sds)) * sds$sigma_sy
    fresh <- score(eta_fresh, t$died, t$n, d$rho)
    rows[[length(rows) + 1]] <- bind_cols(
      tibble(row_id = t$row_id, type = d$type, set = "in sample",
             year_used = t$rec_year, died = t$died, n = t$n,
             m = 100 * t$died / t$n, pit_map = t$pit_map,
             map_mean = 100 * mean(plogis(d$in_map[, i])),
             u = summ(d$in_iid$u[, i]), p = summ(d$in_iid$p[, i]),
             sy = summ(d$in_iid$sy[, i]),
             local = "fitted u, p, sy (own record)",
             pit_map_record = fresh$pit),
      score(eta, t$died, t$n, d$rho))
  }
  # out of sample: station pixel's fitted p and u where present
  for (i in seq_len(nrow(d$out_targets))) {
    t <- d$out_targets[i, ]
    p_term <- d$out_iid$p[, i]
    u_term <- d$out_iid$u[, i]
    have_p <- !anyNA(p_term)
    have_u <- !anyNA(u_term)
    if (!have_p) p_term <- rnorm(nrow(sds)) * sds$sigma_p
    if (!have_u) u_term <- rnorm(nrow(sds)) * sds$tau
    sy_term <- rnorm(nrow(sds)) * sds$sigma_sy
    eta <- d$out_map[, i] + p_term + u_term + sy_term
    rows[[length(rows) + 1]] <- bind_cols(
      tibble(row_id = t$row_id, type = d$type, set = "out of sample",
             year_used = t$year, died = t$died, n = t$n,
             m = 100 * t$died / t$n, pit_map = t$pit_map,
             map_mean = 100 * mean(plogis(d$out_map[, i])),
             u = if (have_u) summ(u_term) else "fresh",
             p = if (have_p) summ(p_term) else "fresh",
             sy = "fresh",
             local = paste0(if (have_p) "fitted p" else "fresh p", ", ",
                            if (have_u) "fitted u" else "fresh u",
                            " (station pixel ", t$station_km, " km)"),
             pit_map_record = t$pit_map),
      score(eta, t$died, t$n, d$rho))
  }
  levels[[length(levels) + 1]] <- d$levels %>%
    mutate(type = d$type,
           mean = colMeans(d$levels_draws)[match(position,
                                                 d$level_positions)],
           sd = apply(d$levels_draws, 2, sd)[match(position,
                                                   d$level_positions)])
}
scores <- bind_rows(rows) %>%
  mutate(inside95 = p_le > 0.025 & p_ge > 0.025,
         below95 = p_le < 0.025, above95 = p_ge < 0.025)
write_csv(scores, "iid_scores.csv")
level_table <- bind_rows(levels) %>%
  select(type, station, term, key, n_records, n_records_type, mean, sd)
write_csv(level_table, "iid_levels.csv")

summary <- bind_rows(
  scores %>% mutate(group = set),
  scores %>% mutate(group = "all")) %>%
  group_by(group) %>%
  summarise(n_bioassays = n(),
            median_pit_map_only = median(pit_map),
            median_pit_map_only_record = median(pit_map_record),
            median_pit_with_local = median(pit),
            mean_pit_map_only = mean(pit_map),
            mean_pit_with_local = mean(pit),
            below_half_map_only = sum(pit_map < 0.5),
            below_half_map_only_record = sum(pit_map_record < 0.5),
            below_half_with_local = sum(pit < 0.5),
            below95 = sum(below95), above95 = sum(above95),
            .groups = "drop")
write_csv(summary, "iid_summary.csv")
options(width = 220)
print(as.data.frame(summary))
print(as.data.frame(scores %>%
  transmute(row_id, set, yr = year_used, obs = sprintf("%.1f (%i)", m, n),
            map = round(map_mean), pop = sprintf("%.0f [%.0f-%.0f]", pop_mean,
                                                 pop_q025, pop_q975),
            assay = sprintf("%.0f-%.0f", assay_q025, assay_q975),
            pit_map = round(pit_map, 2), pit_rec = round(pit_map_record, 2),
            pit = round(pit, 2), inside95,
            u, p, sy)))
