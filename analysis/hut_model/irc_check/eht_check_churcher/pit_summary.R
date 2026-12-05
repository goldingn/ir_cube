# PIT of each Churcher 2024 fit bioassay against the predictive distribution
# of one new bioassay of its n, under the full (two-stage) model and stage 1
# (dynamical) alone, from eht_comparison.csv (primary year and coordinates).
#   P(Y <= y) = p_le, P(Y >= y) = p_ge  (irc_check.R)
#   cdf_below = P(Y < y) = 1 - p_ge, pmf_at = P(Y = y) = p_le - cdf_below
#   randomised PIT = cdf_below + v pmf_at, v ~ U(0, 1) (seeded); mid PIT =
#   cdf_below + pmf_at / 2. Below the central 95% interval: p_le < 0.025;
#   above it: p_ge < 0.025.
# Writes pit_by_bioassay.csv, pit_deciles.csv and pit_summary.csv. The
# summaries use the comparable bioassays (An. gambiae complex, a named
# insecticide) without trial 34 (a probable duplicate of trial 15), and are
# also given with trial 34 and by hut region.
suppressMessages(library(tidyverse))
set.seed(2024)
comparison <- read_csv("eht_comparison.csv", show_col_types = FALSE) %>%
  filter(variant == "primary", coord_variant == "primary")

long <- bind_rows(lapply(c("two_stage", "dynamical"), function(model) {
  comparison %>%
    transmute(row_id, trial, reference, station, hut, insecticide, species,
              comparable, n, died, m, model = model,
              p_le = .data[[paste0(model, "_p_le")]],
              p_ge = .data[[paste0(model, "_p_ge")]])
})) %>%
  mutate(cdf_below = 1 - p_ge,
         pmf_at = pmax(p_le - cdf_below, 0),
         pit_random = cdf_below + runif(n()) * pmf_at,
         pit_mid = cdf_below + pmf_at / 2,
         below95 = p_le < 0.025,
         above95 = p_ge < 0.025,
         band = cut(m, c(-Inf, 20, 30, Inf), right = FALSE,
                    labels = c("<20%", "20-30%", ">=30%")))
write_csv(long, "pit_by_bioassay.csv")

sets <- list(
  "comparable, no trial 34" = long %>% filter(comparable, trial != "34"),
  "comparable, with trial 34" = long %>% filter(comparable),
  "West huts" = long %>% filter(comparable, trial != "34", hut == "West"),
  "East huts" = long %>% filter(comparable, trial != "34", hut == "East"))

deciles <- bind_rows(lapply(names(sets), function(set) {
  sets[[set]] %>%
    mutate(decile = cut(pit_random, seq(0, 1, 0.1), include.lowest = TRUE)) %>%
    count(model, decile, .drop = FALSE) %>%
    mutate(set = set)
}))
write_csv(deciles, "pit_deciles.csv")

summary <- bind_rows(lapply(names(sets), function(set) {
  sets[[set]] %>%
    group_by(model) %>%
    summarise(n_bioassays = n(),
              below95 = sum(below95),
              above95 = sum(above95),
              share_below95 = mean(below95),
              share_above95 = mean(above95),
              mean_pit = mean(pit_random),
              median_pit = median(pit_random),
              share_pit_below_0.5 = mean(pit_random < 0.5),
              share_pit_below_0.1 = mean(pit_random < 0.1),
              # Kolmogorov-Smirnov against uniform, on the randomised PITs
              ks_p = suppressWarnings(ks.test(pit_random, "punif")$p.value),
              .groups = "drop") %>%
    mutate(set = set, .before = 1)
}))
write_csv(summary, "pit_summary.csv")
options(width = 200)
print(as.data.frame(summary %>% mutate(across(where(is.double), ~ round(.x, 3)))))
print(as.data.frame(deciles %>% filter(set == "comparable, no trial 34") %>%
                      pivot_wider(names_from = model, values_from = n)))
