suppressMessages(library(tidyverse)); options(width = 220)
c <- read_csv("dual_ai_eht_comparisons.csv", show_col_types = FALSE) %>%
  mutate(has_counts = !is.na(pyr_dead) & !is.na(dual_dead), both72 = pyr_timepoint_h == "72" & dual_timepoint_h == "72",
         has_bio = !is.na(bioassay_pct_mortality), trial = paste(key, trial_id))
s <- function(d, lab) tibble(set = lab, comparisons = nrow(d), trials = n_distinct(d$trial), studies = n_distinct(d$key),
                             with_counts = sum(d$has_counts), unwashed_both = sum(d$unwashed_both), unwashed_with_counts = sum(d$unwashed_both & d$has_counts),
                             both72_with_counts = sum(d$both72 & d$has_counts), unwashed_72_counts = sum(d$unwashed_both & d$both72 & d$has_counts),
                             with_bioassay = sum(d$has_bio), unwashed_counts_bio = sum(d$unwashed_both & d$has_counts & d$has_bio))
print(bind_rows(s(c, "all"), s(filter(c, in_scope_to_2025), "published/preprinted to 2025"), s(filter(c, !in_scope_to_2025), "2026 only")))
cat("\nChurcher rows matched:\n"); print(c %>% filter(!is.na(churcher_row)) %>% select(comparison_id, study, churcher_row))
core <- c %>% filter(unwashed_both, has_counts)
cat("\nunwashed comparisons with counts, by bioassay availability and Churcher match:\n")
print(core %>% count(in_scope_to_2025, matched = !is.na(churcher_row), has_bio))
q <- function(x) round(quantile(x, c(0, .25, .5, .75, 1), na.rm = TRUE), 1)
cat("\nprimary bioassay % mortality, unwashed comparisons with counts (per comparison):\n"); print(q(core$bioassay_pct_mortality[core$has_bio]))
tri <- core %>% filter(has_bio) %>% distinct(trial, bioassay_pct_mortality, bioassay_insecticide, bioassay_source, in_scope_to_2025)
cat("distinct trials with counts and a bioassay:", nrow(tri), "\n"); print(q(tri$bioassay_pct_mortality))
print(tri %>% arrange(bioassay_pct_mortality), n = 50)
cat("\nall comparisons with a bioassay (per comparison):\n"); print(q(c$bioassay_pct_mortality))
cat("\nbioassay source of primary bioassay:\n"); print(count(c %>% filter(has_bio), bioassay_source, bioassay_test))
cat("\nunwashed comparisons with counts: dual-AI and pyr-only mortality range\n")
print(core %>% transmute(comparison_id, study, trial_id = str_trunc(trial_id, 24), species_group, pyr = round(pyr_dead / pyr_n, 3), dual = round(dual_dead / dual_n, 3), pyr_n, dual_n, bio = bioassay_pct_mortality, bio_ins = bioassay_insecticide, ch = churcher_row, scope = in_scope_to_2025) %>% arrange(bio), n = 60)
