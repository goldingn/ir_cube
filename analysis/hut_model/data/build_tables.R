# The hut-trial data tables: one table of trials, one of hut arms (each physical arm once, with its 24 h and/or 72 h
# dead) and one of the trials' own bioassays (each test once), from the extraction tables in extraction/ and the
# decisions in decisions/; with each arm's feeding and entering counts and experiment block, each treated arm's product,
# and each trial's hut design and dominant species. Writes <HUT_OUT>/stan_data/tables/: trials.csv, arms.csv,
# bioassays.csv, product_key.csv, product_index.csv, which build_stan_data.R, the checks and the figures read.
#   Rscript analysis/hut_model/data/build_tables.R   (from the repository root)
# Needs R/functions.R (infer_sample_size()) and outputs/bioassay_rho_hierarchical.csv (the IR cube's bioassay
# overdispersion rho per insecticide, written by R/fig_illustrate_bioassay_variability.R; not in git) under the IR cube
# checkout that holds the IR cube's outputs: environment variable IRC_ROOT, default the repository root.
#
# Sources (extraction/):
#   data_pyr.csv                pyrethroid-only arms and their trial bioassays: Churcher et al. 2024's 51 rows of the
#                               Nash et al. 2021 database, and newer trials
#   data_dual_trials.csv        dual-AI trials (the pyrethroid-only comparator arm of each), data_dual_arms.csv the
#                               dual-AI arms; dual_ai_eht_comparisons.csv trial dates and the comparators' 24 h counts
#   data_pbo_trials.csv         PBO trials (comparator arms), data_pbo_arms.csv the PBO arms
#   data_untreated_arms.csv     untreated arms; data_aged_arms.csv field-aged treated arms
#   data_bioassays_all.csv      every trial bioassay read from its source; digitised.csv figure-only bioassays
#   time_points_primary.csv, time_points_churcher.csv   24 h and 72 h hut counts read from the papers
# Decisions (decisions/): fulltext_*.csv (the full-text check of every source: values set, rows added),
# bioassay_audit.csv (bioassays on conditioned samples).
#
# Rules, in the order applied:
#  Arms
#   - a hut arm enters once: arms repeated across sources (Churcher's rows repeated per bioassay insecticide,
#     comparators shared between data sets) are merged, keeping every time point printed; each arm carries its net's
#     pyrethroid
#   - Churcher's unpublished dual-AI rows: Interceptor G2 against Interceptor (both alpha-cypermethrin), year 2017,
#     each its own site
#   - Nash trial 34 is Nash trial 15 entered twice: its arms that match trial 15's (type, product, n) are dropped, the
#     others move to trial 15; Nash trial 36 (cow-baited) is dropped
#   - known errors: Bayili 2017 dual-AI arm (488 = 78% x 626 is the 24 h count; 72 h 80%, WHOPES 2017 Table 2.3);
#     Tungu 2021 trial 1 Interceptor 72 h dead 34 (Table 2)
#   - 24 h / 72 h counts: dual_w13 and dual_w15 dropped (Churcher rows 19, 21: Martin 2024a's mosquitoes, already in
#     dual_w26, dual_w27); Camara 2018 (dual_w1) 24 h and 72 h read from Fig. 3; N'Guessan 2016 (Nash trial 13) 24 h =
#     deaths at collection (S1 dataset) for U13, P20; new 24 h counts for arms without one; Sovegnon 2024 trial 1
#     (dual_w10) 72 h counts dropped (holding die-off: untreated 2/325 dead by 24 h, 167/325 by 72 h), 24 h kept
#   - the full-text check: values set (fulltext_set.csv) and arms added (fulltext_new_arms.csv)
#  Trials
#   - year: the trial start year, else the publication year minus 2 (year_imputed); N'Guessan 2016 2014 (WHOPES 2017);
#     the full-text check's corrections; trials with neither arms nor bioassays dropped
#   - trials that share a bioassay test form one population, named after its first trial (alphabetically), which
#     carries the test; except Hughes 2020's 2018 test, which serves only the 2017 trial, and the Syme 2023b/2025 and
#     Agbevo 2024 tests, which serve dual_w20 or dual_w21 by period
#  Bioassays (WHO tube tests of the trials' own populations)
#   - every row of data_bioassays_all.csv and digitised.csv, with these exceptions: bottle tests; Nash trials 34, 36;
#     Oruni 2024's May 2023 tests (3 months before the hut trial); Hughes 2020 on the 2016 trial (above); tests on
#     conditioned samples (bioassay_audit.csv verdict remove_conditioned: survivors of hut or net exposure)
#   - a test serving several trials of one population enters once
#   - An. coluzzii and An. gambiae s.s. tests of one test occasion pooled (N and D summed)
#   - where the source prints no result (flag not_in_source: Nash trial 33), the compiled value (data_pyr.csv)
#   - where the source prints the % but not the number tested (flag N_not_printed, a stated range included; for a
#     digitised test the % read from the figure): N = infer_sample_size(%) as the IR cube data preparation
#     (R/functions.R), D = round(N x % / 100)
#   - the full-text check's tests (fulltext_new_bioassays.csv), species pooled as above: a test pooled with an existing
#     row takes its place, the others are appended
#   - rho: the IR cube's overdispersion of the test's insecticide
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
suppressMessages(library(tidyverse))
source("R/functions.R")   # infer_sample_size()
EX <- file.path(HUT, "data/extraction")
DE <- file.path(HUT, "data/decisions")
OUT <- out_dir("stan_data", "tables")
rd <- function(dir, f) read_csv(file.path(dir, f), show_col_types = FALSE)
round_half_up <- function(x) floor(x + 0.5 + 1e-9)

insecticide_of <- function(x) case_when(
  str_detect(x, regex("alpha", TRUE)) ~ "alpha-cypermethrin",
  str_detect(x, regex("lambda", TRUE)) ~ "lambda-cyhalothrin",
  str_detect(x, regex("delta", TRUE)) ~ "deltamethrin",
  str_detect(x, regex("permethrin", TRUE)) ~ "permethrin",
  TRUE ~ NA_character_)
net_pyrethroid <- function(x) case_when(
  str_detect(x, regex("olyset", TRUE)) ~ "permethrin",
  str_detect(x, regex("permanet|dawaplus|yorkool|panda|tsara", TRUE)) ~ "deltamethrin",
  str_detect(x, regex("interceptor|duranet|magnet|royal sentry|veeralin|vector guard", TRUE)) ~ "alpha-cypermethrin",
  TRUE ~ NA_character_)

# ------------------------------------------------------------------------------------------------ compiled arms
arms <- list(); trials <- list()
add_arm <- function(arm_id, trial, type, product, pyrethroid, n, d24 = NA, d72 = NA, source) {
  arms[[length(arms) + 1]] <<- tibble(arm_id, trial, type, product, pyrethroid, n, d24, d72, source)
}
# pyrethroid-only rows: an arm is a (trial, net, n, dead) combination
pyr <- rd(EX, "data_pyr.csv") %>% filter(source != "source") %>%
  mutate(tp = coalesce(hut_timepoint_h, 24), arm_key = paste(trial, net, N_h, D_h),
         arm_id = paste0("P", match(arm_key, arm_key)))
for (a in split(pyr, pyr$arm_id)) {
  a <- a[1, ]
  add_arm(a$arm_id, a$trial, "pyrethroid", a$net, net_pyrethroid(a$net), a$N_h,
          d24 = if (a$tp == 24) a$D_h else NA, d72 = if (a$tp == 72) a$D_h else NA, source = paste0(a$source, ": ", a$trial))
}
trials[["pyr"]] <- pyr %>% distinct(trial, site = site_label, year)
row_arm <- pyr$arm_id; row_trial <- pyr$trial
# dual-AI trials: a comparator linked to a pyrethroid-only row is that row's arm; the others are new arms of the trial
comp <- rd(EX, "dual_ai_eht_comparisons.csv") %>%
  select(comparison_id, trial_start, trial_year_approx, pyr_n, pyr_dead_24h, pyr_dead_72h)
dt <- rd(EX, "data_dual_trials.csv") %>%
  left_join(comp, by = "comparison_id") %>%
  mutate(tp = coalesce(pyr_tp, 72),
         trial = if_else(link > 0, row_trial[pmax(link, 1)], paste0("dual_w", wi)),
         year = coalesce(as.numeric(substr(trial_start, 1, 4)), trial_year_approx, b_year, 2017),
         site = if_else(is.na(trial_id) & source == "Churcher 26", paste0("churcher_dual_", churcher_row), site_label),
         product = coalesce(pyr_product, "Interceptor (assumed)"),
         arm_id = if_else(link > 0, row_arm[pmax(link, 1)], paste0("D", j)))
dual_arm_of_j <- set_names(dt$arm_id, dt$j); dual_trial_of_j <- set_names(dt$trial, dt$j)
for (r in seq_len(nrow(dt))) {
  x <- dt[r, ]
  d24 <- if (x$tp == 24) x$d1 else if (!is.na(x$pyr_dead_24h) && coalesce(x$pyr_n, -1) == x$n1) x$pyr_dead_24h else NA
  d72 <- if (x$tp == 72) x$d1 else NA
  add_arm(x$arm_id, x$trial, "pyrethroid", x$product, net_pyrethroid(x$product), x$n1, d24, d72,
          source = paste0("dual-AI ", x$source, ": ", coalesce(x$trial_id, paste("row", x$churcher_row))))
}
trials[["dual"]] <- dt %>% filter(link == 0) %>% group_by(trial) %>%
  summarise(site = first(site), year = mean(year), .groups = "drop")
da <- rd(EX, "data_dual_arms.csv") %>%
  mutate(product = coalesce(dual_product, "Interceptor G2 (assumed)"),
         pyrethroid = if_else(str_detect(product, regex("permanet", TRUE)), "deltamethrin", "alpha-cypermethrin"))
for (r in seq_len(nrow(da))) {
  x <- da[r, ]
  add_arm(paste0("A", x$k), dual_trial_of_j[[as.character(x$j)]], "dual", x$product, x$pyrethroid, x$n2, d72 = x$d2,
          source = paste0("dual-AI arm ", x$k))
}
# PBO trials: a comparator linked to a pyrethroid-only row or a dual-AI trial is that arm; the others are new
pt <- rd(EX, "data_pbo_trials.csv") %>%
  mutate(arm_id = case_when(link > 0 ~ row_arm[pmax(link, 1)],
                            !is.na(dual_link) ~ unname(dual_arm_of_j[as.character(dual_link)]),
                            TRUE ~ paste0("B", j)),
         trial = case_when(link > 0 ~ row_trial[pmax(link, 1)],
                           !is.na(dual_link) ~ unname(dual_trial_of_j[as.character(dual_link)]),
                           TRUE ~ paste0("pbo_", trial_id)),
         year = coalesce(as.numeric(substr(trial_start, 1, 4)), b_year))
for (r in seq_len(nrow(pt))) {
  x <- pt[r, ]
  add_arm(x$arm_id, x$trial, "pyrethroid", x$pyr_net_label, x$pyr_pyrethroid, x$n1, x$d1_24h, x$d1_72h,
          source = paste0("PBO trial: ", x$trial_id))
}
trials[["pbo"]] <- pt %>% filter(str_starts(trial, "pbo_")) %>% group_by(trial) %>%
  summarise(site = first(site_label), year = mean(year), .groups = "drop")
pa <- rd(EX, "data_pbo_arms.csv")
pbo_trial_of_j <- set_names(pt$trial, pt$j)
for (r in seq_len(nrow(pa))) {
  x <- pa[r, ]
  add_arm(paste0("Q", x$k), pbo_trial_of_j[[as.character(x$j)]], "pbo", x$pbo_product, x$pbo_pyrethroid, x$n2,
          x$d2_24h, x$d2_72h, source = paste0("PBO arm ", x$k))
}
# merge repeated arms: every record of one arm must agree on n and on each time point it prints
arms_raw <- bind_rows(arms)
stopifnot(arms_raw %>% group_by(arm_id) %>%
            summarise(ok = n_distinct(n) == 1 & n_distinct(na.omit(d24)) <= 1 & n_distinct(na.omit(d72)) <= 1) %>%
            pull(ok) %>% all())
arms <- arms_raw %>% group_by(arm_id) %>%
  summarise(trial = first(trial), type = first(type), product = first(product), pyrethroid = first(na.omit(pyrethroid)),
            n = first(n), d24 = first(na.omit(c(d24, NA))), d72 = first(na.omit(c(d72, NA))),
            sources = paste(unique(source), collapse = " | "), .groups = "drop")
# field-aged treated arms and untreated arms
aged <- rd(EX, "data_aged_arms.csv")
untreated <- rd(EX, "data_untreated_arms.csv")
arms <- bind_rows(
  arms %>% mutate(age_years = 0),
  aged %>% transmute(arm_id, trial, type, product, pyrethroid, n, d24, d72, age_years = months / 12, sources = source),
  untreated %>% transmute(arm_id, trial, type = "untreated", product, pyrethroid = NA_character_, n, d24, d72,
                          age_years = 0, sources = source))
# trials with no date printed: publication year (from the trial name) minus 2
trials <- bind_rows(trials) %>% group_by(trial) %>%
  summarise(site = first(site), year = mean(year, na.rm = TRUE), .groups = "drop") %>%
  mutate(year_imputed = is.na(year), year = coalesce(year, as.numeric(str_extract(trial, "(19|20)[0-9]{2}")) - 2))

# ------------------------------------------------------------------------------------------------ arm decisions
# Nash trial 34 = Nash trial 15 (Cove 2015): trial 34's arms with trial 15's type, product and n are duplicates
# (counts derived from the WHOPES 2017 report's rounded %; trial 15's are Ngufor 2017's printed counts)
a34 <- arms %>% filter(trial == "Nash trial 34") %>%
  left_join(arms %>% filter(trial == "Nash trial 15") %>% select(type, product, n, arm15 = arm_id),
            by = c("type", "product", "n"), relationship = "one-to-one")
arms <- arms %>% filter(!arm_id %in% a34$arm_id[!is.na(a34$arm15)], trial != "Nash trial 36") %>%
  mutate(trial = if_else(arm_id %in% a34$arm_id, "Nash trial 15", trial))
trials <- trials %>% filter(!trial %in% c("Nash trial 34", "Nash trial 36"))
# Bayili 2017 dual-AI arm: 488 = 78% x 626 (abstract) is the 24 h count; WHOPES 2017 Table 2.3: 80% at 72 h
k_bayili <- da %>% filter(key == "bayili2017")
i <- which(arms$sources == paste("dual-AI arm", k_bayili$k))
stopifnot(nrow(k_bayili) == 1, length(i) == 1, arms$n[i] == 626, is.na(arms$d24[i]), arms$d72[i] == 488)
arms$d24[i] <- 488; arms$d72[i] <- round_half_up(0.80 * 626)
# Tungu 2021 trial 1 Interceptor: 72 h dead 34 (Table 2)
i <- which(arms$type == "pyrethroid" & str_detect(arms$sources, "tungu2021_T1"))
stopifnot(length(i) == 1, arms$d72[i] == 35)
arms$d72[i] <- 34
# N'Guessan 2016: Oct 2014 - Jan 2015 (WHOPES 2017 report)
t13 <- unique(arms$trial[str_detect(arms$sources, regex("nguessan2016|N'Guessan 2016", ignore_case = TRUE))])
stopifnot(length(t13) == 1, trials$year[trials$trial == t13] == 2012)
trials <- trials %>% mutate(year = if_else(trial == t13, 2014, year), year_imputed = if_else(trial == t13, FALSE, year_imputed))
# 24 h / 72 h counts read from the papers (time_points_*.csv, by arm)
tp <- bind_rows(rd(EX, "time_points_primary.csv") %>% select(trial, arm_id, n, d_immediate, d24, d72),
                rd(EX, "time_points_churcher.csv") %>% select(trial, arm_id, n, d24, d72)) %>%
  filter(!is.na(arm_id)) %>% rename(tp_trial = trial, tp_n = n, tp_d24 = d24, tp_d72 = d72)
stopifnot(!anyDuplicated(tp$arm_id))
arms <- arms %>% filter(!trial %in% c("dual_w13", "dual_w15")) %>% left_join(tp, by = "arm_id")
chk <- arms %>% filter(!is.na(tp_n), trial != "dual_w1", !(trial == "Nash trial 13" & arm_id %in% c("U13", "P20")))
stopifnot(arms$n[!is.na(arms$tp_n)] == arms$tp_n[!is.na(arms$tp_n)], identical(chk$d72, chk$tp_d72),
          is.na(chk$d24) | coalesce(chk$d24 == chk$tp_d24, FALSE))
arms <- arms %>%
  mutate(d24 = case_when(is.na(tp_n) ~ d24,
                         trial == "dual_w1" ~ tp_d24,                                        # Camara 2018 Fig. 3
                         trial == "Nash trial 13" & arm_id %in% c("U13", "P20") ~ d_immediate, # N'Guessan 2016 S1
                         TRUE ~ coalesce(d24, tp_d24)),
         d72 = case_when(trial == "dual_w10" ~ NA_real_,                                       # Sovegnon 2024 trial 1
                         !is.na(tp_n) & trial == "dual_w1" ~ tp_d72, TRUE ~ d72))
arms <- arms %>% select(arm_id, trial, type, product, pyrethroid, n, d24, d72, age_years)
# full-text check: values set, arms added (appended in order)
set <- rd(DE, "fulltext_set.csv")
for (r in seq_len(nrow(set))) {
  s <- set[r, ]
  if (s$table == "arms") {
    i <- which(arms$arm_id == s$key)
    stopifnot(length(i) == 1, identical(coalesce(as.character(arms[[s$field]][i]), "NA"), coalesce(s$old, "NA")))
    arms[[s$field]][i] <- as.numeric(s$new)
  } else if (s$table == "trials") {
    i <- which(trials$trial == s$key)
    stopifnot(length(i) == 1, as.character(trials[[s$field]][i]) == s$old)
    trials[[s$field]][i] <- if (s$field == "year_imputed") as.logical(s$new) else as.numeric(s$new)
  }   # (bioassays: flags only)
}
arms <- bind_rows(arms, rd(DE, "fulltext_new_arms.csv") %>% select(all_of(names(arms))))

# ------------------------------------------------------------------------------------------------ bioassays
# the full-text check's tests: extraction rows; the first row of a test that replaces an existing one is that row
nb <- rd(DE, "fulltext_new_bioassays.csv") %>% mutate(rows = map(str_split(extraction_rows, "\\+"), as.integer))
added_rows <- setdiff(unlist(nb$rows), map_int(nb$rows[!is.na(nb$replaces)], 1))
bio <- bind_rows(
  rd(EX, "data_bioassays_all.csv") %>% mutate(from = paste("bioassays_all row", row_number()), pct = pct_printed) %>%
    filter(!row_number() %in% added_rows),
  rd(EX, "digitised.csv") %>% mutate(from = paste("digitised row", row_number()), pct = pct_used)) %>%
  mutate(ord = row_number(), flags = coalesce(flags, ""))
# conditioned samples (bioassay audit)
cond <- rd(DE, "bioassay_audit.csv") %>% filter(verdict == "remove_conditioned")
stopifnot(sum(paste(bio$trial, bio$insecticide, bio$paper_id) %in% paste(cond$trial, cond$insecticide, cond$paper_id)) == nrow(cond))
bio <- bio %>%
  filter(!str_detect(flags, "bottle_test"), !trial %in% c("Nash trial 34", "Nash trial 36"),
         !(paper_id == "oruni2024" & coalesce(str_starts(period, "May 2023"), FALSE)), trial != "hughes2020_Tengrela_2016wild",
         !paste(trial, insecticide, paper_id) %in% paste(cond$trial, cond$insecticide, cond$paper_id))
# no result printed: the compiled value
nis <- str_detect(bio$flags, "not_in_source") & !str_detect(bio$flags, "N_not_printed")
compiled <- pyr %>% transmute(key = paste(trial, insecticide_of(bioassay)), N_b, D_b) %>% distinct()
m <- match(paste(bio$trial, bio$insecticide)[nis], compiled$key)
stopifnot(sum(nis) == 2, !anyNA(m), !anyDuplicated(compiled$key[compiled$key %in% compiled$key[m]]))
bio$N[nis] <- compiled$N_b[m]; bio$D[nis] <- compiled$D_b[m]
# populations: trials sharing a test
pairs <- bind_rows(tibble(a = bio$trial, b = str_match(bio$flags, "shared_test\\(([^)]+)\\)")[, 2]),
                   tibble(a = bio$trial, b = str_split(coalesce(bio$serves, ""), ";")) %>% unnest(b)) %>%
  filter(!is.na(b), b != "", a != b) %>%
  filter(b != "hughes2020_Tengrela_2016wild", !(a %in% c("dual_w20", "dual_w21") & b %in% c("dual_w20", "dual_w21"))) %>%
  transmute(lo = pmin(a, b), hi = pmax(a, b)) %>% distinct(a = lo, b = hi)
pop <- set_names(trials$trial, trials$trial)
repeat {
  old <- pop
  for (i in seq_len(nrow(pairs))) { ids <- pop[c(pairs$a[i], pairs$b[i])]; pop[pop %in% ids] <- min(ids) }
  if (identical(old, pop)) break
}
# a test serving several trials of a population enters once
bio <- bio %>% mutate(population = unname(pop[trial])) %>%
  arrange(trial) %>%
  group_by(population, paper_id, insecticide, species, N, D, period) %>% filter(row_number() == 1) %>%
  ungroup() %>% arrange(ord)
stopifnot(bio$trial == bio$population)
# sibling species pooled per test occasion
pool <- function(x) x %>% summarise(ord = min(ord), from = paste(from, collapse = " + "), N = sum(N), D = sum(D),
                                    .groups = "drop")
sp <- str_detect(bio$flags, "species_split")
bio <- bind_rows(bio %>% filter(!sp),
                 bio %>% filter(sp) %>% group_by(population, trial, insecticide, paper_id, period) %>% pool()) %>%
  arrange(ord)
# number tested not printed
np <- coalesce(str_detect(bio$flags, "N_not_printed"), FALSE)
stopifnot(is.na(bio$N[np]), !is.na(bio$pct[np]))
bio <- bio %>% mutate(N = if_else(np, infer_sample_size(pct), N), D = if_else(np, round(N * pct / 100), D))
# full-text check's tests: N and D summed over their extraction rows
ext <- rd(EX, "data_bioassays_all.csv") %>% mutate(row = row_number())
for (r in seq_len(nrow(nb))) {
  e <- ext[nb$rows[[r]], ]
  stopifnot(e$trial == nb$trial[r], e$insecticide == nb$insecticide[r])
  new <- tibble(trial = nb$trial[r], insecticide = nb$insecticide[r], N = sum(e$N), D = sum(e$D), paper_id = e$paper_id[1],
                from = paste("bioassays_all row", e$row, collapse = " + "))
  if (is.na(nb$replaces[r])) bio <- bind_rows(bio, new) else {
    i <- which(bio$from == paste("bioassays_all row", e$row[1]))
    stopifnot(length(i) == 1)
    bio[i, names(new)] <- new
  }
}
rho <- read_csv(file.path(Sys.getenv("IRC_ROOT", "."), "outputs/bioassay_rho_hierarchical.csv"), show_col_types = FALSE) %>%
  transmute(insecticide = tolower(insecticide_type), rho)
bioassays <- bio %>% left_join(rho, by = "insecticide") %>%
  transmute(trial, insecticide, N = as.integer(N), D = as.integer(D), rho, paper_id, source_rows = from)

# ------------------------------------------------------------------------------------------------ feeding and entering
# per arm, from the hut-outcome extraction (extraction/feeding/group_<k>_arms.csv; arms of unpublished trials have
# none): mosquitoes collected and hut-nights (entering), blood-fed (alive + dead) and its denominator (feeding).
# Fagbohoun 2026 S2: A29 and A30 swapped, as their mortality (the full-text check). Not used for feeding or entering
# (kept in mortality): U12 (Mosha 2008's control is an untreated bed sheet, not a net, so not the untreated-net
# reference); B44, Q57 (Yewhalaw 2022: the per-hut fed % may be human-blood-fed only, 19 fed against 26 in the text).
# Experiment block: the trial, except trials pooling separate experiments with their own untreated controls, nights
# and seasons (decisions/experiment_blocks.csv); the block carries the untreated feeding and entry.
beh_cols <- c("n_collected", "hut_nights", "fed_total", "fed_denominator")
beh <- map_dfr(list.files(file.path(EX, "feeding"), "^group_[1-7]_arms\\.csv$", full.names = TRUE),
               ~ read_csv(.x, col_types = cols(.default = "c"))) %>%
  select(arm_id, all_of(beh_cols)) %>% mutate(across(all_of(beh_cols), as.numeric))
stopifnot(!anyDuplicated(beh$arm_id), all(beh$arm_id %in% arms$arm_id), beh$n_collected[beh$arm_id == "A29"] == 166)
beh[match(c("A29", "A30"), beh$arm_id), beh_cols] <- beh[match(c("A30", "A29"), beh$arm_id), beh_cols]
beh[beh$arm_id %in% c("U12", "B44", "Q57"), beh_cols] <- NA
blocks <- rd(DE, "experiment_blocks.csv")
stopifnot(all(blocks$arm_id %in% arms$arm_id))
arms <- arms %>% left_join(beh, by = "arm_id") %>%
  mutate(block = coalesce(blocks$block[match(arm_id, blocks$arm_id)], trial))

# ------------------------------------------------------------------------------------------------ products
# each treated arm's product name mapped to one product: manufacturer and arm notes stripped (text in brackets after
# the name, ", unwashed", " unwashed", ", new, ...", " alone (no IRS)", " LN", " LLIN"); "Interceptor (G1)" and
# "Interceptor (assumed)" are Interceptor; "Olyset" is Olyset Net; "Veeralin"/"VEERALIN" one product. Brand versions
# stay separate (PermaNet vs PermaNet 2.0, Royal Sentry vs Royal Sentry 2.0, DawaPlus 2.0 / 3.0 / 4.0): different
# formulations. product_index.csv numbers the products (the order of the fit's product effects).
key <- arms %>% filter(type != "untreated") %>%
  transmute(arm_id, type, product_raw = product,
            product = product_raw %>%
              str_replace("^Interceptor \\((G1|assumed)\\)$", "Interceptor") %>%
              str_replace("^Interceptor G2 \\(assumed\\)$", "Interceptor G2") %>%
              str_remove(" alone \\(no IRS\\)$") %>%
              str_remove(",.*$") %>%
              str_remove(" unwashed$") %>%
              str_remove(" \\(.*$") %>%
              str_remove(" (LN|LLIN)$") %>%
              str_replace("^VEERALIN$", "Veeralin") %>%
              str_replace("^Olyset$", "Olyset Net"))
idx <- rd(HUT, "data/product_index.csv")
stopifnot(all(key$product %in% idx$product), key %>% distinct(product, type) %>% count(product) %>% pull(n) == 1)

# ------------------------------------------------------------------------------------------------ trials and checks
trials <- bind_rows(trials %>% mutate(population = unname(pop[trial])),
                    rd(DE, "fulltext_new_trials.csv") %>% select(trial, site, year, year_imputed, population)) %>%
  filter(trial %in% c(arms$trial, bioassays$trial)) %>%
  left_join(rd(DE, "hut_design.csv") %>% select(trial, hut_design), by = "trial") %>%
  left_join(rd(EX, "trial_species.csv") %>% select(trial, dominant_species), by = "trial")
stopifnot(
  all(bioassays$trial %in% trials$trial), all(arms$trial %in% trials$trial), !anyNA(bioassays$rho),
  all(bioassays$D <= bioassays$N), all(bioassays$D >= 0),
  bioassays$trial == trials$population[match(bioassays$trial, trials$trial)],
  all((trials %>% group_by(population) %>% summarise(s = n_distinct(site)))$s == 1),
  !anyDuplicated(arms$arm_id), all(!is.na(arms$d24) | !is.na(arms$d72)), all(arms$d72 >= arms$d24, na.rm = TRUE),
  all(arms$n >= pmax(arms$d24, arms$d72, na.rm = TRUE)), all(arms$type %in% c("untreated", "pyrethroid", "pbo", "dual")),
  all(!is.na(arms$pyrethroid) | arms$type == "untreated"))
write_csv(trials, file.path(OUT, "trials.csv"))
write_csv(arms, file.path(OUT, "arms.csv"))
write_csv(bioassays, file.path(OUT, "bioassays.csv"))
write_csv(key, file.path(OUT, "product_key.csv"))
write_csv(idx, file.path(OUT, "product_index.csv"))
cat("trials", nrow(trials), "populations", n_distinct(trials$population), "sites", n_distinct(trials$site),
    "| arms", nrow(arms), "| bioassays", nrow(bioassays), "\n")
print(count(arms, type, aged = age_years > 0))
