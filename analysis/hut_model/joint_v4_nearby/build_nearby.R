# Nearby pyrethroid bioassays for the located hut sites (2 Dec 2026). Run: Rscript build_nearby.R
# Source: the IR cube's modelled bioassay set, modelled_bioassays() in ~/Dropbox/github/ir_cube/R/bioassay_subset.R
# (MTM, IR Mapper and Vector Atlas, cleaned; An. gambiae complex; WHO tube tests; the modal, i.e. discriminating,
# concentration of each insecticide; years from 1995; cells inside the IR cube mask), restricted to permethrin,
# deltamethrin, alpha-cypermethrin and lambda-cyhalothrin. Local files only.
# Steps:
#   1. distance (great circle) from each bioassay to each located hut site (sites.csv); keep those within 200 km
#   2. remove copies of the trials' own bioassays (joint_v4/data_v5/bioassays.csv). Candidates: same insecticide, within
#      50 km of the trial's site, year within 2 of the population's year, and either (a) the same counts (N and D), or
#      (b) the same source paper (author and year), or (c) near counts (N equal and D within 1, or, where data_v5's N is
#      a default or approximation, mortality within 1.5 percentage points); the original values of re-checked or pooled
#      rows (in test_id) count too. (a) and (b) are removed; (c) is decided by hand (own_match_decisions.csv).
#      All candidates and decisions: nearby/own_matches.csv
#   3. write nearby/records.csv (one row per bioassay), nearby/distances.csv (bioassay x site, km <= 200)
suppressMessages(library(tidyverse))
NB <- "/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/joint_v4_nearby"
V4 <- "/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/joint_v4"
IRC <- "/home/nick/Dropbox/github/ir_cube"
dir.create(file.path(NB, "nearby"), showWarnings = FALSE)
pyrethroids <- c("permethrin", "deltamethrin", "alpha-cypermethrin", "lambda-cyhalothrin")
# IR cube modelled bioassays (its functions use paths relative to the repository)
owd <- setwd(IRC)
suppressMessages(library(terra))
source("R/functions.R"); source("R/bioassay_subset.R")
mb <- modelled_bioassays()
setwd(owd)
cube <- mb$df %>%
  mutate(insecticide = tolower(insecticide_type)) %>%
  filter(insecticide %in% pyrethroids) %>%
  transmute(rid = row_number(), database, record_id, study, ircube_site = site, country = country_name, latitude,
            longitude, cell, year, insecticide, concentration, test_type, N = mosquito_number, D = died, n_imputed)
stopifnot(!anyNA(cube$N), !anyNA(cube$D), all(cube$D <= cube$N), all(cube$N > 0))
sites <- read_csv(file.path(NB, "sites.csv"), show_col_types = FALSE) %>% filter(!is.na(latitude))
km_between <- function(lat1, lon1, lat2, lon2) {   # haversine, Earth radius 6371 km
  r <- pi / 180
  a <- sin((lat2 - lat1) * r / 2)^2 + cos(lat1 * r) * cos(lat2 * r) * sin((lon2 - lon1) * r / 2)^2
  2 * 6371 * asin(pmin(1, sqrt(a)))
}
dist <- sites %>% select(site, s_lat = latitude, s_lon = longitude) %>%
  cross_join(cube %>% select(rid, latitude, longitude)) %>%
  mutate(km = km_between(s_lat, s_lon, latitude, longitude)) %>%
  filter(km <= 200) %>% select(rid, site, km)
# 2. the trials' own bioassays
bio <- read_csv(file.path(V4, "data_v5", "bioassays.csv"), show_col_types = FALSE)
trials <- read_csv(file.path(V4, "data_v5", "trials.csv"), show_col_types = FALSE)
pops <- trials %>% group_by(population) %>% summarise(year = mean(year), site = first(site), .groups = "drop")
# values of each own row: current, and the original values in test_id (BA-<trial>-<ins>-<N>-<D>[-dig<k>], '+' joins
# pooled tests)
own <- bio %>% mutate(own_row = row_number(), population = trials$population[match(trial, trials$trial)]) %>%
  left_join(pops %>% rename(pop_year = year), by = "population") %>%
  mutate(approx_N = str_detect(coalesce(flags, ""), "N_default_50|N_approx|N_from_methods|N_range|N_from_compilation"))
own_values <- bind_rows(
  own %>% transmute(own_row, value = "current", vN = N, vD = D),
  own %>% select(own_row, test_id) %>% separate_rows(test_id, sep = "\\+") %>%
    mutate(m = str_match(test_id, "-([0-9]+)-([0-9]+)(-dig[0-9]+)?$")) %>%
    transmute(own_row, value = "test_id", vN = as.numeric(m[, 2]), vD = as.numeric(m[, 3]))) %>%
  distinct(own_row, vN, vD, .keep_all = TRUE)
# source paper key: author letters + year (IR cube study "ngufor 2017a, Benin" -> ngufor2017; paper_id ngufor2014a ->
# ngufor2014)
paper_key <- function(x) {
  m <- str_match(tolower(x), "^([^0-9,]*?)\\s*((19|20)[0-9]{2})")
  if_else(is.na(m[, 1]), NA_character_, paste0(str_remove_all(m[, 2], "[^a-z]"), m[, 3]))
}
cand <- own %>% select(own_row, trial, population, site, pop_year, insecticide, N, D, approx_N, paper_id) %>%
  inner_join(dist %>% filter(km <= 50), by = "site", relationship = "many-to-many") %>%
  inner_join(cube %>% select(rid, c_ins = insecticide, c_year = year, c_N = N, c_D = D, study, ircube_site,
                             database),
             by = "rid") %>%
  filter(c_ins == insecticide, abs(c_year - pop_year) <= 2) %>%
  inner_join(own_values, by = "own_row", relationship = "many-to-many") %>%
  mutate(exact = c_N == vN & c_D == vD,
         same_source = coalesce(paper_key(study) == paper_key(paper_id), FALSE),
         near = (c_N == vN & abs(c_D - vD) <= 1) | (approx_N & abs(c_D / c_N - vD / vN) <= 0.015)) %>%
  filter(exact | same_source | near) %>%
  group_by(own_row, rid) %>% arrange(desc(exact), desc(near)) %>% slice(1) %>% ungroup()
# Hand decisions (own_match_decisions.csv: own_row, rid, decision, reason) decide the near matches from another source,
# override a rule where it is wrong (e.g. a common count such as 100/2 from another study and year), and add probable
# copies the rules miss (e.g. replicate rows whose pooled mortality equals a digitised value)
hand <- read_csv(file.path(NB, "own_match_decisions.csv"), show_col_types = FALSE,
                 col_types = cols(own_row = "i", rid = "i", decision = "c", reason = "c"))
added <- hand %>% anti_join(cand, by = c("own_row", "rid")) %>% select(own_row, rid) %>%
  left_join(own %>% select(own_row, trial, population, site, pop_year, insecticide, N, D, approx_N, paper_id),
            by = "own_row") %>%
  left_join(cube %>% select(rid, c_ins = insecticide, c_year = year, c_N = N, c_D = D, study, ircube_site, database),
            by = "rid") %>%
  left_join(dist, by = c("rid", "site")) %>%
  mutate(value = NA_character_, vN = NA_real_, vD = NA_real_, exact = FALSE, same_source = FALSE, near = FALSE,
         hand_only = TRUE)
matches <- bind_rows(cand %>% mutate(hand_only = FALSE), added) %>%
  left_join(hand %>% select(own_row, rid, hand_decision = decision, hand_reason = reason), by = c("own_row", "rid")) %>%
  mutate(rule = case_when(hand_only ~ "hand", exact ~ "exact counts", same_source ~ "same source paper",
                          TRUE ~ "near counts, other source"),
         decision = case_when(!is.na(hand_decision) ~ hand_decision, exact | same_source ~ "removed",
                              TRUE ~ "UNDECIDED"),
         reason = case_when(!is.na(hand_decision) ~ paste("hand:", hand_reason),
                            exact ~ "same place, year, insecticide and counts",
                            same_source ~ "same paper, place, year and insecticide", TRUE ~ "")) %>%
  select(own_row, trial, population, site, pop_year, insecticide, own_N = N, own_D = D, own_paper = paper_id,
         matched_value = value, vN, vD, rid, km, c_year, c_N, c_D, study, ircube_site, database, rule, decision,
         reason) %>%
  arrange(own_row, rid)
stopifnot(all(matches$decision %in% c("removed", "kept", "UNDECIDED")))
write_csv(matches, file.path(NB, "nearby", "own_matches.csv"))
if (any(matches$decision == "UNDECIDED")) {
  write_csv(matches %>% filter(decision == "UNDECIDED"), file.path(NB, "nearby", "undecided.csv"))
  stop("near matches without a hand decision")
}
unlink(file.path(NB, "nearby", "undecided.csv"))
removed <- unique(matches$rid[matches$decision == "removed"])
cat("own bioassays matched:", n_distinct(matches$own_row[matches$decision == "removed"]), "of", nrow(own),
    "rows; IR cube records removed:", length(removed), "\n")
records <- cube %>% filter(rid %in% dist$rid, !rid %in% removed)
write_csv(records, file.path(NB, "nearby", "records.csv"))
write_csv(dist %>% filter(rid %in% records$rid) %>% mutate(km = round(km, 2)), file.path(NB, "nearby", "distances.csv"))
cat("records within 200 km of a located site:", nrow(records), "\n")
