# share_v1: hut design of every trial of the hut data (HUT_DATA: data_v6 by default; bioassay_audit/data_v7 has every data_v6
# trial plus pbo_alou2026_Lupiro) (West African, East African, Ifakara, other). First the designs the papers state, decided
# by Nick on 4 Dec 2026 (bioassay_audit/fulltext_decisions/hut_design.csv, with quote and location); otherwise from the
# extractions:
#   Nash trials: Nash et al. 2021 database A1, column Hut (churcher_check/data/nash2021_databaseA1_bioassay_eht.csv).
#   dual_w trials: the trial's source papers (time_points/time_points_primary.csv) -> va/dual_ai_eht_arms.csv hut_design
#     (at the trial's site where a paper has more than one design); "not stated" is ignored when a co-paper states it.
#   pbo_<key>_* and <key>_* trials: pbo/data_pbo_trials.csv, citn/data_citn_trials.csv, va/dual_ai_eht_arms.csv by key.
# A trial is assigned only when its sources give one design. Unassigned trials keep hut_design NA; station gives the
# design of the other trials at the same site (for information only, never used as the assignment).
# Writes results/hut_design_trials.csv.
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
suppressMessages(library(tidyverse))
D <- HUT; SV <- file.path(D, "share_v1")
trials <- read_csv(file.path(HUT_DATA, "trials.csv"), show_col_types = FALSE)
fixed <- read_csv(file.path(D, "bioassay_audit/fulltext_decisions/hut_design.csv"), show_col_types = FALSE)
simplify <- function(x) case_when(str_detect(x, "^West African") ~ "West African", str_detect(x, "^East African") ~ "East African",
                                  str_detect(x, "Ifakara") ~ "Ifakara", str_detect(x, "^not stated") | is.na(x) ~ NA_character_,
                                  TRUE ~ "other")
nash <- read_csv(file.path(HUT_CHECKS, "churcher_check/data/nash2021_databaseA1_bioassay_eht.csv"),
                 show_col_types = FALSE) %>%
  distinct(Trial_code, Hut) %>% mutate(trial = paste("Nash trial", Trial_code),
                                       design = recode(Hut, East = "East African", West = "West African"))
va <- read_csv(file.path(HUT_OUT, "va/dual_ai_eht_arms.csv"), show_col_types = FALSE) %>%
  distinct(key, site, hut_design) %>% mutate(design = simplify(hut_design), src = "va/dual_ai_eht_arms.csv")
keyed <- bind_rows(
  va %>% select(key, design, hut_design, src),
  read_csv(file.path(HUT_OUT, "pbo/data_pbo_trials.csv"), col_types = cols(.default = "c")) %>% distinct(key, hut_design) %>%
    mutate(design = simplify(hut_design), src = "pbo/data_pbo_trials.csv"),
  read_csv(file.path(HUT_OUT, "citn/data_citn_trials.csv"), col_types = cols(.default = "c")) %>% distinct(key, hut_design) %>%
    mutate(design = simplify(hut_design), src = "citn/data_citn_trials.csv"))
papers <- read_csv(file.path(D, "time_points/time_points_primary.csv"), show_col_types = FALSE) %>%
  filter(str_detect(trial, "^dual_w")) %>% distinct(trial, key = paper)
# papers with more than one design: the design at the trial's site (va site text)
site_pick <- tribble(~trial, ~key, ~site_pattern,
                     "dual_w22", "kibondo2022", "Lupiro", "dual_w23", "kibondo2022", "Lupiro",
                     "dual_w24", "lissenden2025", "Tiassale", "dual_w25", "lissenden2025", "Misungwi")
one <- function(tr) {
  f <- fixed %>% filter(trial == tr)
  if (nrow(f)) return(tibble(design = f$hut_design, basis = paste0(f$location, " (Nick 4 Dec 2026)")))
  if (str_detect(tr, "^Nash trial")) {
    x <- nash %>% filter(trial == tr)
    return(tibble(design = unique(x$design), basis = "Nash 2021 database A1, Hut"))
  }
  keys <- if (str_detect(tr, "^dual_w")) papers$key[papers$trial == tr] else
    if (str_detect(tr, "^pbo_")) str_split_i(tr, "_", 2) else str_split_i(tr, "_", 1)
  if (!length(keys)) return(tibble(design = NA_character_, basis = "no source paper (Churcher 2024 unpublished row)"))
  sp <- site_pick %>% filter(trial == tr)
  x <- if (nrow(sp)) va %>% filter(key == sp$key, str_detect(site, sp$site_pattern)) %>% mutate(src = paste0("va (site ", sp$site_pattern, ")")) else
    keyed %>% filter(key %in% keys)
  d <- unique(na.omit(x$design))
  if (length(d) == 1) tibble(design = d, basis = paste(unique(paste0(x$src[!is.na(x$design)], ": ", keys[1])), collapse = "; ")) else
    tibble(design = NA_character_, basis = if (length(d) == 0) paste("no hut design recorded for", paste(keys, collapse = "/")) else
      paste("conflicting:", paste(d, collapse = " / ")))
}
out <- trials %>% select(trial, site) %>% mutate(r = map(trial, one)) %>% unnest(r)
station <- out %>% filter(!is.na(design)) %>% group_by(site) %>% summarise(station = paste(sort(unique(design)), collapse = "/"))
out <- out %>% left_join(station, by = "site") %>% rename(hut_design = design)
write_csv(out, file.path(SV_OUT, "results", "hut_design_trials.csv"))
print(count(out, hut_design))
print(out %>% filter(is.na(hut_design)), n = 40, width = 200)
