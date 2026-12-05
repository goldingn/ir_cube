# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# Assemble paired conventionally treated net (cITN) vs factory-treated pyrethroid-only LLIN experimental hut
# trial (EHT) data with site bioassays, in the format of joint_v2/data_dual_trials.csv and data_dual_arms.csv
# (as pbo/build/assemble_pbo.R did for PBO nets). Data assembly only: no model fitting.
#  1. read the per-source extractions (../extract/<key>_arms.csv) and ../extract/arm_patches.csv (counts the open
#     source does not print, from Nash et al. 2021 Database A2), label stations, flag trials outside the joint_v2
#     inclusion rules and the trial-level exclusions in trial_exclusions.csv;
#  2. pair each cITN arm with a pyrethroid-only LLIN arm of the same trial and species: unwashed cITNs with the
#     unwashed LLIN (main set; among several LLINs, not a positive-control arm, then the cITN's pyrethroid, then
#     the largest n); washed or field-aged cITNs with the unwashed LLIN and, where the trial has one, the washed
#     (or same-age) LLIN (washed set). Time point 72 h in both arms if both have it, else 24 h;
#  3. link comparator arms to rows already in hand (joint_v2 data_pyr.csv rows, joint_v2 dual-AI trials,
#     pbo trials);
#  4. attach site bioassays as pbo/build/assemble_pbo.R does (tiers: same paper and trial; same paper, same
#     station; another source attached to the paper; another extracted paper at the same station within 1 year;
#     the Vector Atlas file within 30 km and 1 year), one primary (pyrethroid, diagnostic dose, no synergist; then
#     species group, finer species, the comparator's pyrethroid, WHO tube, year, n);
#  5. write ../data_citn_trials.csv, ../data_citn_arms.csv, ../data_citn_washed.csv, ../data_citn_excluded.csv,
#     ../data_citn_bioassays.csv, ../sites_citn.csv.
suppressMessages(library(tidyverse))
C <- "/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/citn"
D <- "/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai"
V <- file.path(D, "joint_v2")
P <- file.path(D, "pbo")
va_csv <- "/home/nick/Dropbox/github/ir_cube/data/raw/va.new.COMBINED_20261103.csv"  # read only
n_default <- 50  # bioassay n when only % is printed: Nash 2021's default, as joint_v2
dead_from_pct <- function(pct, n) floor(pct * n / 100 + 0.5)
num <- function(x) suppressWarnings(as.numeric(x))
yr <- function(x) suppressWarnings(as.integer(str_sub(x, 1, 4)))
hav <- function(la1, lo1, la2, lo2) { r <- pi / 180; a <- sin((la2 - la1) * r / 2)^2 + cos(la1 * r) * cos(la2 * r) * sin((lo2 - lo1) * r / 2)^2; 6371 * 2 * asin(sqrt(a)) }
# species as printed before any parenthetical note (notes often name other species present at the site)
sp_main <- function(s) str_trim(str_remove(coalesce(s, ""), "\\s*(\\(| with |;).*$"))
species_group <- function(s) { s <- sp_main(s); case_when(str_detect(s, regex("funestus", ignore_case = TRUE)) ~ "funestus",
                                       str_detect(s, regex("arabiensis", ignore_case = TRUE)) ~ "arabiensis", TRUE ~ "gambiae") }
group_of <- function(s) if_else(str_detect(sp_main(s), regex("funestus", ignore_case = TRUE)), "funestus", "gambiae complex")
species_fine <- function(s) { s <- sp_main(s); case_when(
  str_detect(s, regex("funestus", ignore_case = TRUE)) ~ "funestus", str_detect(s, regex("arabiensis", ignore_case = TRUE)) ~ "arabiensis",
  str_detect(s, regex("coluzzii", ignore_case = TRUE)) ~ "coluzzii", str_detect(s, regex("s\\.s\\.|sensu stricto", ignore_case = TRUE)) ~ "gambiae s.s.",
  TRUE ~ "gambiae s.l.") }
norm_ins <- function(x) {
  x <- str_to_lower(x)
  case_when(str_detect(x, "alpha|α") ~ "alpha-cypermethrin", str_detect(x, "lambda|λ") ~ "lambda-cyhalothrin",
            str_detect(x, "deltamethrin") ~ "deltamethrin", str_detect(x, "bifenthrin") ~ "bifenthrin",
            str_detect(x, "permethrin") ~ "permethrin", str_detect(x, "etofenprox") ~ "etofenprox",
            str_detect(x, "cyfluthrin") ~ "cyfluthrin", str_detect(x, "^cypermethrin") ~ "cypermethrin", TRUE ~ x)
}
pyrethroids <- c("alpha-cypermethrin", "lambda-cyhalothrin", "deltamethrin", "permethrin", "etofenprox", "bifenthrin", "cyfluthrin", "cypermethrin")
read_dir <- function(dir, pattern) {
  files <- list.files(dir, pattern = pattern, full.names = TRUE)
  map_dfr(files, ~ read_csv(.x, col_types = cols(.default = col_character()), show_col_types = FALSE))
}
stations <- read_csv(file.path(C, "build/stations.csv"), show_col_types = FALSE)
station_of <- function(site, country) {
  out <- rep(NA_character_, length(site))
  for (i in seq_len(nrow(stations))) {
    hit <- is.na(out) & str_detect(coalesce(site, ""), regex(stations$pattern[i], ignore_case = TRUE))
    out[hit] <- stations$site_label[i]
  }
  coalesce(out, paste0(str_remove_all(word(coalesce(site, "unknown"), 1), "[^A-Za-z]"), "_", str_remove_all(coalesce(country, ""), "[^A-Za-z]")))
}
in_africa <- function(country) !str_detect(coalesce(country, ""), regex("India|Thailand|Viet", ignore_case = TRUE))

# ---- 1. arms ----
arms <- read_dir(file.path(C, "extract"), "_arms\\.csv$")
pf <- file.path(C, "extract/arm_patches.csv")
if (file.exists(pf)) {
  patches <- read_csv(pf, col_types = cols(.default = col_character()))
  for (i in seq_len(nrow(patches))) {
    p <- patches[i, ]
    j <- which(arms$key == p$key & arms$trial_id == p$trial_id & arms$net_label == p$net_label & arms$wash_status == p$wash_status)
    stopifnot(length(j) == 1)
    arms$n_total[j] <- coalesce(na_if(p$set_n_total, "NA"), arms$n_total[j])
    arms$n_dead_24h[j] <- coalesce(na_if(p$n_dead_24h, "NA"), arms$n_dead_24h[j])
    arms$n_dead_72h[j] <- coalesce(na_if(p$n_dead_72h, "NA"), arms$n_dead_72h[j])
    arms$counts_source[j] <- paste0(arms$counts_source[j], "; COUNTS FROM: ", p$counts_source)
    arms$counts_exact[j] <- p$counts_exact
    arms$notes[j] <- paste0(arms$notes[j], " | PATCH: ", p$patch_note)
  }
}
texcl <- read_csv(file.path(C, "build/trial_exclusions.csv"), show_col_types = FALSE)
elig <- function(hut, host, country) case_when(
  !in_africa(country) ~ "outside Africa",
  str_detect(coalesce(hut, ""), regex("ifakara", ignore_case = TRUE)) ~ "Ifakara huts",
  str_detect(coalesce(host, ""), regex("cow|cattle|calf", ignore_case = TRUE)) ~ "cow-baited huts",
  !str_detect(coalesce(hut, ""), regex("^(West|East) African", ignore_case = TRUE)) ~ paste0("hut design not West/East African: ", hut),
  TRUE ~ NA_character_)
arms <- arms %>%
  mutate(across(c(latitude, longitude, n_total, n_dead_24h, n_dead_72h, mort_24h_pct, mort_72h_pct), num),
         pub_year = as.integer(pub_year), counts_exact = as.logical(toupper(counts_exact)),
         site_label = station_of(site, country),
         species_group = species_group(species), species_fine = species_fine(species),
         pyrethroid = norm_ins(coalesce(na_if(pyrethroid, ""), str_extract(insecticides, regex("[A-Za-zα-]*(methrin|thrin)", ignore_case = TRUE)))),
         age = case_when(is.na(wash_status) ~ "wash status not stated", wash_status == "unwashed" ~ "unwashed", TRUE ~ paste(wash_status, n_washes_or_months)),
         trial_year = coalesce(yr(trial_start), yr(trial_end)),
         arm_id = paste(key, trial_id, species, net_label, wash_status, n_washes_or_months, sep = " | ")) %>%
  left_join(texcl %>% rename(trial_excl = reason), by = c("key", "trial_id")) %>%
  mutate(exclude_reason = coalesce(trial_excl, elig(hut_design, host, country))) %>% select(-trial_excl)
stopifnot(!any(duplicated(arms$arm_id)))
fill <- stations %>% select(site_label, s_lat = latitude, s_lon = longitude)
arms <- arms %>% left_join(fill, by = "site_label") %>%
  group_by(site_label) %>% mutate(p_lat = first(na.omit(latitude)), p_lon = first(na.omit(longitude))) %>% ungroup() %>%
  mutate(lat = coalesce(latitude, p_lat, s_lat), lon = coalesce(longitude, p_lon, s_lon)) %>% select(-p_lat, -p_lon, -s_lat, -s_lon)

# ---- 2. pairs ----
citn <- arms %>% filter(net_class == "cITN")
llin <- arms %>% filter(net_class == "pyrethroid-only") %>% mutate(llin_row = row_number())
llin_cand <- function(k, tr, sp, sg) {
  cand <- llin %>% filter(key == .env$k, trial_id == .env$tr, species == .env$sp)
  if (nrow(cand) == 0) cand <- llin %>% filter(key == .env$k, trial_id == .env$tr, species_group == .env$sg)
  cand
}
order_llin <- function(c, pyr_citn) c %>%
  mutate(o0 = str_detect(net_label, regex("positive", ignore_case = TRUE)), o1 = coalesce(pyrethroid, "") != coalesce(pyr_citn, ""),
         o2 = -coalesce(n_total, 0)) %>% arrange(o0, o1, o2)
# unwashed LLIN comparator (for every cITN arm) and, for washed / aged cITNs, the washed or same-age LLIN
pick_llin <- function(k, tr, sp, sg, ag, ws, pyr_citn) {
  cand <- llin_cand(k, tr, sp, sg)
  u <- order_llin(cand %>% filter(age == "unwashed"), pyr_citn)
  w <- if (ag == "unwashed") cand[0, ] else {
    same <- cand %>% filter(age == ag)
    if (nrow(same) == 0) same <- cand %>% filter(wash_status == ws)
    # among washed LLIN arms, the 20-wash arm first (the WHO phase II comparison for a cITN washed to exhaustion)
    order_llin(same, pyr_citn) %>% arrange(!str_detect(coalesce(n_washes_or_months, ""), "^20 wash"))
  }
  tibble(llin_row = if (nrow(u)) u$llin_row[1] else NA_integer_,
         llinw_row = if (nrow(w)) w$llin_row[1] else NA_integer_,
         alternatives = if (nrow(u) > 1) paste0("other unwashed LLIN arm(s): ", paste(u$net_label[-1], collapse = "; ")) else NA_character_)
}
pairs <- citn %>% mutate(pk = pmap(list(key, trial_id, species, species_group, age, wash_status, pyrethroid), pick_llin)) %>% unnest(pk)
lsel <- function(prefix) llin %>% select(llin_row, arm_id, net_label, net_product, pyrethroid, insecticides, wash_status, n_washes_or_months,
                                        n_total, n_dead_24h, n_dead_72h, counts_source, counts_exact, notes) %>%
  rename_with(~ paste0(prefix, .x), -llin_row)
pairs <- pairs %>% left_join(lsel("pyr_"), by = "llin_row") %>%
  left_join(lsel("pyrw_") %>% rename(llinw_row = llin_row), by = "llinw_row")
tp_of <- function(a72, a24, b72, b24) case_when(!is.na(a72) & !is.na(b72) ~ 72, !is.na(a24) & !is.na(b24) ~ 24, TRUE ~ NA_real_)
pairs <- pairs %>%
  mutate(tp = tp_of(pyr_n_dead_72h, pyr_n_dead_24h, n_dead_72h, n_dead_24h),
         n1 = pyr_n_total, d1 = if_else(tp == 72, pyr_n_dead_72h, pyr_n_dead_24h),
         n2 = n_total, d2 = if_else(tp == 72, n_dead_72h, n_dead_24h),
         tpw = tp_of(pyrw_n_dead_72h, pyrw_n_dead_24h, n_dead_72h, n_dead_24h),
         n1w = pyrw_n_total, d1w = if_else(tpw == 72, pyrw_n_dead_72h, pyrw_n_dead_24h),
         has_counts = !is.na(n1) & !is.na(d1) & !is.na(n2) & !is.na(d2) & coalesce(n1, 0) > 0 & coalesce(n2, 0) > 0,
         pyrethroid_differs = !is.na(llin_row) & coalesce(pyrethroid, "") != coalesce(pyr_pyrethroid, ""))

# ---- 3. overlaps with rows already in hand ----
dpyr <- read_csv(file.path(V, "data_pyr.csv"), show_col_types = FALSE)
pyr_rows_of <- function(site, n, d24, d72) {
  r <- dpyr %>% filter(site_label == .env$site, N_h == .env$n, (hut_timepoint_h == 24 & D_h %in% na.omit(d24)) | (hut_timepoint_h == 72 & D_h %in% na.omit(d72)))
  tibble(pyr_i = if (nrow(r)) paste(r$i, collapse = ";") else NA_character_,
         pyr_i_bioassays = if (nrow(r)) paste0(r$i, ": ", r$bioassay, " ", r$D_b, "/", r$N_b, collapse = " || ") else NA_character_)
}
ddual <- read_csv(file.path(V, "data_dual_trials.csv"), show_col_types = FALSE)
dual_of <- function(site, n, d24, d72) {
  r <- ddual %>% filter(site_label == .env$site, n1 == .env$n, (coalesce(pyr_tp, 24) == 24 & d1 %in% na.omit(d24)) | (coalesce(pyr_tp, 24) == 72 & d1 %in% na.omit(d72)))
  tibble(dual_j = if (nrow(r)) paste(r$j, collapse = ";") else NA_character_)
}
dpbo <- read_csv(file.path(P, "data_pbo_trials.csv"), show_col_types = FALSE)
pbo_of <- function(site, n, d24, d72) {
  r <- dpbo %>% filter(site_label == .env$site, n1 == .env$n, d1 %in% c(na.omit(d24), na.omit(d72)))
  tibble(pbo_j = if (nrow(r)) paste(r$j, collapse = ";") else NA_character_)
}
pairs <- pairs %>% mutate(o1 = pmap(list(site_label, n1, pyr_n_dead_24h, pyr_n_dead_72h), pyr_rows_of),
                          o2 = pmap(list(site_label, n1, pyr_n_dead_24h, pyr_n_dead_72h), dual_of),
                          o3 = pmap(list(site_label, n1, pyr_n_dead_24h, pyr_n_dead_72h), pbo_of)) %>% unnest(c(o1, o2, o3))
pick_link <- function(pyr_i, pyrethroid) {
  if (is.na(pyr_i)) return(NA_integer_)
  ii <- as.integer(str_split(pyr_i, ";")[[1]])
  if (!length(ii)) return(NA_integer_)
  ins <- coalesce(norm_ins(str_extract(dpyr$bioassay[ii], "[a-z-]*(methrin|thrin)")), "")
  ii[order(ins != coalesce(pyrethroid, ""), ins != "permethrin", ii)][1]
}
pairs <- pairs %>% mutate(link = map2_int(pyr_i, pyr_pyrethroid, pick_link))

# ---- 4. bioassays ----
own_keys <- unique(arms$key)
other_dirs <- c(file.path(V, "extract"), file.path(D, "va/extract"), file.path(P, "extract"))
arms_other <- map_dfr(other_dirs, ~ read_dir(.x, "_arms\\.csv$")) %>% filter(!key %in% own_keys) %>%
  transmute(key, trial_id, doi, trial_year = coalesce(yr(trial_start), yr(trial_end)), site_label = station_of(site, country)) %>%
  distinct(key, trial_id, .keep_all = TRUE)
arm_sites <- bind_rows(arms %>% distinct(key, trial_id, site_label, trial_year, doi), arms_other)
bp <- file.path(C, "extract/bioassay_patches.csv")
bio_raw <- bind_rows(
  read_dir(file.path(C, "extract"), "_bioassays\\.csv$") %>% mutate(origin = "paper"),
  if (file.exists(bp)) read_csv(bp, col_types = cols(.default = col_character())) %>% mutate(origin = "other source") else NULL,
  map_dfr(other_dirs, ~ read_dir(.x, "_bioassays\\.csv$")) %>% filter(!key %in% own_keys) %>% distinct() %>% mutate(origin = "paper"),
  bind_rows(read_csv(file.path(D, "va/extract/bioassay_patches.csv"), col_types = cols(.default = col_character())),
            read_csv(file.path(P, "extract/bioassay_patches.csv"), col_types = cols(.default = col_character()))) %>%
    filter(!key %in% own_keys) %>% mutate(origin = "other source"))
key_site <- arm_sites %>% group_by(key) %>% summarise(k_site = first(site_label), k_year = suppressWarnings(min(trial_year, na.rm = TRUE)), .groups = "drop") %>%
  mutate(k_year = suppressWarnings(as.integer(if_else(is.finite(k_year), k_year, NA_real_))))
bio_lit <- bio_raw %>%
  mutate(across(c(latitude, longitude, dose_multiplier, n_tested, n_dead, pct_mortality), num)) %>%
  left_join(arm_sites %>% distinct(key, trial_id, .keep_all = TRUE) %>% select(key, trial_id, t_site = site_label, t_year = trial_year), by = c("key", "trial_id")) %>%
  left_join(key_site, by = "key") %>%
  mutate(b_site = coalesce(t_site, k_site, station_of(site, NA)),
         year = coalesce(yr(collect_start), yr(collect_end), t_year, k_year),
         source = paste0(if_else(origin == "paper", "paper ", "other source for "), key, ": ", counts_source)) %>%
  select(-t_site, -k_site, -t_year, -k_year)
set_dois <- str_to_lower(unique(na.omit(arm_sites$doi)))
va <- read_csv(va_csv, guess_max = 20000, show_col_types = FALSE) %>% mutate(va_row = row_number())
bio_va <- va %>% filter(!is.na(test_protocol), str_detect(coalesce(insecticide_class, ""), "pyrethroid"),
                        !str_to_lower(str_remove_all(str_remove(coalesce(citation_doi, ""), "^https?://(dx\\.)?doi.org/"), "\\s")) %in% set_dois) %>%
  transmute(key = paste0("VA source ", source_id), trial_id = NA_character_, site, latitude = num(latitude_1), longitude = num(longitude_1),
            collect_start = paste0(year_start, if_else(is.na(month_start), "", sprintf("-%02d", as.integer(month_start)))),
            collect_end = paste0(year_end, if_else(is.na(month_end), "", sprintf("-%02d", as.integer(month_end)))),
            species, stage_generation = as.character(generation), test = if_else(str_detect(test_protocol, "cdc"), "CDC bottle", "WHO tube"),
            insecticide = insecticide_tested,
            concentration = coalesce(if_else(is.na(concentration_percent), NA_character_, paste0(concentration_percent, "%")),
                                     if_else(is.na(concentration_micrograms), NA_character_, paste0(concentration_micrograms, " ug"))),
            dose_multiplier = coalesce(num(intensity_multiplier), 1), synergist = as.character(synergist_tested),
            n_tested = num(mosquitoes_tested_n), n_dead = coalesce(num(mosquitoes_dead_n), round(num(mosquitoes_tested_n) * num(percent_mortality) / 100)),
            pct_mortality = num(percent_mortality), mortality_time_h = NA_character_,
            counts_source = paste0("VA row ", va_row), counts_exact = as.character(!is.na(mosquitoes_dead_n)),
            notes = paste0("VA source ", source_id, " (doi ", citation_doi, ", ", publication_year, ")",
                           if_else(is.na(mosquitoes_dead_n) & !is.na(percent_mortality) & !is.na(mosquitoes_tested_n), "; n_dead derived from % x n", "")),
            origin = "VA", b_site = NA_character_, year = coalesce(as.integer(year_start), as.integer(year_end)), source = paste0("VA row ", va_row))
bio_all <- bind_rows(bio_lit, bio_va) %>%
  mutate(bio_id = row_number(), insecticide_norm = norm_ins(insecticide), is_pyrethroid = insecticide_norm %in% pyrethroids,
         no_synergist = is.na(synergist) | str_to_lower(synergist) %in% c("", "none", "no", "na"),
         pct = coalesce(100 * n_dead / n_tested, pct_mortality),
         species_group = species_group(coalesce(species, "")), species_fine = species_fine(coalesce(species, "")))
cand_for <- function(k, tr, site, lat, lon, ty) {
  own <- bio_all %>% filter(origin != "VA", key == .env$k) %>%
    mutate(same_trial = is.na(trial_id) | trial_id == tr | str_detect(trial_id, fixed(tr)) | str_detect(trial_id, regex("all|both", ignore_case = TRUE)),
           tier = case_when(origin == "paper" & same_trial ~ 1L, origin == "paper" ~ 2L, TRUE ~ 3L)) %>%
    filter(tier != 2L | b_site == .env$site) %>% select(-same_trial)
  near <- if (is.na(ty)) own[0, ] else bio_all %>% filter(origin != "VA", key != .env$k, b_site == .env$site, !is.na(year), abs(year - .env$ty) <= 1) %>% mutate(tier = 4L)
  vas <- if (is.na(lat) || is.na(lon) || is.na(ty)) own[0, ] else bio_all %>% filter(origin == "VA", !is.na(latitude), !is.na(year)) %>%
    mutate(km = hav(lat, lon, latitude, longitude)) %>% filter(km <= 30, abs(year - ty) <= 1) %>% mutate(tier = 5L)
  bind_rows(own, near, vas) %>% mutate(dyear = abs(year - ty))
}
pick_bio <- function(cands, sg, sf, pyrethroid) {
  c1 <- cands %>% filter(is_pyrethroid, no_synergist, coalesce(dose_multiplier, 1) == 1, !is.na(pct))
  if (nrow(c1) == 0) return(NA_integer_)
  c1 %>% mutate(o_sp = species_group != sg, o_fine = species_fine != sf, o_ins = insecticide_norm != coalesce(pyrethroid, ""),
                o_test = test != "WHO tube", o_year = coalesce(dyear, 99), o_n = -coalesce(n_tested, 0)) %>%
    arrange(tier, o_sp, o_fine, o_ins, o_test, o_year, o_n) %>% slice(1) %>% pull(bio_id)
}

# ---- 5. trials, arms, washed, excluded ----
pairs <- pairs %>% mutate(status = case_when(
  !is.na(exclude_reason) ~ paste0("excluded: ", exclude_reason),
  is.na(llin_row) ~ "excluded: no unwashed pyrethroid-only LLIN arm in this trial",
  !has_counts ~ "excluded: no counts (n and dead) in both arms in any open source",
  age == "unwashed" ~ "main",
  TRUE ~ "washed/aged"))
main <- pairs %>% filter(status == "main") %>% arrange(key, trial_id, species, pyr_arm_id) %>%
  mutate(j = match(pyr_arm_id, unique(pyr_arm_id)), k = row_number(), comparison_id = sprintf("T%03d", k))
# trial rows: every comparator of the main set, and of the washed set (so washed cITNs have a j too)
tri_src <- bind_rows(main, pairs %>% filter(status == "washed/aged", !pyr_arm_id %in% main$pyr_arm_id)) %>%
  group_by(pyr_arm_id) %>% slice(1) %>% ungroup() %>%
  mutate(in_main = pyr_arm_id %in% main$pyr_arm_id) %>% arrange(!in_main, key, trial_id, species) %>%
  mutate(j = row_number())
main <- main %>% select(-j) %>% left_join(tri_src %>% select(pyr_arm_id, j), by = "pyr_arm_id")
tri <- tri_src %>%
  mutate(cands = pmap(list(key, trial_id, site_label, lat, lon, trial_year), cand_for),
         bio_id = pmap_int(list(cands, species_group, species_fine, pyr_pyrethroid), pick_bio))
citn_of_j <- bind_rows(main, pairs %>% filter(status == "washed/aged")) %>%
  left_join(tri_src %>% select(pyr_arm_id, jj = j), by = "pyr_arm_id") %>% group_by(jj) %>%
  summarise(citn_products = paste(unique(net_product), collapse = "; "), citn_pyrethroids = paste(unique(pyrethroid), collapse = "; "),
            citn_ages = paste(unique(age), collapse = "; "), .groups = "drop") %>% rename(j = jj)
bcols <- function(id, prefix) bio_all %>% filter(bio_id %in% id) %>%
  transmute(bio_id, test, insecticide = insecticide_norm, concentration, synergist, species, n = n_tested, dead = n_dead, pct = round(pct, 1),
            year, source, origin, src_key = key, counts_exact, latitude, longitude) %>% rename_with(~ paste0(prefix, .x), -bio_id)
tri <- tri %>% left_join(bcols(tri$bio_id, "b_"), by = "bio_id") %>% left_join(citn_of_j, by = "j") %>%
  mutate(b_km = round(hav(lat, lon, b_latitude, b_longitude), 1),
         b_source_type = case_when(is.na(bio_id) ~ NA_character_, b_origin == "paper" & b_src_key == key ~ "paper (same study)",
                                   b_origin == "VA" ~ "VA", TRUE ~ "other published source"),
         any_bio_citn_pyrethroid = map2_lgl(cands, citn_pyrethroids, function(c, pp) any(c$is_pyrethroid & c$no_synergist & c$insecticide_norm %in% str_split(pp, "; ")[[1]])),
         n_site_bioassays = map_int(cands, ~ sum(.x$is_pyrethroid & !is.na(.x$pct))))
all_bio <- tri %>% select(j, key, trial_id, cands, bio_id) %>%
  mutate(cands = map(cands, ~ .x %>% filter(is_pyrethroid, !is.na(pct)) %>%
                       transmute(cand_bio_id = bio_id, tier, origin, b_key = key, b_trial_id = trial_id, test, insecticide = insecticide_norm, concentration,
                                 dose_multiplier, synergist, species, stage_generation, n_tested, n_dead, pct, year, dyear, source, counts_exact, notes))) %>%
  unnest(cands) %>% mutate(primary = cand_bio_id == coalesce(bio_id, -1L), pct = round(pct, 1)) %>% select(-bio_id)

sites_v2 <- read_csv(file.path(P, "sites_pbo.csv"), show_col_types = FALSE)
new_sites <- setdiff(unique(tri$site_label), sites_v2$site_label)
sites <- bind_rows(sites_v2 %>% select(site_label, site) %>% mutate(in_pbo_or_joint_v2 = TRUE),
                   tibble(site_label = new_sites, site = max(sites_v2$site) + seq_along(new_sites), in_pbo_or_joint_v2 = FALSE)) %>%
  mutate(in_citn = site_label %in% tri$site_label)

dual_b <- ddual %>% transmute(dual_link = j, d_b_test = b_test, d_b_insecticide = norm_ins(b_insecticide), d_b_species = b_species, d_b_n = b_n,
                              d_b_dead = b_dead, d_b_pct = b_pct, d_b_year = b_year, d_b_source = b_source, d_b_source_detail = b_source_detail,
                              d_b_km = b_km, d_b_key = b_key, d_b_note = b_note, d_has_b = b_ok | link > 0)
trials <- tri %>% mutate(dual_link = as.integer(str_extract(dual_j, "^[0-9]+"))) %>% left_join(dual_b, by = "dual_link") %>%
  mutate(take_dual = coalesce(d_has_b, FALSE) & is.na(link),
         b_test = if_else(take_dual, d_b_test, b_test), b_insecticide = if_else(take_dual, d_b_insecticide, b_insecticide),
         b_species = if_else(take_dual, d_b_species, b_species), b_n = if_else(take_dual, d_b_n, b_n), b_dead = if_else(take_dual, d_b_dead, b_dead),
         b_pct = if_else(take_dual, d_b_pct, b_pct), b_year = if_else(take_dual, as.numeric(d_b_year), as.numeric(b_year)),
         b_source_type = if_else(take_dual, d_b_source, b_source_type), b_source = if_else(take_dual, d_b_source_detail, b_source),
         b_km = if_else(take_dual, d_b_km, b_km),
         source = case_when(str_detect(coalesce(pyr_counts_source, ""), "Nash 2021 Database A2") ~ "Nash 2021 Database A2", TRUE ~ "published"),
         counts = case_when(str_detect(coalesce(pyr_counts_source, ""), "Nash 2021 Database A2") ~ "Nash A2 counts (paper not open)",
                            !coalesce(pyr_counts_exact, FALSE) ~ "published, derived", TRUE ~ "published"),
         linked = !is.na(link) | take_dual,
         b_ok = !is.na(b_pct) & !linked & group_of(b_species) == group_of(species),
         b_n_default = b_ok & is.na(b_n),
         N_b = if_else(b_ok, coalesce(b_n, n_default), NA_real_),
         D_b = if_else(b_ok, coalesce(b_dead, dead_from_pct(b_pct, n_default)), NA_real_),
         b_note = case_when(!is.na(link) ~ paste0("bioassay = joint_v2 data_pyr row i ", link, " (linked; comparator arm is that row): ",
                                                  dpyr$bioassay[coalesce(link, 1L)], " ", dpyr$D_b[coalesce(link, 1L)], "/", dpyr$N_b[coalesce(link, 1L)]),
                            take_dual ~ paste0("bioassay = joint_v2 dual-AI trial j ", dual_link, "'s (linked; comparator arm is that trial's): ", coalesce(d_b_note, "")),
                            !is.na(b_pct) & !b_ok ~ paste0("bioassay species (", b_species, ") not the hut arm's: not used"),
                            b_n_default ~ paste0("n not printed: n = ", n_default, " (Nash default), dead from ", b_pct, "%"),
                            b_ok ~ "", TRUE ~ "no site bioassay"),
         b_key = case_when(take_dual ~ d_b_key, b_ok ~ paste(site_label, b_test, b_insecticide, b_species, N_b, D_b, b_pct, b_year), TRUE ~ NA_character_),
         b_matches_pyr = if_else(is.na(b_insecticide), NA, b_insecticide == pyr_pyrethroid),
         b_matches_citn = if_else(is.na(b_insecticide), NA, map2_lgl(b_insecticide, citn_pyrethroids, ~ .x %in% str_split(.y, "; ")[[1]])))
lat_idx <- trials %>% filter(!linked) %>% mutate(g = if_else(is.na(b_key), paste("own", j), b_key)) %>% mutate(wi = match(g, unique(g))) %>% select(j, wi)
trials <- trials %>% left_join(lat_idx, by = "j") %>% mutate(wi = coalesce(wi, 0L), link = coalesce(link, 0L)) %>%
  left_join(sites %>% select(site_label, site_idx = site), by = "site_label")
flag_text <- function(...) { x <- c(...); x <- x[!is.na(x) & x != ""]; if (length(x)) paste(x, collapse = "; ") else NA_character_ }
trials <- trials %>% rowwise() %>% mutate(flags = flag_text(
  if (!in_main) "comparator of washed / aged cITN arms only (no unwashed cITN in this trial)" else NA,
  if (str_detect(citn_pyrethroids, fixed(coalesce(pyr_pyrethroid, "@")), negate = TRUE)) paste0("cITN pyrethroid (", citn_pyrethroids, ") differs from the LLIN's (", pyr_pyrethroid, ")") else NA,
  if (!is.na(b_pct) && isFALSE(b_matches_pyr)) paste0("bioassay insecticide (", b_insecticide, ") is not the LLIN's pyrethroid (", pyr_pyrethroid, ")") else NA,
  if (!is.na(b_pct) && isFALSE(b_matches_citn)) paste0("bioassay insecticide (", b_insecticide, ") is not the cITN's pyrethroid (", citn_pyrethroids, ")") else NA,
  if (b_n_default) "bioassay n not printed (n = 50 default)" else NA,
  if (!isTRUE(pyr_counts_exact)) "comparator dead count derived" else NA,
  if (!is.na(dual_j)) paste0("comparator arm = joint_v2 dual-AI trial j ", dual_j) else NA,
  if (!is.na(pbo_j)) paste0("comparator arm = pbo trial j ", pbo_j) else NA,
  if (!is.na(pyr_i)) paste0("comparator arm = joint_v2 data_pyr row i ", pyr_i) else NA,
  if (str_detect(coalesce(pyr_notes, ""), "SOURCE CONFLICT")) "source conflict noted for the comparator arm (see extract notes)" else NA)) %>% ungroup()

out_trials <- trials %>% arrange(j) %>% transmute(
  j, source, key, trial_id, counts, site_label, species_group = group_of(species), n1, d1, pyr_tp = tp, pyr_product = pyr_net_product, link, dual_link,
  b_test, b_insecticide, b_species, b_n, b_dead, b_pct, b_year, b_source = b_source_type, b_source_detail = b_source, b_km, b_ok, b_n_default,
  N_b, D_b, b_note, b_key, wi, site = site_idx,
  # added columns
  in_main, pyr_pyrethroid, citn_products, citn_pyrethroids, citn_ages, b_matches_pyr, b_matches_citn, any_bio_citn_pyrethroid, n_site_bioassays,
  pyr_i, pyr_i_bioassays, dual_j, pbo_j, species, country, site_name = site, hut_design, host, trial_start, trial_end, latitude = lat, longitude = lon,
  pyr_net_label, pyr_insecticides, d1_24h = pyr_n_dead_24h, d1_72h = pyr_n_dead_72h, pyr_counts_exact, pyr_counts_source, flags)
out_arms <- main %>% arrange(k) %>% transmute(k, j,
  source = case_when(str_detect(coalesce(counts_source, ""), "Nash 2021 Database A2") ~ "Nash 2021 Database A2", TRUE ~ "published"),
  comparison_id, key, trial_id,
  counts = case_when(str_detect(coalesce(counts_source, ""), "Nash 2021 Database A2") ~ "Nash A2 counts (paper not open)",
                     !coalesce(counts_exact, FALSE) ~ "published, derived", TRUE ~ "published"),
  site_label, n1, d1, pyr_tp = tp, n2, d2, citn_tp = tp, citn_product = net_product, pyr_product = pyr_net_product,
  # added columns
  citn_pyrethroid = pyrethroid, pyr_pyrethroid, pyrethroid_differs, citn_insecticides = insecticides, citn_treatment = treatment, species,
  d2_24h = n_dead_24h, d2_72h = n_dead_72h, d1_24h = pyr_n_dead_24h, d1_72h = pyr_n_dead_72h, citn_counts_exact = counts_exact,
  citn_counts_source = counts_source, alternatives, citn_notes = notes)
washed <- pairs %>% filter(status == "washed/aged") %>% left_join(tri_src %>% select(pyr_arm_id, j), by = "pyr_arm_id") %>%
  arrange(j, key, trial_id, species, age) %>%
  transmute(w = row_number(), j, key, trial_id, site_label, species, citn_product = net_product, citn_pyrethroid = pyrethroid,
            citn_wash_status = wash_status, citn_washes_or_age = n_washes_or_months, citn_treatment = treatment,
            n2, d2, citn_tp = tp, d2_24h = n_dead_24h, d2_72h = n_dead_72h,
            pyr_product = pyr_net_product, pyr_pyrethroid, n1, d1, pyr_tp = tp, d1_24h = pyr_n_dead_24h, d1_72h = pyr_n_dead_72h,
            pyrw_product = pyrw_net_product, pyrw_wash_status = pyrw_wash_status, pyrw_washes_or_age = pyrw_n_washes_or_months,
            n1w, d1w, pyrw_tp = tpw, pyrethroid_differs, pyr_i, dual_j, pbo_j,
            citn_counts_exact = counts_exact, pyr_counts_exact, citn_counts_source = counts_source, pyr_counts_source, hut_design, host)
excl <- pairs %>% filter(!status %in% c("main", "washed/aged")) %>%
  transmute(key, trial_id, site_label, country, species, citn_product = net_product, wash_status, n_washes_or_months, pyr_product = pyr_net_product,
            n1, d1, n2, d2, tp, reason = str_remove(status, "^excluded: "), hut_design, host)
se <- file.path(C, "build/study_exclusions.csv")
excl <- bind_rows(excl %>% mutate(level = "arm", .before = 1),
                  if (file.exists(se)) read_csv(se, show_col_types = FALSE) %>% mutate(level = "study", .before = 1) else NULL)

write_csv(out_trials, file.path(C, "data_citn_trials.csv"))
write_csv(out_arms, file.path(C, "data_citn_arms.csv"))
write_csv(washed, file.path(C, "data_citn_washed.csv"))
write_csv(excl, file.path(C, "data_citn_excluded.csv"))
write_csv(all_bio, file.path(C, "data_citn_bioassays.csv"))
write_csv(sites %>% filter(in_citn | in_pbo_or_joint_v2), file.path(C, "sites_citn.csv"))
cat("cITN arms extracted:", nrow(citn), " pairs:", nrow(pairs), "\n"); print(count(pairs, status), n = 50)
cat("main: trials", n_distinct(main$j), " cITN arms", nrow(main), " washed/aged cITN arms", nrow(washed), " trial rows", nrow(out_trials), "\n")
cat("trials with a usable bioassay (b_ok):", sum(trials$b_ok), " linked (data_pyr or dual-AI):", sum(trials$linked), "\n")
