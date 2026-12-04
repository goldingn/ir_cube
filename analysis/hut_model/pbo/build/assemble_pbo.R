# Assemble paired PBO-net vs pyrethroid-only experimental hut trial (EHT) data with site bioassays, in the
# format of joint_v2/data_dual_trials.csv and data_dual_arms.csv. Data assembly only: no model fitting.
#  1. read the per-paper extractions (../extract/<key>_arms.csv), apply ../extract/arm_patches.csv (dead counts
#     the open source does not print, from Churcher et al. 2024's PBO sheet), label stations, flag trials
#     outside the joint_v2 inclusion rules and the trial-level exclusions in trial_exclusions.csv;
#  2. pair each PBO arm with the pyrethroid-only arm of the same trial, species and wash status / field age
#     (not a positive-control arm if another exists; then the same product family, e.g. PermaNet 3.0 with
#     PermaNet 2.0; then the same pyrethroid); time point 72 h in both arms if both have it, else 24 h;
#  3. match pairs to Churcher et al. 2024's PBO sheet (../extract/churcher2024pbo_rows.csv);
#  4. link comparator arms to rows already in hand (joint_v2 data_pyr.csv rows, joint_v2 dual-AI trials);
#  5. attach site bioassays as va/assemble.R does (same paper and trial; same paper, same station; another
#     source attached to the paper; another extracted paper at the same station within 1 year; the Vector
#     Atlas file within 30 km and 1 year), pick one primary (pyrethroid, diagnostic dose, no synergist; then
#     species group, finer species, the comparator's pyrethroid, WHO tube, year, n) and, separately, the
#     matching PBO-synergist bioassay;
#  6. write ../data_pbo_trials.csv, ../data_pbo_arms.csv, ../data_pbo_washed.csv, ../data_pbo_excluded.csv,
#     ../data_pbo_bioassays.csv, ../data_pbo_churcher_sheet_map.csv, ../sites_pbo.csv.
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
suppressMessages(library(tidyverse))
P <- file.path(HUT, "pbo")
D <- HUT
V <- file.path(D, "joint_v2")
va_csv <- "data/raw/va.new.COMBINED_20261103.csv"  # read only
n_default <- 50  # bioassay n when only % is printed: Nash 2021's default, as joint_v2
dead_from_pct <- function(pct, n) floor(pct * n / 100 + 0.5)
num <- function(x) suppressWarnings(as.numeric(x))
yr <- function(x) suppressWarnings(as.integer(str_sub(x, 1, 4)))
hav <- function(la1, lo1, la2, lo2) { r <- pi / 180; a <- sin((la2 - la1) * r / 2)^2 + cos(la1 * r) * cos(la2 * r) * sin((lo2 - lo1) * r / 2)^2; 6371 * 2 * asin(sqrt(a)) }
species_group <- function(s) case_when(str_detect(s, regex("funestus", ignore_case = TRUE)) ~ "funestus",
                                       str_detect(s, regex("arabiensis", ignore_case = TRUE)) ~ "arabiensis", TRUE ~ "gambiae")
# joint_v2's bioassay species check (build_data.R group_of): An. funestus vs the An. gambiae complex
group_of <- function(s) if_else(str_detect(coalesce(s, ""), regex("funestus", ignore_case = TRUE)), "funestus", "gambiae complex")
species_fine <- function(s) case_when(
  str_detect(s, regex("funestus", ignore_case = TRUE)) ~ "funestus", str_detect(s, regex("arabiensis", ignore_case = TRUE)) ~ "arabiensis",
  str_detect(s, regex("coluzzii", ignore_case = TRUE)) ~ "coluzzii", str_detect(s, regex("s\\.s\\.|sensu stricto", ignore_case = TRUE)) ~ "gambiae s.s.",
  TRUE ~ "gambiae s.l.")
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
stations <- read_csv(file.path(P, "build/stations.csv"), show_col_types = FALSE)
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
arms <- read_dir(file.path(P, "extract"), "_arms\\.csv$")
patches <- read_csv(file.path(P, "extract/arm_patches.csv"), col_types = cols(.default = col_character()))
for (i in seq_len(nrow(patches))) {
  p <- patches[i, ]
  j <- which(arms$key == p$key & arms$trial_id == p$trial_id & arms$net_product == p$net_product & arms$wash_status == p$wash_status)
  stopifnot(length(j) == 1)
  arms$n_total[j] <- p$set_n_total
  arms$n_dead_24h[j] <- coalesce(na_if(p$n_dead_24h, "NA"), arms$n_dead_24h[j])
  arms$n_dead_72h[j] <- coalesce(na_if(p$n_dead_72h, "NA"), arms$n_dead_72h[j])
  arms$hut_design[j] <- coalesce(p$set_hut_design, arms$hut_design[j])
  arms$counts_source[j] <- paste0(arms$counts_source[j], "; COUNTS FROM: ", p$counts_source)
  arms$counts_exact[j] <- p$counts_exact
  arms$notes[j] <- paste0(arms$notes[j], " | PATCH: ", p$patch_note)
}
texcl <- read_csv(file.path(P, "build/trial_exclusions.csv"), show_col_types = FALSE)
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
pbo <- arms %>% filter(net_class %in% c("pyrethroid-PBO", "other-PBO"))
pyr <- arms %>% filter(net_class == "pyrethroid-only") %>% mutate(pyr_row = row_number())
family <- function(p) str_to_lower(str_extract(str_trim(p), "^[A-Za-z]+"))
pick_pyr <- function(k, tr, sp, sg, ag, pyrethroid_pbo, product_pbo) {
  cand <- pyr %>% filter(key == .env$k, trial_id == .env$tr, species == .env$sp)
  if (nrow(cand) == 0) cand <- pyr %>% filter(key == .env$k, trial_id == .env$tr, species_group == .env$sg)
  same <- cand %>% filter(age == ag); flag <- NA_character_
  if (nrow(same) == 0 && ag != "unwashed") {
    same <- cand %>% filter(age == "unwashed")
    if (nrow(same)) flag <- "comparator is the unwashed pyrethroid-only arm; no pyrethroid-only arm of the same wash status or field age"
  }
  if (nrow(same) == 0) return(tibble(pyr_row = NA_integer_, pair_flag = "no pyrethroid-only arm in this trial", alternatives = NA_character_))
  same <- same %>% mutate(o0 = str_detect(net_label, regex("positive", ignore_case = TRUE)),
                          o1 = family(net_product) != family(product_pbo),
                          o2 = coalesce(pyrethroid, "") != coalesce(pyrethroid_pbo, "")) %>% arrange(o0, o1, o2)
  tibble(pyr_row = same$pyr_row[1], pair_flag = flag,
         alternatives = if (nrow(same) > 1) paste0("other pyrethroid-only arm(s) of the same age: ", paste(same$net_label[-1], collapse = "; ")) else NA_character_)
}
pairs <- pbo %>% mutate(pk = pmap(list(key, trial_id, species, species_group, age, pyrethroid, net_product), pick_pyr)) %>% unnest(pk)
pairs <- pairs %>%
  left_join(pyr %>% select(pyr_row, pyr_arm_id = arm_id, pyr_net_label = net_label, pyr_product = net_product, pyr_pyrethroid = pyrethroid,
                           pyr_insecticides = insecticides, pyr_wash_status = wash_status, pyr_n_washes_or_months = n_washes_or_months,
                           pyr_n = n_total, pyr_dead_24h = n_dead_24h, pyr_dead_72h = n_dead_72h,
                           pyr_counts_source = counts_source, pyr_counts_exact = counts_exact, pyr_notes = notes),
            by = "pyr_row") %>%
  mutate(tp = case_when(!is.na(pyr_dead_72h) & !is.na(n_dead_72h) ~ "72/72", !is.na(pyr_dead_24h) & !is.na(n_dead_24h) ~ "24/24",
                        TRUE ~ paste0(if_else(!is.na(pyr_dead_72h), "72", if_else(!is.na(pyr_dead_24h), "24", "NA")), "/",
                                      if_else(!is.na(n_dead_72h), "72", if_else(!is.na(n_dead_24h), "24", "NA")))),
         pyr_tp = num(str_split_i(tp, "/", 1)), pbo_tp = num(str_split_i(tp, "/", 2)),
         d1 = case_when(pyr_tp == 72 ~ pyr_dead_72h, pyr_tp == 24 ~ pyr_dead_24h),
         d2 = case_when(pbo_tp == 72 ~ n_dead_72h, pbo_tp == 24 ~ n_dead_24h),
         n1 = pyr_n, n2 = n_total,
         unwashed_both = coalesce(wash_status, "") == "unwashed" & coalesce(pyr_wash_status, "") == "unwashed",
         has_counts = !is.na(n1) & !is.na(d1) & !is.na(n2) & !is.na(d2) & coalesce(n1, 0) > 0 & coalesce(n2, 0) > 0,
         pyrethroid_differs = !is.na(pyr_row) & coalesce(pyrethroid, "") != coalesce(pyr_pyrethroid, ""))

# ---- 3. Churcher et al. 2024 PBO sheet ----
ch <- read_csv(file.path(P, "extract/churcher2024pbo_rows.csv"), show_col_types = FALSE) %>%
  mutate(site_label = recode(site_label, "An. gambiae s.s." = "Zeneti_Tanzania", "Mabogini_Tanzania" = "LowerMoshi_Tanzania",
                             "Nigeria_NewBussa" = "NewBussa_Nigeria"),
         ch_age = if_else(washed == 1, "washed", "unwashed"))
version_of <- function(p) coalesce(str_extract(p, "[0-9]\\.[0-9]"), "")
match_ch <- function(n1, d1a, d1b, n2, d2a, d2b, site, prod_pbo, wash) {
  none <- tibble(churcher_row = NA_integer_, churcher_match = NA_character_)
  if (is.na(n1) || is.na(n2) || !wash %in% c("unwashed", "washed")) return(none)
  c <- ch %>% filter(site_label == .env$site, ch_age == .env$wash)
  if (!nrow(c)) return(none)
  d1s <- na.omit(c(d1a, d1b)); d2s <- na.omit(c(d2a, d2b))
  if (!length(d1s) || !length(d2s)) return(none)
  ex <- c %>% filter(n1 == !!n1, n2 == !!n2, d1 %in% d1s, d2 %in% d2s); how <- "exact counts"
  if (!nrow(ex)) { ex <- c %>% filter(n1 == !!n1, n2 == !!n2, map_lgl(d1, ~ any(abs(.x - d1s) <= 2)), map_lgl(d2, ~ any(abs(.x - d2s) <= 2))); how <- "near (same n, dead within 2)" }
  if (!nrow(ex)) {
    ex <- c %>% filter(n1 == 146, n2 == 146, family(pbo_product) == family(prod_pbo), version_of(pbo_product) == version_of(prod_pbo),
                       map_lgl(d1, ~ any(abs(.x / 146 - d1s / .env$n1) < 0.006)), map_lgl(d2, ~ any(abs(.x / 146 - d2s / .env$n2) < 0.006)))
    how <- "proportions agree (sheet n = 146 placeholder)"
  }
  if (!nrow(ex)) return(none)
  tibble(churcher_row = ex$sheet_row[1], churcher_match = paste0(how, if (nrow(ex) > 1) paste0("; also rows ", paste(ex$sheet_row[-1], collapse = ",")) else ""))
}
pairs <- pairs %>% mutate(m = pmap(list(n1, pyr_dead_24h, pyr_dead_72h, n2, n_dead_24h, n_dead_72h, site_label, net_product, wash_status),
                                   match_ch)) %>% unnest(m)

# ---- 4. overlaps with rows already in hand ----
dpyr <- read_csv(file.path(V, "data_pyr.csv"), show_col_types = FALSE)
pyr_rows_of <- function(site, n, d24, d72) {
  r <- dpyr %>% filter(site_label == .env$site, N_h == .env$n, (hut_timepoint_h == 24 & D_h %in% na.omit(d24)) | (hut_timepoint_h == 72 & D_h %in% na.omit(d72)))
  tibble(pyr_i = if (nrow(r)) paste(r$i, collapse = ";") else NA_character_,
         pyr_i_bioassays = if (nrow(r)) paste0(r$i, ": ", r$bioassay, " ", r$D_b, "/", r$N_b, collapse = " || ") else NA_character_)
}
ddual <- read_csv(file.path(V, "data_dual_trials.csv"), show_col_types = FALSE)
dual_of <- function(site, n, d24, d72) {
  r <- ddual %>% filter(site_label == .env$site, n1 == .env$n, (coalesce(pyr_tp, 24) == 24 & d1 %in% na.omit(d24)) | (coalesce(pyr_tp, 24) == 72 & d1 %in% na.omit(d72)))
  tibble(dual_j = if (nrow(r)) paste(r$j, collapse = ";") else NA_character_,
         dual_comparison = if (nrow(r)) paste(coalesce(r$comparison_id, paste("Churcher dual-AI row", r$churcher_row)), collapse = ";") else NA_character_)
}
pairs <- pairs %>% mutate(o1 = pmap(list(site_label, n1, pyr_dead_24h, pyr_dead_72h), pyr_rows_of),
                          o2 = pmap(list(site_label, n1, pyr_dead_24h, pyr_dead_72h), dual_of)) %>% unnest(c(o1, o2))
# link (as joint_v2's link column, extended to its new rows): the joint_v2 data_pyr row (Churcher's 51 = i 1-51,
# joint_v2's new rows = i 52-64) that is this comparator arm, whose bioassay the trial shares; among a Churcher
# arm's rows, the row tested with the comparator's pyrethroid, then permethrin (joint_v2's choice), then the first
pick_link <- function(pyr_i, pyrethroid) {
  if (is.na(pyr_i)) return(NA_integer_)
  ii <- as.integer(str_split(pyr_i, ";")[[1]])
  if (!length(ii)) return(NA_integer_)
  ins <- coalesce(norm_ins(str_extract(dpyr$bioassay[ii], "[a-z-]*(methrin|thrin)")), "")
  ii[order(ins != coalesce(pyrethroid, ""), ins != "permethrin", ii)][1]
}
pairs <- pairs %>% mutate(link = map2_int(pyr_i, pyr_pyrethroid, pick_link))

# ---- 5. bioassays ----
own_keys <- unique(arms$key)
other_dirs <- c(file.path(V, "extract"), file.path(D, "va/extract"))
arms_other <- map_dfr(other_dirs, ~ read_dir(.x, "_arms\\.csv$")) %>% filter(!key %in% own_keys) %>%
  transmute(key, trial_id, doi, trial_year = coalesce(yr(trial_start), yr(trial_end)), site_label = station_of(site, country)) %>%
  distinct(key, trial_id, .keep_all = TRUE)
arm_sites <- bind_rows(arms %>% distinct(key, trial_id, site_label, trial_year, doi), arms_other)
bio_raw <- bind_rows(
  read_dir(file.path(P, "extract"), "_bioassays\\.csv$") %>% mutate(origin = "paper"),
  read_csv(file.path(P, "extract/bioassay_patches.csv"), col_types = cols(.default = col_character())) %>% mutate(origin = "other source"),
  map_dfr(other_dirs, ~ read_dir(.x, "_bioassays\\.csv$")) %>% filter(!key %in% own_keys) %>% mutate(origin = "paper"),
  read_csv(file.path(D, "va/extract/bioassay_patches.csv"), col_types = cols(.default = col_character())) %>% filter(!key %in% own_keys) %>%
    mutate(origin = "other source"))
key_site <- arm_sites %>% group_by(key) %>% summarise(k_site = first(site_label), k_year = suppressWarnings(min(trial_year, na.rm = TRUE)), .groups = "drop") %>%
  mutate(k_year = suppressWarnings(as.integer(if_else(is.finite(k_year), k_year, NA_real_))))
bio_lit <- bio_raw %>%
  mutate(across(c(latitude, longitude, dose_multiplier, n_tested, n_dead, pct_mortality), num)) %>%
  left_join(arm_sites %>% select(key, trial_id, t_site = site_label, t_year = trial_year), by = c("key", "trial_id")) %>%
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
         is_pbo = !no_synergist & str_detect(str_to_lower(synergist), "pbo|piperonyl"),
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
order_bio <- function(c, sg, sf, ins_pref) c %>%
  mutate(o_sp = species_group != sg, o_fine = species_fine != sf, o_ins = insecticide_norm != coalesce(ins_pref, ""),
         o_test = test != "WHO tube", o_year = coalesce(dyear, 99), o_n = -coalesce(n_tested, 0)) %>%
  arrange(tier, o_sp, o_fine, o_ins, o_test, o_year, o_n)
pick_bio <- function(cands, sg, sf, pyrethroid) {
  c1 <- cands %>% filter(is_pyrethroid, no_synergist, coalesce(dose_multiplier, 1) == 1, !is.na(pct))
  if (nrow(c1) == 0) return(NA_integer_)
  order_bio(c1, sg, sf, pyrethroid) %>% slice(1) %>% pull(bio_id)
}
# PBO-synergist bioassay: PBO + pyrethroid at the diagnostic dose; same insecticide as the primary first
pick_syn <- function(cands, sg, sf, ins_primary, pyrethroid) {
  c1 <- cands %>% filter(is_pyrethroid, is_pbo, coalesce(dose_multiplier, 1) == 1, !is.na(pct))
  if (nrow(c1) == 0) return(NA_integer_)
  order_bio(c1, sg, sf, coalesce(ins_primary, pyrethroid)) %>% slice(1) %>% pull(bio_id)
}

# ---- 6. trials, arms, washed, excluded ----
pairs <- pairs %>% mutate(status = case_when(
  !is.na(exclude_reason) ~ paste0("excluded: ", exclude_reason),
  is.na(pyr_row) ~ paste0("excluded: ", pair_flag),
  !has_counts ~ "excluded: no counts (n and dead) in both arms in any open source",
  unwashed_both ~ "main",
  TRUE ~ "washed/aged"))
main <- pairs %>% filter(status == "main") %>% arrange(key, trial_id, species, pyr_arm_id) %>%
  mutate(j = match(pyr_arm_id, unique(pyr_arm_id)), k = row_number(), comparison_id = sprintf("P%03d", k))
tri <- main %>% group_by(j) %>% slice(1) %>% ungroup() %>%
  mutate(cands = pmap(list(key, trial_id, site_label, lat, lon, trial_year), cand_for),
         bio_id = pmap_int(list(cands, species_group, species_fine, pyr_pyrethroid), pick_bio))
tri <- tri %>% left_join(bio_all %>% select(bio_id, prim_ins = insecticide_norm), by = "bio_id") %>%
  mutate(syn_id = pmap_int(list(cands, species_group, species_fine, prim_ins, pyr_pyrethroid), pick_syn))
pbo_of_j <- main %>% group_by(j) %>% summarise(pbo_products = paste(unique(net_product), collapse = "; "),
                                               pbo_pyrethroids = paste(unique(pyrethroid), collapse = "; "),
                                               any_pyrethroid_differs = any(pyrethroid_differs), k_churcher = paste(na.omit(unique(churcher_row)), collapse = ";"),
                                               .groups = "drop")
bcols <- function(id, prefix) bio_all %>% filter(bio_id %in% id) %>%
  transmute(bio_id, test, insecticide = insecticide_norm, concentration, synergist, species, n = n_tested, dead = n_dead, pct = round(pct, 1),
            year, source, origin, src_key = key, counts_exact, latitude, longitude) %>% rename_with(~ paste0(prefix, .x), -bio_id)
tri <- tri %>% left_join(bcols(tri$bio_id, "b_"), by = "bio_id") %>%
  left_join(bcols(tri$syn_id, "bs_"), by = c(syn_id = "bio_id")) %>% left_join(pbo_of_j, by = "j") %>%
  mutate(b_km = round(hav(lat, lon, b_latitude, b_longitude), 1),
         b_source_type = case_when(is.na(bio_id) ~ NA_character_, b_origin == "paper" & b_src_key == key ~ "paper (same study)",
                                   b_origin == "VA" ~ "VA", TRUE ~ "other published source"),
         any_bio_pbo_pyrethroid = map2_lgl(cands, pbo_pyrethroids, function(c, pp) any(c$is_pyrethroid & c$no_synergist & c$insecticide_norm %in% str_split(pp, "; ")[[1]])),
         n_site_bioassays = map_int(cands, ~ sum(.x$is_pyrethroid & !is.na(.x$pct))))
all_bio <- tri %>% select(j, key, trial_id, cands, bio_id, syn_id) %>%
  mutate(cands = map(cands, ~ .x %>% filter(is_pyrethroid, !is.na(pct)) %>%
                       transmute(cand_bio_id = bio_id, tier, origin, b_key = key, b_trial_id = trial_id, test, insecticide = insecticide_norm, concentration,
                                 dose_multiplier, synergist, species, stage_generation, n_tested, n_dead, pct, year, dyear, source, counts_exact, notes))) %>%
  unnest(cands) %>% mutate(primary = cand_bio_id == coalesce(bio_id, -1L), primary_pbo_synergist = cand_bio_id == coalesce(syn_id, -1L), pct = round(pct, 1)) %>%
  select(-bio_id, -syn_id)

# sites: joint_v2's indices kept, new stations appended
sites_v2 <- read_csv(file.path(V, "sites.csv"), show_col_types = FALSE)
new_sites <- setdiff(unique(tri$site_label), sites_v2$site_label)
sites <- bind_rows(sites_v2 %>% mutate(in_joint_v2 = TRUE, has_bioassay_joint_v2 = has_bioassay) %>% select(-has_bioassay),
                   tibble(site_label = new_sites, site = nrow(sites_v2) + seq_along(new_sites), in_joint_v2 = FALSE, has_bioassay_joint_v2 = FALSE)) %>%
  mutate(in_pbo = site_label %in% tri$site_label)

# the joint_v2 dual-AI trial whose comparator arm this is: its bioassay, when it has one, is this trial's
dual_b <- ddual %>% transmute(dual_link = j, d_b_test = b_test, d_b_insecticide = norm_ins(b_insecticide), d_b_species = b_species, d_b_n = b_n,
                              d_b_dead = b_dead, d_b_pct = b_pct, d_b_year = b_year, d_b_source = b_source, d_b_source_detail = b_source_detail,
                              d_b_km = b_km, d_b_key = b_key, d_b_note = b_note, d_has_b = b_ok | link > 0)
trials <- tri %>% mutate(dual_link = as.integer(str_extract(dual_j, "^[0-9]+"))) %>% left_join(dual_b, by = "dual_link") %>%
  mutate(take_dual = coalesce(d_has_b, FALSE),
         b_test = if_else(take_dual, d_b_test, b_test), b_insecticide = if_else(take_dual, d_b_insecticide, b_insecticide),
         b_species = if_else(take_dual, d_b_species, b_species), b_n = if_else(take_dual, d_b_n, b_n), b_dead = if_else(take_dual, d_b_dead, b_dead),
         b_pct = if_else(take_dual, d_b_pct, b_pct), b_year = if_else(take_dual, as.numeric(d_b_year), as.numeric(b_year)),
         b_source_type = if_else(take_dual, d_b_source, b_source_type), b_source = if_else(take_dual, d_b_source_detail, b_source),
         b_km = if_else(take_dual, d_b_km, b_km),
         source = case_when(str_detect(coalesce(pyr_counts_source, ""), "COUNTS FROM: Churcher") ~ "Churcher 2024 PBO sheet",
                            key == "adeogun2012" ~ "Nash 2021 Database A2", TRUE ~ "published"),
         counts = case_when(str_detect(coalesce(pyr_counts_source, ""), "COUNTS FROM") ~ "Churcher PBO sheet counts (open source prints n or % only)",
                            key == "adeogun2012" ~ "Nash A2 counts (paper not open)",
                            !coalesce(pyr_counts_exact, FALSE) ~ "published, derived", TRUE ~ "published"),
         linked = !is.na(link) | take_dual,
         b_ok = !is.na(b_pct) & !linked & group_of(b_species) == group_of(species),
         b_n_default = b_ok & is.na(b_n),
         N_b = if_else(b_ok, coalesce(b_n, n_default), NA_real_),
         D_b = if_else(b_ok, coalesce(b_dead, dead_from_pct(b_pct, n_default)), NA_real_),
         b_note = case_when(!is.na(link) ~ paste0("bioassay = joint_v2 data_pyr row i ", link, " (linked; comparator arm is that row)"),
                            take_dual ~ paste0("bioassay = joint_v2 dual-AI trial j ", dual_link, "'s (linked; comparator arm is that trial's): ", coalesce(d_b_note, "")),
                            !is.na(b_pct) & !b_ok ~ paste0("bioassay species (", b_species, ") not the hut arm's: not used"),
                            b_n_default ~ paste0("n not printed: n = ", n_default, " (Nash default), dead from ", b_pct, "%"),
                            b_ok ~ "", TRUE ~ "no site bioassay"),
         b_key = case_when(take_dual ~ d_b_key, b_ok ~ paste(site_label, b_test, b_insecticide, b_species, N_b, D_b, b_pct, b_year), TRUE ~ NA_character_),
         b_matches_pyr = if_else(is.na(b_insecticide), NA, b_insecticide == pyr_pyrethroid),
         b_matches_pbo_net = if_else(is.na(b_insecticide), NA, map2_lgl(b_insecticide, pbo_pyrethroids, ~ .x %in% str_split(.y, "; ")[[1]])),
         link_bioassay = if_else(is.na(link), NA_character_, paste0(dpyr$bioassay[coalesce(link, 1L)], " ", dpyr$D_b[coalesce(link, 1L)], "/", dpyr$N_b[coalesce(link, 1L)])),
         link_ins = if_else(is.na(link), NA_character_, norm_ins(str_extract(link_bioassay, "[a-z-]*(methrin|thrin)"))),
         link_matches_pyr = if_else(is.na(link), NA, coalesce(link_ins, "") == pyr_pyrethroid),
         link_matches_pbo_net = if_else(is.na(link), NA, map2_lgl(coalesce(link_ins, ""), pbo_pyrethroids, ~ .x %in% str_split(.y, "; ")[[1]])))
lat_idx <- trials %>% filter(!linked) %>% mutate(g = if_else(is.na(b_key), paste("own", j), b_key)) %>% mutate(wi = match(g, unique(g))) %>% select(j, wi)
trials <- trials %>% left_join(lat_idx, by = "j") %>% mutate(wi = coalesce(wi, 0L), link = coalesce(link, 0L)) %>%
  left_join(sites %>% select(site_label, site_idx = site), by = "site_label") %>%
  mutate(b_key_in_dual_j = map_chr(b_key, function(bk) { if (is.na(bk)) return(NA_character_); r <- ddual$j[!is.na(ddual$b_key) & ddual$b_key == bk]; if (length(r)) paste(r, collapse = ";") else NA_character_ }))
flag_text <- function(...) { x <- c(...); x <- x[!is.na(x) & x != ""]; if (length(x)) paste(x, collapse = "; ") else NA_character_ }
trials <- trials %>% rowwise() %>% mutate(flags = flag_text(
  if (any_pyrethroid_differs) paste0("PBO net pyrethroid (", pbo_pyrethroids, ") differs from the comparator's (", pyr_pyrethroid, ")") else NA,
  if (link > 0 && isFALSE(link_matches_pyr)) paste0("linked data_pyr row's bioassay (", link_ins, ") is not the comparator's pyrethroid") else NA,
  if (link > 0 && isFALSE(link_matches_pbo_net)) paste0("linked data_pyr row's bioassay (", link_ins, ") is not the PBO net's pyrethroid (", pbo_pyrethroids, ")") else NA,
  if (link == 0 && !is.na(b_pct) && isFALSE(b_matches_pyr)) paste0("bioassay insecticide (", b_insecticide, ") is not the comparator's pyrethroid (", pyr_pyrethroid, ")") else NA,
  if (link == 0 && !is.na(b_pct) && isFALSE(b_matches_pbo_net)) paste0("bioassay insecticide (", b_insecticide, ") is not the PBO net's pyrethroid (", pbo_pyrethroids, ")") else NA,
  if (!any_bio_pbo_pyrethroid) "no site bioassay (diagnostic, no synergist) with the PBO net's pyrethroid found" else NA,
  if (b_n_default) "bioassay n not printed (n = 50 default)" else NA,
  if (pyr_tp != pbo_tp) "time points differ between arms" else NA,
  if (!isTRUE(pyr_counts_exact)) "comparator dead count derived" else NA,
  if (str_detect(coalesce(pyr_counts_source, ""), "COUNTS FROM")) "comparator counts from Churcher 2024 PBO sheet" else NA,
  if (!is.na(dual_j)) paste0("comparator arm = joint_v2 dual-AI trial j ", dual_j, " (", dual_comparison, ")") else NA,
  if (!is.na(dual_link) && !take_dual && !is.na(b_pct)) paste0("joint_v2 dual-AI trial j ", dual_link, " has no bioassay; the one here is new") else NA,
  if (!is.na(pyr_i)) paste0("comparator arm = joint_v2 data_pyr row i ", pyr_i) else NA,
  if (!is.na(b_key_in_dual_j) && !take_dual) paste0("same bioassay as joint_v2 dual-AI trial j ", b_key_in_dual_j) else NA,
  if (str_detect(coalesce(pyr_notes, ""), "SOURCE CONFLICT")) "source conflict noted for the comparator arm (see extract notes)" else NA)) %>% ungroup()

out_trials <- trials %>% transmute(
  j, source, churcher_row = na_if(k_churcher, ""), comparison_id, key, trial_id, counts, site_label, species_group = group_of(species), n1, d1, pyr_tp, pyr_product, link, dual_link,
  b_test, b_insecticide, b_species, b_n, b_dead, b_pct, b_year, b_source = b_source_type, b_source_detail = b_source, b_km, b_ok, b_n_default,
  N_b, D_b, b_note, b_key, wi, site = site_idx,
  # added columns
  pyr_pyrethroid, pbo_products, pbo_pyrethroids, b_matches_pyr, b_matches_pbo_net, any_bio_pbo_pyrethroid, n_site_bioassays,
  link_bioassay, link_matches_pyr, link_matches_pbo_net, pyr_i, pyr_i_bioassays, dual_j, dual_comparison, b_key_in_dual_j,
  bs_test, bs_insecticide, bs_synergist, bs_species, bs_n, bs_dead, bs_pct, bs_year, bs_source,
  species, country, site_name = site, hut_design, host, trial_start, trial_end, latitude = lat, longitude = lon,
  pyr_net_label, pyr_insecticides, d1_24h = pyr_dead_24h, d1_72h = pyr_dead_72h, pyr_counts_exact, pyr_counts_source, flags)
out_arms <- main %>% transmute(k, j,
  source = case_when(str_detect(coalesce(counts_source, ""), "COUNTS FROM: Churcher") ~ "Churcher 2024 PBO sheet", key == "adeogun2012" ~ "Nash 2021 Database A2", TRUE ~ "published"),
  churcher_row, comparison_id, key, trial_id,
  counts = case_when(str_detect(coalesce(counts_source, ""), "COUNTS FROM") ~ "Churcher PBO sheet counts (open source prints n or % only)",
                     key == "adeogun2012" ~ "Nash A2 counts (paper not open)", !coalesce(counts_exact, FALSE) ~ "published, derived", TRUE ~ "published"),
  site_label,
  n1, d1, pyr_tp, n2, d2, pbo_tp, pbo_product = net_product, pyr_product,
  # added columns
  pbo_pyrethroid = pyrethroid, pbo_panels, pyr_pyrethroid, pyrethroid_differs, net_class, pbo_insecticides = insecticides, species,
  d2_24h = n_dead_24h, d2_72h = n_dead_72h, d1_24h = pyr_dead_24h, d1_72h = pyr_dead_72h, pbo_counts_exact = counts_exact, pbo_counts_source = counts_source,
  churcher_match, pair_flag, alternatives, pbo_notes = notes)
main_j <- main %>% distinct(key, trial_id, species, j) %>% group_by(key, trial_id, species) %>% summarise(main_j = paste(j, collapse = ";"), .groups = "drop")
washed <- pairs %>% filter(status == "washed/aged") %>% left_join(main_j, by = c("key", "trial_id", "species")) %>%
  arrange(key, trial_id, species, age) %>%
  transmute(w = row_number(), main_j, key, trial_id, site_label, species, pbo_product = net_product, pbo_pyrethroid = pyrethroid, pbo_panels,
            pbo_wash_status = wash_status, pbo_washes_or_age = n_washes_or_months, pyr_product, pyr_pyrethroid, pyr_wash_status, pyr_washes_or_age = pyr_n_washes_or_months,
            n1, d1, pyr_tp, n2, d2, pbo_tp, d1_24h = pyr_dead_24h, d1_72h = pyr_dead_72h, d2_24h = n_dead_24h, d2_72h = n_dead_72h,
            pyrethroid_differs, churcher_row, churcher_match, pyr_i, dual_j, pair_flag, pbo_counts_exact = counts_exact, pyr_counts_exact,
            pbo_counts_source = counts_source, pyr_counts_source, hut_design, host)
excl <- pairs %>% filter(!status %in% c("main", "washed/aged")) %>%
  transmute(key, trial_id, site_label, country, species, pbo_product = net_product, wash_status, n_washes_or_months, pyr_product,
            n1, d1, n2, d2, pyr_tp, pbo_tp, reason = str_remove(status, "^excluded: "), churcher_row, hut_design, host)
ch_map <- ch %>% select(sheet_row, author, site_label, pbo_product, pyr_product, n1, d1, n2, d2, washed) %>%
  left_join(bind_rows(main %>% transmute(churcher_row, set = "main", id = comparison_id, our_n1 = n1, our_d1 = d1, our_n2 = n2, our_d2 = d2, churcher_match),
                      pairs %>% filter(status != "main") %>% transmute(churcher_row, set = status, id = paste(key, trial_id, net_product, n_washes_or_months),
                                                                       our_n1 = n1, our_d1 = d1, our_n2 = n2, our_d2 = d2, churcher_match)) %>%
              filter(!is.na(churcher_row)), by = c(sheet_row = "churcher_row"))

write_csv(out_trials, file.path(P, "data_pbo_trials.csv"))
write_csv(out_arms, file.path(P, "data_pbo_arms.csv"))
write_csv(washed, file.path(P, "data_pbo_washed.csv"))
excl <- bind_rows(excl %>% mutate(level = "arm", .before = 1),
                  read_csv(file.path(P, "build/study_exclusions.csv"), show_col_types = FALSE) %>% mutate(level = "study", .before = 1))
write_csv(excl, file.path(P, "data_pbo_excluded.csv"))
write_csv(all_bio, file.path(P, "data_pbo_bioassays.csv"))
write_csv(ch_map, file.path(P, "data_pbo_churcher_sheet_map.csv"))
write_csv(sites %>% filter(in_pbo | in_joint_v2), file.path(P, "sites_pbo.csv"))
cat("PBO arms extracted:", nrow(pbo), " pairs:", nrow(pairs), "\n"); print(count(pairs, status), n = 50)
cat("main: trials", n_distinct(main$j), " PBO arms", nrow(main), " washed/aged pairs", nrow(washed), "\n")
cat("trials with a usable bioassay (b_ok):", sum(trials$b_ok), " linked to Churcher rows:", sum(trials$link > 0), "\n")
