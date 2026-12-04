# Assemble the dual-AI (pyrethroid-pyrrole) vs pyrethroid-only experimental hut trial comparisons.
# Data assembly only: no model fitting.
#  1. read the per-paper arm extractions (extract/<key>_arms.csv), patch arms whose dead counts the
#     paper does not print but Churcher 2024's or Nash 2021's public data give (extract/arm_patches.csv),
#     and fix coordinates/years (extract/trial_fixes.csv);
#  2. pair each pyrethroid-pyrrole arm with the pyrethroid-only arm of the same trial, species and
#     wash status/field age (fallback: the unwashed pyrethroid-only arm, flagged);
#  3. match each pair to Churcher et al. 2024's 26 rows by the exact pyrethroid-only mortality x;
#  4. attach the site's pyrethroid bioassays: same paper, then other papers in this set within 30 km
#     and 1 year, then Vector Atlas (VA) within 30 km and 1 year; pick one primary bioassay per pair.
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
suppressMessages(library(tidyverse))
D <- file.path(HUT, "va")
va_rds <- "/tmp/claude-1000/-home-nick-Dropbox-github-ir-cube/3758563e-5d26-42fd-a78a-181608595268/scratchpad/va.rds"
read_all <- function(pattern) {
  files <- list.files(file.path(D, "extract"), pattern = pattern, full.names = TRUE)
  map_dfr(files, ~ read_csv(.x, col_types = cols(.default = col_character()), show_col_types = FALSE))
}
species_group <- function(s) case_when(
  str_detect(s, regex("funestus", ignore_case = TRUE)) ~ "funestus",
  str_detect(s, regex("arabiensis", ignore_case = TRUE)) ~ "arabiensis",
  TRUE ~ "gambiae")
species_fine <- function(s) case_when(
  str_detect(s, regex("funestus", ignore_case = TRUE)) ~ "funestus",
  str_detect(s, regex("arabiensis", ignore_case = TRUE)) ~ "arabiensis",
  str_detect(s, regex("coluzzii", ignore_case = TRUE)) ~ "coluzzii",
  str_detect(s, regex("s\\.s\\.|sensu stricto", ignore_case = TRUE)) ~ "gambiae s.s.",
  TRUE ~ "gambiae s.l.")
norm_ins <- function(x) {
  x <- str_to_lower(x)
  case_when(str_detect(x, "alpha|α") ~ "alpha-cypermethrin", str_detect(x, "lambda|λ") ~ "lambda-cyhalothrin",
            str_detect(x, "deltamethrin") ~ "deltamethrin", str_detect(x, "bifenthrin") ~ "bifenthrin",
            str_detect(x, "permethrin") ~ "permethrin", str_detect(x, "etofenprox") ~ "etofenprox",
            str_detect(x, "cyfluthrin") ~ "cyfluthrin", str_detect(x, "chlorfenapyr") ~ "chlorfenapyr", TRUE ~ x)
}
pyrethroids <- c("alpha-cypermethrin", "lambda-cyhalothrin", "deltamethrin", "permethrin", "etofenprox", "bifenthrin", "cyfluthrin")
hav <- function(la1, lo1, la2, lo2) { r <- pi / 180; a <- sin((la2 - la1) * r / 2)^2 + cos(la1 * r) * cos(la2 * r) * sin((lo2 - lo1) * r / 2)^2; 6371 * 2 * asin(sqrt(a)) }
yr <- function(x) suppressWarnings(as.integer(str_sub(x, 1, 4)))
num <- function(x) suppressWarnings(as.numeric(x))

# ---- 1. arms ----
arms <- read_all("_arms\\.csv$")
patches <- read_csv(file.path(D, "extract/arm_patches.csv"), col_types = cols(.default = col_character()))
for (i in seq_len(nrow(patches))) {
  p <- patches[i, ]
  j <- which(arms$key == p$key & arms$net_product == p$net_product & arms$wash_status == p$wash_status &
             arms$n_washes_or_months == p$n_washes_or_months)
  stopifnot(length(j) == 1, arms$n_total[j] == p$n_total)
  arms$n_dead_24h[j] <- coalesce(arms$n_dead_24h[j], p$n_dead_24h)
  arms$n_dead_72h[j] <- coalesce(arms$n_dead_72h[j], p$n_dead_72h)
  arms$counts_source[j] <- paste0(arms$counts_source[j], "; dead counts: ", p$counts_source)
  arms$counts_exact[j] <- p$counts_exact
  arms$notes[j] <- paste0(arms$notes[j], " | PATCH: ", p$patch_note)
}
fixes <- read_csv(file.path(D, "extract/trial_fixes.csv"), col_types = cols(.default = col_character()))
arms <- arms %>% left_join(fixes, by = c("key", "trial_id"), suffix = c("", ".fix")) %>%
  mutate(coord_source = if_else(!is.na(latitude.fix), coord_source.fix, coord_source),
         latitude = coalesce(latitude.fix, latitude), longitude = coalesce(longitude.fix, longitude),
         trial_year_approx = coalesce(as.integer(trial_year_approx), yr(trial_start)),
         notes = if_else(is.na(fix_note), notes, paste0(notes, " | TRIAL: ", fix_note))) %>%
  select(-ends_with(".fix"), -fix_note) %>%
  mutate(across(c(latitude, longitude, n_total, n_dead_24h, n_dead_72h, mort_24h_pct, mort_72h_pct), num),
         pub_year = as.integer(pub_year), counts_exact = as.logical(toupper(counts_exact)),
         species_group = species_group(species), species_fine = species_fine(species),
         pyrethroid = norm_ins(str_extract(insecticides, regex("[A-Za-zα-]*(methrin|thrin)", ignore_case = TRUE))),
         age = if_else(wash_status == "unwashed", "unwashed", paste(wash_status, n_washes_or_months)),
         in_scope_to_2025 = pub_year <= 2025 | key %in% c("oruni2026", "fagbohoun2026"))
write_csv(arms, file.path(D, "dual_ai_eht_arms.csv"))

# ---- 2. pairs ----
excluded_trials <- c("oruni2026_mayuge_F2_release_recapture", "Magu + Mwagagala pooled")
excluded_keys <- c("assenga2026")  # same Lupiro trial as assenga2025, split by hut design, no arm counts
dual <- arms %>% filter(net_class == "pyrethroid-pyrrole", !trial_id %in% excluded_trials, !key %in% excluded_keys)
pyr <- arms %>% filter(net_class == "pyrethroid-only") %>% mutate(pyr_row = row_number())
base_name <- function(p) str_to_lower(str_extract(p, "^[A-Za-z]+"))
pick_pyr <- function(k, tr, sp, ag, pyrethroid_dual, product_dual, label_dual) {
  cand <- pyr %>% filter(key == k, trial_id == tr, species == sp)
  same <- cand %>% filter(age == ag); flag <- NA_character_
  if (nrow(same) == 0) {
    same <- cand %>% filter(age == "unwashed")
    if (nrow(same)) flag <- "pyrethroid-only arm is new/unwashed; no pyrethroid-only arm of the same wash status or field age"
  }
  if (nrow(same) == 0) return(tibble(pyr_row = NA_integer_, pair_flag = "no pyrethroid-only arm in this trial", alternatives = NA_character_))
  same <- same %>% mutate(o1 = str_detect(net_label, regex("positive", ignore_case = TRUE)) & !str_detect(label_dual, regex("positive", ignore_case = TRUE)),
                          o2 = base_name(net_product) != base_name(product_dual),
                          o3 = coalesce(pyrethroid, "") != coalesce(pyrethroid_dual, "")) %>% arrange(o1, o2, o3)
  tibble(pyr_row = same$pyr_row[1], pair_flag = flag,
         alternatives = if (nrow(same) > 1) paste0("other pyrethroid-only arm(s) of the same age: ", paste(same$net_label[-1], collapse = "; ")) else NA_character_)
}
pairs <- dual %>% mutate(pk = pmap(list(key, trial_id, species, age, pyrethroid, net_product, net_label), pick_pyr)) %>% unnest(pk)
no_comparator <- pairs %>% filter(is.na(pyr_row))
pairs <- pairs %>% filter(!is.na(pyr_row)) %>%
  left_join(pyr %>% select(pyr_row, pyr_net_label = net_label, pyr_net_product = net_product, pyr_insecticides = insecticides,
                           pyr_wash_status = wash_status, pyr_n_washes_or_months = n_washes_or_months, pyr_n_total = n_total,
                           pyr_dead_24h = n_dead_24h, pyr_dead_72h = n_dead_72h, pyr_mort_24h_pct = mort_24h_pct, pyr_mort_72h_pct = mort_72h_pct,
                           pyr_counts_source = counts_source, pyr_counts_exact = counts_exact, pyr_notes = notes, pyr_pyrethroid = pyrethroid),
            by = "pyr_row")
# time point: 72 h for both if available, else 24 h for both, else whatever each arm has (flagged)
pairs <- pairs %>% mutate(
  tp = case_when(!is.na(pyr_dead_72h) & !is.na(n_dead_72h) ~ "72/72", !is.na(pyr_dead_24h) & !is.na(n_dead_24h) ~ "24/24",
                 TRUE ~ paste0(if_else(!is.na(pyr_dead_72h), "72", if_else(!is.na(pyr_dead_24h), "24", "NA")), "/",
                               if_else(!is.na(n_dead_72h), "72", if_else(!is.na(n_dead_24h), "24", "NA")))),
  pyr_timepoint = str_split_i(tp, "/", 1), dual_timepoint = str_split_i(tp, "/", 2),
  pyr_dead = case_when(pyr_timepoint == "72" ~ pyr_dead_72h, pyr_timepoint == "24" ~ pyr_dead_24h),
  dual_dead = case_when(dual_timepoint == "72" ~ n_dead_72h, dual_timepoint == "24" ~ n_dead_24h),
  pyr_pct_only = case_when(pyr_timepoint == "NA" ~ coalesce(pyr_mort_72h_pct, pyr_mort_24h_pct)),
  dual_pct_only = case_when(dual_timepoint == "NA" ~ coalesce(mort_72h_pct, mort_24h_pct)))

# ---- 3. Churcher match ----
churcher <- read_csv(file.path(D, "../churcher2024_dual_ai_data_both_arms.csv"), show_col_types = FALSE)
churcher <- churcher %>% mutate(k_mult = as.integer(str_match(n_pyr_source, "multiple of (\\d+)")[, 2]),
                                n_known = n_pyr_source == "public" | str_detect(n_pyr_source, "exact"))
# A pair matches row r when the pyrethroid-only arm's dead/total equals Churcher's exact x (72 h, else 24 h),
# or is one dead away from it with a compatible n (equal to Churcher's n where that is known; a multiple of
# Churcher's reduced denominator k >= 5 otherwise). The match is CONFIRMED when the dual-AI arm also agrees
# with Churcher's dual-AI point (proportion within 0.05 and n within a factor 1.5; y and n of rows 7-26 were
# read from their figure, so only approximately known).
match_one <- function(pd72, pd24, pn, dd, dn) {
  none <- tibble(churcher_row = NA_character_, churcher_match = NA_character_)
  if (is.na(pn) || pn == 0) return(none)
  hits <- list()
  for (tpt in c("72 h", "24 h")) {
    d <- if (tpt == "72 h") pd72 else pd24
    if (is.na(d)) next
    ex <- which(abs(churcher$x - d / pn) < 1e-7)
    nr <- which((abs(churcher$x - (d + 1) / pn) < 1e-7 | abs(churcher$x - (d - 1) / pn) < 1e-7) &
                ((churcher$n_known & churcher$n_pyr == pn) | (!churcher$n_known & coalesce(churcher$k_mult, 0L) >= 5 & pn %% coalesce(churcher$k_mult, 1L) == 0)))
    for (r in ex) hits[[length(hits) + 1]] <- list(r = r, how = paste0("exact x = ", d, "/", pn, " at ", tpt))
    for (r in setdiff(nr, ex)) hits[[length(hits) + 1]] <- list(r = r, how = paste0("near: Churcher x = (", d, " +/- 1)/", pn, " at ", tpt))
    if (length(hits)) break
  }
  if (!length(hits)) return(none)
  res <- map_dfr(hits, function(h) {
    c <- churcher[h$r, ]
    ok <- !is.na(dd) && !is.na(dn) && abs(dd / dn - c$y) <= 0.05 && dn / c$n <= 1.5 && dn / c$n >= 1 / 1.5
    tibble(row = c$row, ok = ok,
           txt = paste0("row ", c$row, " [", h$how, "; Churcher n_pyr ", c$n_pyr, " (", c$n_pyr_source, "); dual-AI ",
                        if (is.na(dd) || is.na(dn)) "counts NA" else sprintf("%d/%d = %.3f", as.integer(dd), as.integer(dn), dd / dn),
                        sprintf(" vs Churcher y %.3f, n %d", c$y, as.integer(c$n)), if (ok) " -> CONFIRMED" else " -> dual-AI arm does not agree, NOT a match", "]"))
  })
  tibble(churcher_row = if (any(res$ok)) paste(res$row[res$ok], collapse = "/") else NA_character_,
         churcher_match = paste(res$txt, collapse = " | "))
}
pairs <- pairs %>% mutate(m = pmap(list(pyr_dead_72h, pyr_dead_24h, pyr_n_total, dual_dead, n_total), match_one)) %>% unnest(m)

# ---- 4. bioassays ----
bio_paper <- read_all("_bioassays\\.csv$") %>% mutate(origin = "paper")
bio_patch <- read_csv(file.path(D, "extract/bioassay_patches.csv"), col_types = cols(.default = col_character()))
trial_xy <- arms %>% distinct(key, trial_id, t_lat = latitude, t_lon = longitude, t_year = trial_year_approx) %>%
  group_by(key) %>% mutate(k_lat = first(na.omit(t_lat)), k_lon = first(na.omit(t_lon))) %>% ungroup()
bio_lit <- bind_rows(bio_paper, bio_patch) %>%
  mutate(across(c(latitude, longitude, dose_multiplier, n_tested, n_dead, pct_mortality), num)) %>%
  left_join(trial_xy %>% distinct(key, k_lat, k_lon), by = "key") %>%
  mutate(latitude = coalesce(latitude, k_lat), longitude = coalesce(longitude, k_lon),
         year = coalesce(yr(collect_start), yr(collect_end)),
         source = paste0(if_else(origin == "paper", "paper ", "other source for "), key, ": ", counts_source)) %>%
  select(-k_lat, -k_lon)
# fill the bioassay year from its trial when the paper gives no collection date
bio_lit <- bio_lit %>% left_join(trial_xy %>% select(key, trial_id, t_year), by = c("key", "trial_id")) %>%
  mutate(year = coalesce(year, t_year), year_source = if_else(is.na(yr(collect_start)) & !is.na(t_year), "trial year", "collection date")) %>% select(-t_year)
va <- readRDS(va_rds)
# VA rows abstracted from a paper in this set duplicate that paper's own bioassays: drop them
set_dois <- str_to_lower(unique(arms$doi))
bio_va <- va %>% filter(!is.na(test_protocol), insecticide_class %in% c("pyrethroid", "pyrrole"),
                        !str_to_lower(str_remove_all(str_remove(citation_doi, "^https?://(dx\\.)?doi.org/"), "\\s")) %in% set_dois) %>%
  transmute(key = paste0("VA source ", source_id), trial_id = NA_character_, site, latitude = latitude_1, longitude = longitude_1,
            collect_start = paste0(year_start, if_else(is.na(month_start), "", sprintf("-%02d", as.integer(month_start)))),
            collect_end = paste0(year_end, if_else(is.na(month_end), "", sprintf("-%02d", as.integer(month_end)))),
            species, stage_generation = generation, test = if_else(str_detect(test_protocol, "cdc"), "CDC bottle", "WHO tube"),
            insecticide = insecticide_tested,
            concentration = coalesce(if_else(is.na(concentration_percent), NA_character_, paste0(concentration_percent, "%")),
                                     if_else(is.na(concentration_micrograms), NA_character_, paste0(concentration_micrograms, " ug"))),
            dose_multiplier = coalesce(num(intensity_multiplier), 1), synergist = synergist_tested,
            n_tested = mosquitoes_tested_n, n_dead = coalesce(mosquitoes_dead_n, round(mosquitoes_tested_n * percent_mortality / 100)),
            pct_mortality = percent_mortality, mortality_time_h = NA_character_,
            counts_source = paste0("VA row ", va_row), counts_exact = as.character(!is.na(mosquitoes_dead_n)),
            notes = paste0("VA source ", source_id, " (doi ", citation_doi, ", ", publication_year, ")",
                           if_else(is.na(mosquitoes_dead_n) & !is.na(percent_mortality) & !is.na(mosquitoes_tested_n), "; n_dead derived from % x n", "")),
            origin = "VA", year = coalesce(as.integer(year_start), as.integer(year_end)), year_source = "collection date",
            source = paste0("VA row ", va_row), va_row)
bio_all <- bind_rows(bio_lit, bio_va) %>%
  mutate(bio_id = row_number(), insecticide_norm = norm_ins(insecticide),
         is_pyrethroid = insecticide_norm %in% pyrethroids,
         no_synergist = is.na(synergist) | str_to_lower(synergist) %in% c("", "none", "no", "na"),
         pct = coalesce(100 * n_dead / n_tested, pct_mortality),
         species_group = species_group(species), species_fine = species_fine(coalesce(species, "")))
# candidate bioassays per comparison
cand_for <- function(k, tr, lat, lon, ty) {
  # tiers: 1 same paper and trial; 2 same paper, another of its trials; 3 another published source attached to
  # this paper (extract/bioassay_patches.csv); 4 another paper in this set within 30 km and 1 year; 5 VA likewise
  own <- bio_all %>% filter(origin != "VA", key == k) %>%
    mutate(same_trial = is.na(trial_id) | trial_id == tr | str_detect(trial_id, fixed(tr)) | str_detect(trial_id, regex("all|both", ignore_case = TRUE)),
           tier = case_when(origin == "paper" & same_trial ~ 1L, origin == "paper" ~ 2L, TRUE ~ 3L),
           km = if (is.na(lat)) NA_real_ else hav(lat, lon, latitude, longitude)) %>%
    filter(tier == 1L | is.na(km) | km <= 30) %>% select(-same_trial)
  near <- if (is.na(lat) || is.na(ty)) own[0, ] else bio_all %>% filter(key != k, !is.na(latitude), !is.na(year)) %>%
    mutate(km = hav(lat, lon, latitude, longitude), dyear = abs(year - ty)) %>% filter(km <= 30, dyear <= 1) %>%
    mutate(tier = if_else(origin == "VA", 5L, 4L))
  bind_rows(own, near) %>% mutate(dyear = abs(year - ty))
}
pick_bio <- function(cands, sg, sf, pyrethroid) {
  c1 <- cands %>% filter(is_pyrethroid, no_synergist, coalesce(dose_multiplier, 1) == 1, !is.na(pct))
  if (nrow(c1) == 0) return(NA_integer_)
  c1 %>% mutate(o_sp = species_group != sg, o_fine = species_fine != sf, o_ins = insecticide_norm != coalesce(pyrethroid, ""),
                o_test = test != "WHO tube", o_year = coalesce(dyear, 99), o_n = -coalesce(n_tested, 0)) %>%
    arrange(tier, o_sp, o_fine, o_ins, o_test, o_year, o_n) %>% slice(1) %>% pull(bio_id)
}
pairs <- pairs %>% mutate(cands = pmap(list(key, trial_id, latitude, longitude, trial_year_approx), cand_for),
                          bio_id = pmap_int(list(cands, species_group, species_fine, pyr_pyrethroid), pick_bio),
                          n_bioassays_site = map_int(cands, ~ sum(.x$is_pyrethroid & !is.na(.x$pct))),
                          other_bioassays = map2_chr(cands, bio_id, function(c, b) {
                            c <- c %>% filter(is_pyrethroid, !is.na(pct), bio_id != coalesce(b, -1L))
                            if (nrow(c) == 0) return(NA_character_)
                            paste(sprintf("%s %s %s%s%s %s: %s%% (n %s; %s; %s)", c$test, c$insecticide, coalesce(c$concentration, "conc NA"),
                                          if_else(coalesce(c$dose_multiplier, 1) != 1, paste0(" x", c$dose_multiplier), ""),
                                          if_else(c$no_synergist, "", paste0(" +", c$synergist)), c$species, round(c$pct, 1),
                                          coalesce(as.character(c$n_tested), "NA"), coalesce(c$collect_start, as.character(c$year)), c$source), collapse = " || ")
                          }))
used_bio <- unique(unlist(map(pairs$cands, ~ .x$bio_id[.x$is_pyrethroid | .x$insecticide_norm == "chlorfenapyr"])))
bio_out <- bio_all %>% filter(origin != "VA" | bio_id %in% used_bio) %>%
  select(bio_id, origin, key, trial_id, site, latitude, longitude, collect_start, collect_end, year, year_source, species, stage_generation, test,
         insecticide, insecticide_norm, concentration, dose_multiplier, synergist, n_tested, n_dead, pct_mortality, mortality_time_h,
         counts_source, counts_exact, va_row, notes)
write_csv(bio_out, file.path(D, "dual_ai_eht_bioassays.csv"))
prim <- bio_all %>% select(bio_id, b_origin = origin, b_key = key, b_test = test, b_insecticide = insecticide, b_conc = concentration,
                           b_species = species, b_n = n_tested, b_dead = n_dead, b_pct = pct, b_year = year, b_collect = collect_start,
                           b_source = source, b_exact = counts_exact, b_va_row = va_row, b_notes = notes, b_lat = latitude, b_lon = longitude)
pairs <- pairs %>% left_join(prim, by = "bio_id") %>%
  mutate(b_km = round(hav(latitude, longitude, b_lat, b_lon), 1))

# ---- output ----
comp <- pairs %>% transmute(
  comparison_id = sprintf("C%03d", row_number()),
  study = paste0(first_author, " ", pub_year), doi, key, in_scope_to_2025, trial_id,
  country, site, latitude, longitude, coord_source, trial_start, trial_end, trial_year_approx,
  species, species_group, hut_design, host,
  dual_product = net_product, dual_insecticides = insecticides, pyr_product = pyr_net_product, pyr_insecticides,
  dual_wash_status = wash_status, dual_washes_or_age = n_washes_or_months, pyr_wash_status, pyr_washes_or_age = pyr_n_washes_or_months,
  unwashed_both = wash_status == "unwashed" & pyr_wash_status == "unwashed",
  pyr_timepoint_h = pyr_timepoint, pyr_n = pyr_n_total, pyr_dead, pyr_pct_if_no_counts = pyr_pct_only,
  dual_timepoint_h = dual_timepoint, dual_n = n_total, dual_dead, dual_pct_if_no_counts = dual_pct_only,
  pyr_dead_24h, pyr_dead_72h, dual_dead_24h = n_dead_24h, dual_dead_72h = n_dead_72h,
  counts_exact = case_when(is.na(pyr_dead) | is.na(dual_dead) ~ NA, TRUE ~ pyr_counts_exact & counts_exact),
  pyr_counts_source, dual_counts_source = counts_source,
  churcher_row, churcher_match,
  bioassay_test = b_test, bioassay_insecticide = b_insecticide, bioassay_concentration = b_conc, bioassay_species = b_species,
  bioassay_n_tested = b_n, bioassay_n_dead = b_dead, bioassay_pct_mortality = round(b_pct, 1), bioassay_year = b_year,
  bioassay_collected = b_collect, bioassay_km_from_trial = b_km, bioassay_counts_exact = b_exact,
  bioassay_source = case_when(is.na(bio_id) ~ NA_character_, b_origin == "paper" & b_key == key ~ "paper (same study)", b_origin == "VA" ~ "VA",
                              TRUE ~ "other published source"),
  bioassay_source_detail = b_source, bioassay_va_row = b_va_row, n_pyrethroid_bioassays_found = n_bioassays_site, other_bioassays,
  notes = str_squish(paste0(if_else(is.na(pair_flag), "", paste0("PAIR: ", pair_flag, ". ")), if_else(is.na(alternatives), "", paste0(alternatives, ". ")),
                            if_else(pyr_timepoint != dual_timepoint, "Time points differ between arms. ", ""),
                            "DUAL ARM: ", notes, " || PYR ARM: ", pyr_notes, if_else(is.na(b_notes), "", paste0(" || BIOASSAY: ", b_notes)))))
write_csv(comp, file.path(D, "dual_ai_eht_comparisons.csv"))
write_csv(no_comparator %>% select(key, trial_id, species, net_product, wash_status, n_washes_or_months, n_total, n_dead_72h, pair_flag),
          file.path(D, "dual_ai_arms_without_pyrethroid_comparator.csv"))
cat("arms:", nrow(arms), " comparisons:", nrow(comp), " dual arms without comparator:", nrow(no_comparator), "\n")
