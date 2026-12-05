# The Churcher 2024 fit's EHT bioassays against the IR cube, after
#   Rscript ../irc_check.R predict sites.csv out
# run from this directory (eht_check/):
#   Rscript irc_eht_analysis.R
#
# Writes, beside this file:
#   eht_comparison.csv   one row per EHT row x year variant x coordinate
#                        variant: the EHT bioassay (died of n), the two-stage
#                        posterior mean and 95% CrI of population mortality,
#                        the dynamical (stage 1) mean and CrI, the 95%
#                        predictive interval of one new bioassay of the EHT's
#                        n under each model, P(Y <= died) under each, whether
#                        the EHT count is inside the two-stage interval, the
#                        best match of the EHT bioassay in our data, and the
#                        pooled nearby modelled records of the insecticide
#                        (50 km, +-2 years) with and without the matches,
#                        and the same station's other modelled records
#                        (local10_: 10 km, +-2 years, without the matches)
#                        with their mean in-sample two-stage map
#   eht_matches.csv      candidate matches of each EHT bioassay in the cleaned
#                        data: same type, within 30 km and 4 years, by
#                        identical counts, by mortality within 2 points, and
#                        by the first author's name in the study label; with
#                        the in-sample maps and cross-validation scores
#   station_residuals.csv  every modelled bioassay of the four pyrethroids
#                        within 10 km of each hut station, all years: observed
#                        mortality against the in-sample two-stage map, and
#                        where the station's mean residual falls among the
#                        data pixels of the same type in its UN region
# All mortalities are fractions 0-1.

suppressMessages(library(tidyverse))
here <- getwd()
repo_work <- normalizePath(file.path(here, "..", "work"))
out <- file.path(here, "out")

eht <- read_csv("eht_rows.csv", show_col_types = FALSE)
sites <- read_csv("sites.csv", show_col_types = FALSE)
predictions <- read_csv(file.path(out, "predictions.csv"),
                        show_col_types = FALSE)
nearby <- read_csv(file.path(out, "nearby_records.csv"),
                   show_col_types = FALSE)

haversine_km <- function(lon1, lat1, lon2, lat2) {
  to_rad <- pi / 180
  a <- sin((lat2 - lat1) * to_rad / 2) ^ 2 + cos(lat1 * to_rad) *
    cos(lat2 * to_rad) * sin((lon2 - lon1) * to_rad / 2) ^ 2
  2 * 6371 * asin(pmin(1, sqrt(a)))
}

# the cleaned data, modelled rows and in-sample maps, as irc_check.R
setwd(repo_work)
suppressMessages({
  source("R/packages.R")
  source("R/functions.R")
  source("R/bioassay_subset.R")
  source("R/validation_scoring.R")
})
mask <- rast("data/clean/raster_mask.tif")
records <- readRDS("data/clean/all_gambiae_complex_data.RDS") %>%
  mutate(data_row = row_number(),
         cell = cellFromXY(mask, cbind(longitude, latitude)),
         mortality = died / mosquito_number)
modelled <- subset_modelled_bioassays(records, mask)
records <- records %>%
  mutate(in_model = data_row %in% modelled$data_row)
in_sample <- read_csv("outputs/full_fit_maps_at_assays.csv",
                      show_col_types = FALSE) %>%
  rename(insample_two_stage = two_stage, insample_dynamical = dynamical)
records <- records %>%
  left_join(in_sample, by = c("cell", "year", "insecticide_type")) %>%
  mutate(across(starts_with("insample_"), ~ ifelse(in_model, .x, NA_real_)))
cv <- read_csv("outputs/cv_scores.csv", show_col_types = FALSE) %>%
  filter(model == "two_stage") %>%
  mutate(experiment = ifelse(experiment == "temporal_forecasting",
                             paste0(experiment, "_", fold), experiment),
         cover95 = expected_coverage(cdf_below, pmf_at, 0.95)) %>%
  group_by(cell, year, insecticide_type, died, mosquito_number, study,
           experiment) %>%
  summarise(cv_map = first(map), cv_pit = first(pit),
            cv_cover95 = first(cover95), .groups = "drop")
modal_concentration <- modelled %>%
  distinct(insecticide_type, concentration)
setwd(here)


# candidate matches ---------------------------------------------------------

# letters only, accents dropped ("Toé" is "toe")
ascii_letters <- function(x) {
  gsub("[^a-z]", "", tolower(iconv(x, to = "ASCII//TRANSLIT")))
}
first_author <- function(reference) {
  ascii_letters(sub("^(\\S+).*", "\\1", reference))
}
eht <- eht %>% mutate(author = first_author(reference))
# distances from the nearest of the row's coordinate variants (Yaokoffikro
# is run at two)
matches <- bind_rows(lapply(seq_len(nrow(eht)), function(i) {
  e <- eht[i, ]
  coords <- sites %>% filter(row_id == e$row_id) %>% distinct(lon, lat)
  d <- do.call(pmin, lapply(seq_len(nrow(coords)), function(j) {
    haversine_km(coords$lon[j], coords$lat[j], records$longitude,
                 records$latitude)
  }))
  keep <- which(records$insecticide_type == e$insecticide & d <= 30 &
                  abs(records$year - e$year) <= 4)
  if (length(keep) == 0) return(NULL)
  records[keep, ] %>%
    mutate(row_id = e$row_id, distance_km = d[keep],
           year_diff = year - e$year,
           same_counts = died == e$died & mosquito_number == e$n,
           same_mortality = abs(mortality - e$died / e$n) <= 0.02,
           author_in_study = grepl(e$author, ascii_letters(study),
                                   fixed = TRUE))
})) %>%
  filter(same_counts | (same_mortality & abs(year_diff) <= 2) |
           (author_in_study & abs(year_diff) <= 2)) %>%
  mutate(match_type = case_when(
    same_counts & author_in_study ~ "1 same counts, same author",
    same_counts ~ "2 same counts",
    same_mortality & author_in_study ~ "3 same mortality (2 pts), same author",
    same_mortality ~ "4 same mortality (2 pts), other study",
    TRUE ~ "5 same author, other result")) %>%
  left_join(cv, by = c("cell", "year", "insecticide_type", "died",
                       "mosquito_number", "study"),
            relationship = "many-to-many") %>%
  group_by(across(-c(experiment, cv_map, cv_pit, cv_cover95))) %>%
  summarise(cv = paste(sprintf("%s: map %.2f, PIT %.2f", experiment, cv_map,
                               cv_pit)[!is.na(experiment)],
                       collapse = "; "),
            .groups = "drop") %>%
  arrange(row_id, match_type, distance_km) %>%
  transmute(row_id, match_type, data_row, record_id, database, study,
            citation, site, year, year_diff, distance_km = round(distance_km, 1),
            concentration, species, mosquito_number, died, mortality,
            in_model, insample_two_stage, insample_dynamical, cv)
write_csv(matches, "eht_matches.csv")

best_match <- matches %>%
  filter(match_type < "5") %>%
  group_by(row_id) %>%
  arrange(match_type, abs(year_diff), distance_km, .by_group = TRUE) %>%
  summarise(match = first(match_type),
            match_study = first(study),
            match_year = first(year),
            match_counts = sprintf("%i/%i", first(died),
                                   first(mosquito_number)),
            match_concentration = first(concentration),
            match_in_model = first(in_model),
            match_insample_two_stage = first(insample_two_stage),
            match_cv = first(cv),
            match_rows = paste(unique(data_row[match_type < "5"]),
                               collapse = " "),
            .groups = "drop")


# comparison table ----------------------------------------------------------

type_rows <- predictions %>%
  filter(output == matched_type) %>%
  select(id, model, mean, approx_lower, approx_upper, any_of(
    c("draws_mean", "q025", "q975", "new_assay_q025", "new_assay_q975",
      "new_assay_n", "p_le", "p_ge"))) %>%
  pivot_wider(names_from = model,
              values_from = -c(id, model),
              names_glue = "{model}_{.value}")

matched_rows <- matches %>% filter(match_type < "5")
pooled <- nearby %>%
  filter(same_insecticide, in_model) %>%
  left_join(sites %>% select(id, row_id), by = "id") %>%
  group_by(id) %>%
  summarise(
    pooled_n_records = n(),
    pooled_mortality = sum(died) / sum(mosquito_number),
    pooled_range = sprintf("%.2f-%.2f", min(mortality), max(mortality)),
    excl_n_records = sum(!data_row %in%
                           matched_rows$data_row[matched_rows$row_id ==
                                                   first(row_id)]),
    excl_pooled_mortality = {
      keep <- !data_row %in% matched_rows$data_row[matched_rows$row_id ==
                                                     first(row_id)]
      if (any(keep)) sum(died[keep]) / sum(mosquito_number[keep]) else NA
    },
    .groups = "drop")

# the same station's other modelled records of the insecticide: within 10 km
# and 2 years of the site-year, without the matches
local <- bind_rows(lapply(seq_len(nrow(sites)), function(i) {
  s <- sites[i, ]
  d <- haversine_km(s$lon, s$lat, records$longitude, records$latitude)
  excluded <- matched_rows$data_row[matched_rows$row_id == s$row_id]
  keep <- records$in_model & records$insecticide_type == s$insecticide &
    d <= 10 & abs(records$year - s$year) <= 2 &
    !records$data_row %in% excluded
  tibble(id = s$id,
         local10_n_records = sum(keep),
         local10_pooled_mortality = if (any(keep)) {
           sum(records$died[keep]) / sum(records$mosquito_number[keep])
         } else NA_real_,
         local10_range = if (any(keep)) {
           sprintf("%.2f-%.2f", min(records$mortality[keep]),
                   max(records$mortality[keep]))
         } else NA_character_,
         local10_insample_two_stage = if (any(keep)) {
           mean(records$insample_two_stage[keep])
         } else NA_real_)
}))

comparison <- sites %>%
  select(id, row_id, variant, coord_variant, year) %>%
  left_join(eht %>% select(row_id, trial, reference, country, station,
                           bioassay_insecticide, insecticide, conc, species,
                           comparable, arms, nets, hut, n, n_imputed, died, m,
                           eht_dead_total, year_source, flags),
            by = "row_id") %>%
  left_join(type_rows, by = "id") %>%
  left_join(best_match, by = "row_id") %>%
  left_join(pooled, by = "id") %>%
  left_join(local, by = "id") %>%
  mutate(
    # exact quantiles where the type was drawn, else the beta approximation
    two_stage_lower = coalesce(two_stage_q025, two_stage_approx_lower),
    two_stage_upper = coalesce(two_stage_q975, two_stage_approx_upper),
    crI_source = ifelse(is.na(two_stage_q025), "beta approx", "draws"),
    inside_new_assay_95 = two_stage_p_le > 0.025 & two_stage_p_ge > 0.025,
    inside_new_assay_95_dynamical = dynamical_p_le > 0.025 &
      dynamical_p_ge > 0.025) %>%
  select(id, row_id, trial, reference, country, station, hut,
         bioassay_insecticide, insecticide, conc, species, comparable, arms,
         nets, year, variant, coord_variant, year_source, n, n_imputed, died,
         m,
         two_stage_mean, two_stage_lower, two_stage_upper, crI_source,
         dynamical_mean, any_of(c("dynamical_q025", "dynamical_q975")),
         any_of(c("two_stage_new_assay_q025", "two_stage_new_assay_q975")),
         any_of(c("two_stage_p_le", "two_stage_p_ge")), inside_new_assay_95,
         any_of(c("dynamical_new_assay_q025", "dynamical_new_assay_q975",
                  "dynamical_p_le", "dynamical_p_ge")),
         inside_new_assay_95_dynamical,
         starts_with("match"), starts_with("pooled"), starts_with("excl"),
         starts_with("local10"),
         eht_dead_total, flags)
write_csv(comparison, "eht_comparison.csv")


# station residuals ---------------------------------------------------------

stations <- eht %>% distinct(station, lon, lat, country)
pyrethroids <- c("Alpha-cypermethrin", "Deltamethrin", "Lambda-cyhalothrin",
                 "Permethrin")
data_pyr <- records %>%
  filter(in_model, insecticide_type %in% pyrethroids) %>%
  mutate(residual = mortality - insample_two_stage)
# per-pixel mean residuals of each type in each region, the reference
pixel_means <- data_pyr %>%
  group_by(region, insecticide_type, cell) %>%
  summarise(n = n(), mean_residual = mean(residual), .groups = "drop") %>%
  filter(n >= 3)
station_residuals <- bind_rows(lapply(seq_len(nrow(stations)), function(i) {
  s <- stations[i, ]
  d <- haversine_km(s$lon, s$lat, data_pyr$longitude, data_pyr$latitude)
  data_pyr[d <= 10, ] %>%
    mutate(station = s$station)
})) %>%
  group_by(station, region, insecticide_type) %>%
  summarise(n_records = n(),
            n_studies = n_distinct(study),
            years = paste(range(year), collapse = "-"),
            mean_observed = mean(mortality),
            mean_insample_two_stage = mean(insample_two_stage),
            mean_residual = mean(residual),
            share_below_map = mean(residual < 0),
            .groups = "drop") %>%
  rowwise() %>%
  mutate(percentile_among_region_pixels = {
    ref <- pixel_means$mean_residual[pixel_means$region == region &
                                       pixel_means$insecticide_type ==
                                         insecticide_type]
    if (length(ref) >= 10) mean(ref <= mean_residual) else NA_real_
  },
  n_region_pixels = sum(pixel_means$region == region &
                          pixel_means$insecticide_type == insecticide_type)) %>%
  ungroup() %>%
  arrange(station, insecticide_type)
write_csv(station_residuals, "station_residuals.csv")

cat("modal concentrations:\n")
print(as.data.frame(modal_concentration))
cat(sprintf("wrote eht_comparison.csv (%i rows), eht_matches.csv (%i), ",
            nrow(comparison), nrow(matches)),
    sprintf("station_residuals.csv (%i)\n", nrow(station_residuals)))
