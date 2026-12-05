# Each distinct bioassay of the Churcher 2024 fit (eht_rows.csv) against our
# record(s) of it in data/clean/all_gambiae_complex_data.RDS, field by field,
# and, where the cleaned data have none, against the raw databases the
# cleaning reads (R/prep_bioassays.R). Run from eht_check_churcher/:
#   Rscript compare_records.R
# Writes:
#   record_comparison.csv  one row per bioassay: Nash/Churcher's entry, our
#                          best matching record, per-field agreement, the
#                          match status and why our record is outside the
#                          model if it is
#   record_candidates.csv  every candidate record considered (cleaned data)
#   raw_candidates.csv     raw-database records by the same first author,
#                          insecticide and place, for bioassays with no
#                          cleaned record
# Mortalities in %; distances in km.

suppressMessages(library(tidyverse))
here <- getwd()
eht <- read_csv("eht_rows.csv", show_col_types = FALSE)

haversine_km <- function(lon1, lat1, lon2, lat2) {
  to_rad <- pi / 180
  a <- sin((lat2 - lat1) * to_rad / 2) ^ 2 + cos(lat1 * to_rad) *
    cos(lat2 * to_rad) * sin((lon2 - lon1) * to_rad / 2) ^ 2
  2 * 6371 * asin(pmin(1, sqrt(a)))
}
ascii_letters <- function(x) {
  gsub("[^a-z]", "", tolower(iconv(x, to = "ASCII//TRANSLIT")))
}
first_author <- function(reference) {
  ascii_letters(sub("^(\\S+).*", "\\1", reference))
}
# Nash's insecticide names as ours
type_of <- c(deltamethrin = "Deltamethrin", permethrin = "Permethrin",
             lambdacyhalothrin = "Lambda-cyhalothrin",
             alphacypermethrin = "Alpha-cypermethrin")
pyrethroids <- unname(type_of)
eht <- eht %>%
  mutate(author = first_author(reference),
         ref_year = ifelse(grepl("WHOPES|unpublished", reference), NA,
                           as.integer(str_extract(reference, "\\d{4}"))),
         # Rowland's unpublished trial 35 was published as Tungu 2021
         author = ifelse(trial == "35", "tungu", author),
         ref_year = ifelse(trial == "35", 2021L, ref_year))
coordinates <- read_csv("sites.csv", show_col_types = FALSE) %>%
  distinct(row_id, lon, lat)

setwd(file.path(here, "..", "work"))
suppressMessages({
  source("R/packages.R")
  source("R/functions.R")
  source("R/bioassay_subset.R")
})
mask <- rast("data/clean/raster_mask.tif")
records <- readRDS("data/clean/all_gambiae_complex_data.RDS") %>%
  mutate(data_row = row_number(),
         cell = cellFromXY(mask, cbind(longitude, latitude)))
modelled <- subset_modelled_bioassays(records, mask)
modal <- modelled %>% distinct(insecticide_type, concentration) %>%
  rename(modal_concentration = concentration)
records <- records %>%
  left_join(modal, by = "insecticide_type") %>%
  mutate(in_model = data_row %in% modelled$data_row,
         why_not_modelled = case_when(
           in_model ~ NA_character_,
           !insecticide_type %in% modelled_insecticides ~ "type not modelled",
           concentration != modal_concentration ~
             sprintf("non-modal concentration %s%% (modal %s%%)",
                     concentration, modal_concentration),
           year < 1995 ~ "before 1995",
           TRUE ~ "outside the mask"),
         # the study label is first author and year (e.g. "ngufor 2017a,
         # Benin"); citations name every author, so they are not matched on
         study_author = ascii_letters(sub("^(\\S+).*", "\\1", study)),
         study_year = as.integer(str_extract(study, "\\d{4}")))


# cleaned data: candidates and the best match --------------------------------

candidates <- bind_rows(lapply(seq_len(nrow(eht)), function(i) {
  e <- eht[i, ]
  xy <- coordinates %>% filter(row_id == e$row_id)
  d <- do.call(pmin, lapply(seq_len(nrow(xy)), function(j) {
    haversine_km(xy$lon[j], xy$lat[j], records$longitude, records$latitude)
  }))
  types <- if (e$bioassay_insecticide == "pyrethroid") pyrethroids else
    type_of[[e$bioassay_insecticide]]
  # the same paper: first author and, for a published paper, its year (+-1);
  # reports and unpublished data by first author alone
  author <- records$study_author == e$author &
    (is.na(e$ref_year) | abs(records$study_year - e$ref_year) <= 1)
  same_counts <- records$died == e$died & records$mosquito_number == e$n
  keep <- records$insecticide_type %in% types &
    abs(records$year - e$year) <= 5 &
    ((author & d <= 150) | (same_counts & d <= 60))
  if (grepl("funestus", e$species)) keep[] <- FALSE
  if (!any(keep)) return(NULL)
  records[keep, ] %>%
    mutate(row_id = e$row_id, distance_km = d[keep],
           author_match = author[keep], same_counts = same_counts[keep],
           mortality_diff = 100 * died / mosquito_number - e$m)
}))
best <- candidates %>%
  group_by(row_id) %>%
  # same counts and author, then same author with the nearest mortality,
  # then same counts under another citation
  arrange(desc(same_counts & author_match), desc(author_match),
          abs(mortality_diff), distance_km, .by_group = TRUE) %>%
  slice(1) %>%
  ungroup()

# species: is ours compatible with Nash's?
species_compatible <- function(nash, ours) {
  nash <- tolower(nash)
  ours <- tolower(ours)
  case_when(
    is.na(ours) ~ NA,
    grepl("arabiensis", nash) ~ grepl("arabiensis", ours),
    grepl("s\\.s\\.|gambiae$", nash) ~
      grepl("gambiae|coluzzii", ours) & !grepl("arabiensis", ours),
    grepl("s\\.l\\.", nash) ~ grepl("gambiae|coluzzii|arabiensis", ours),
    TRUE ~ NA)
}

comparison <- eht %>%
  left_join(best %>%
              transmute(row_id, data_row, our_study = study,
                        our_citation = citation, our_source = source,
                        our_database = database, our_record_id = record_id,
                        our_site = site, our_latitude = latitude,
                        our_longitude = longitude, distance_km,
                        our_year_start = year_start, our_year_end = year_end,
                        our_year = year, our_month = month,
                        our_insecticide = insecticide_type,
                        our_concentration = concentration,
                        our_test_type = test_type, our_species = species,
                        our_n = mosquito_number, our_died = died,
                        our_mortality = mortality_adjusted,
                        our_n_imputed = n_imputed, author_match, same_counts,
                        in_model, why_not_modelled),
            by = "row_id") %>%
  mutate(
    found = !is.na(data_row),
    n_same = our_n == n,
    died_same = our_died == died,
    mortality_diff_pts = round(our_mortality - m, 1),
    concentration_same = as.numeric(our_concentration) == as.numeric(conc),
    species_ok = species_compatible(species, our_species),
    year_diff = our_year - year,
    site_far = distance_km > 10,
    differs = pmap_chr(list(found, n_same, n_imputed, died_same,
                            mortality_diff_pts, concentration_same,
                            species_ok, year_diff, site_far),
                       function(found, n_same, n_imputed, died_same,
                                mort, conc, sp, dy, far) {
      if (!found) return(NA_character_)
      out <- c(
        if (!isTRUE(n_same)) {
          if (isTRUE(n_imputed)) "n (Nash imputed 50)" else "n"
        },
        if (!isTRUE(died_same) && abs(mort) > 1) "mortality",
        if (isFALSE(conc)) "concentration",
        if (isFALSE(sp)) "species",
        if (!is.na(dy) && dy != 0) "year",
        if (isTRUE(far)) "site")
      paste(out, collapse = ", ")
    }),
    match_status = case_when(
      !found & grepl("funestus", species) ~
        "not in our data (An. funestus; we keep only the An. gambiae complex)",
      !found ~ "not in our data",
      !author_match ~ paste0("same counts under another study (",
                             our_study, ")"),
      differs == "" ~ "same",
      TRUE ~ paste0("differs (", differs, ")")))

write_csv(candidates %>%
            select(row_id, data_row, study, citation, source, site, latitude,
                   longitude, distance_km, year_start, year_end, year,
                   insecticide_type, concentration, test_type, species,
                   mosquito_number, died, mortality_adjusted, author_match,
                   same_counts, mortality_diff, in_model, why_not_modelled),
          file.path(here, "record_candidates.csv"))


# raw databases, for bioassays with no cleaned record -----------------------

missing <- comparison %>% filter(!found | !author_match,
                                 !grepl("funestus", species))
raw_columns <- function(d, map) {
  d <- d[, intersect(map, names(d))]
  names(d) <- names(map)[match(names(d), map)]
  d
}
ir_mapper_map <- c(record_id = "Bioassay ID", citation = "Source 1 citation",
                   site = "Site name", latitude = "Latitude",
                   longitude = "Longitude", year_start = "Start year",
                   year_end = "End year", insecticide_type = "Insecticide tested",
                   concentration = "Concentration (%)",
                   test_type = "Test protocol",
                   mosquito_number = "No. mosquitoes tested",
                   mortality = "Percent mortality", site_type = "Site type")
mtm_map <- c(record_id = "ID", citation = "CITATION", site = "SITE_NAME",
             latitude = "LATITUDE", longitude = "LONGITUDE",
             year_start = "YEAR_START", year_end = "YEAR_END",
             insecticide_type = "INSECTICIDE_TYPE",
             concentration = "INSECTICIDE_CONC", test_type = "TEST_TYPE",
             mosquito_number = "MOSQUITO_NUMBER",
             mortality = "MORTALITY_ADJUSTED", species = "SPECIES")
read_raw <- function() {
  read_extract <- function(file, species) {
    read_csv(file, col_types = cols(.default = "c"),
             na = c("", "NA", "NR", "NF"),
             locale = locale(encoding = "windows-1252")) %>%
      raw_columns(c(ir_mapper_map, species = species))
  }
  bind_rows(
    read_extract("data/raw/2_standard-WHO-susc-test_species.csv", "Species") %>%
      mutate(raw_source = "mapper_dis_species"),
    read_extract("data/raw/1_standard-WHO-susc-test_complex-subgroup.csv",
                 "Complex/Subgroup") %>%
      mutate(raw_source = "mapper_dis_complex"),
    read_extract("data/raw/5_intensity-bioassays_complex-subgroup.csv",
                 "Complex/Subgroup") %>%
      mutate(raw_source = "mapper_int_complex"),
    readxl::read_xlsx(
      "data/raw/MTM_DISCRIMINATING_CONCENTRATION_BIOASSAY_20261005.xlsx",
      sheet = "Data", col_types = "text") %>%
      raw_columns(mtm_map) %>% mutate(raw_source = "mtm_dis"),
    readxl::read_xlsx("data/raw/IR Mapper data August 2022.xlsx",
                      col_types = "text") %>%
      raw_columns(c(citation = "Reference_Name", site = "Locality",
                    latitude = "Latitude", longitude = "Longitude",
                    year_start = "Mosquito_collection_Year_start",
                    year_end = "Mosquito_collection_year_end",
                    species = "Vector_species",
                    insecticide_type = "Chemical_type",
                    concentration = "Insecticide_dosage",
                    test_type = "IR_Test_Method",
                    mosquito_number = "IR_Test_NumExposed",
                    mortality = "IR_Test_mortality")) %>%
      mutate(raw_source = "mapper_source_2022"),
    read_csv("data/raw/VA_FULL_DATA_20250721.csv",
             col_types = cols(.default = "c")) %>%
      filter(insecticide_resistance_data == "phenotypic") %>%
      mutate(citation = paste(author, publication_year, article_title)) %>%
      raw_columns(c(citation = "citation", site = "site",
                    latitude = "latitude_1", longitude = "longitude_1",
                    year_start = "year_start", year_end = "year_end",
                    species = "species", insecticide_type = "insecticide_tested",
                    concentration = "concentration_percent",
                    test_type = "test_protocol",
                    mosquito_number = "mosquitoes_tested_n",
                    mortality = "percent_mortality")) %>%
      mutate(raw_source = "va_new"))
}
raw_hits <- tibble()
if (nrow(missing) > 0) {
  raw <- read_raw() %>%
    mutate(across(c(latitude, longitude, mosquito_number, mortality),
                  ~ suppressWarnings(as.numeric(.x))),
           year_start = suppressWarnings(as.integer(year_start)),
           citation_letters = ascii_letters(citation),
           insecticide_letters = ascii_letters(insecticide_type))
  raw_hits <- bind_rows(lapply(seq_len(nrow(missing)), function(i) {
    e <- missing[i, ]
    xy <- coordinates %>% filter(row_id == e$row_id)
    d <- do.call(pmin, lapply(seq_len(nrow(xy)), function(j) {
      haversine_km(xy$lon[j], xy$lat[j], raw$longitude, raw$latitude)
    }))
    ins <- if (e$bioassay_insecticide == "pyrethroid") "" else
      e$bioassay_insecticide
    keep <- grepl(e$author, raw$citation_letters, fixed = TRUE) &
      grepl(ins, raw$insecticide_letters, fixed = TRUE) &
      (is.na(d) | d <= 150)
    if (!any(keep)) return(NULL)
    raw[keep, ] %>%
      mutate(row_id = e$row_id, distance_km = round(d[keep], 1))
  })) %>%
    select(row_id, raw_source, record_id, citation, site, site_type, latitude,
           longitude, distance_km, year_start, year_end, species,
           insecticide_type, concentration, test_type, mosquito_number,
           mortality)
}
write_csv(raw_hits, file.path(here, "raw_candidates.csv"))
write_csv(comparison %>%
            select(-author, -lon, -lat, -coord_source),
          file.path(here, "record_comparison.csv"))
cat(sprintf("%i bioassays: %s\n", nrow(comparison),
            paste(names(table(sub(" \\(.*", "", comparison$match_status))),
                  table(sub(" \\(.*", "", comparison$match_status)),
                  sep = " ", collapse = "; ")))
cat(sprintf("%i raw candidates for %i bioassays without a cleaned record\n",
            nrow(raw_hits), n_distinct(raw_hits$row_id)))
