# Targets for the fitted-iid check: the 34 comparable Churcher 2024 fit
# bioassays (An. gambiae complex, named insecticide, without trial 34), from
# ../eht_check_churcher/. In sample: those whose record is in our modelled
# data (data_row; the model saw it). Out of sample: the rest, at the EHT's
# coordinates and primary year, with the station pixel: the cell of the
# nearest modelled record of the same type within 10 km (its fitted p, and u
# at the bioassay's year, if that pixel-year has data).
suppressMessages(library(tidyverse))
here <- getwd()
churcher <- file.path(here, "..", "eht_check_churcher")
all <- read_csv(file.path(churcher, "all_bioassays.csv"), show_col_types = FALSE)
final <- read_csv(file.path(churcher, "record_comparison_final.csv"),
                  show_col_types = FALSE)
rows <- read_csv(file.path(churcher, "eht_rows.csv"), show_col_types = FALSE)
targets <- all %>%
  filter(comparable, !grepl("^T34", row_id)) %>%
  select(row_id, insecticide, year, n, m, pit_map = pit_two_stage) %>%
  left_join(rows %>% select(row_id, died, lon, lat, station), by = "row_id") %>%
  left_join(final %>% select(row_id, match_status_final, in_model, our_study,
                             our_n, our_died),
            by = "row_id")
# data_row of our record (record_comparison.csv keeps it)
comparison <- read_csv(file.path(churcher, "record_comparison.csv"),
                       show_col_types = FALSE)
targets <- targets %>%
  left_join(comparison %>% select(row_id, data_row), by = "row_id") %>%
  mutate(in_sample = in_model %in% TRUE &
           !grepl("^not in our data", match_status_final),
         data_row = ifelse(in_sample, data_row, NA))

setwd(file.path(here, "..", "work"))
suppressMessages({
  source("R/packages.R")
  source("R/functions.R")
  source("R/bioassay_subset.R")
})
mask <- rast("data/clean/raster_mask.tif")
records <- readRDS("data/clean/all_gambiae_complex_data.RDS") %>%
  mutate(data_row = row_number())
modelled <- subset_modelled_bioassays(records, mask)
setwd(here)
haversine_km <- function(lon1, lat1, lon2, lat2) {
  to_rad <- pi / 180
  a <- sin((lat2 - lat1) * to_rad / 2) ^ 2 + cos(lat1 * to_rad) *
    cos(lat2 * to_rad) * sin((lon2 - lon1) * to_rad / 2) ^ 2
  2 * 6371 * asin(pmin(1, sqrt(a)))
}
station_pixel <- t(sapply(seq_len(nrow(targets)), function(i) {
  t <- targets[i, ]
  same <- modelled %>% filter(insecticide_type == t$insecticide)
  d <- haversine_km(t$lon, t$lat, same$longitude, same$latitude)
  if (min(d) > 10) return(c(NA, NA))
  c(same$cell[which.min(d)], min(d))
}))
targets <- targets %>%
  mutate(site_cell = cellFromXY(mask, cbind(lon, lat)),
         station_cell = station_pixel[, 1],
         station_km = round(station_pixel[, 2], 1),
         # in sample: our record's cell, year and study
         rec_cell = modelled$cell[match(data_row, modelled$data_row)],
         rec_year = modelled$year[match(data_row, modelled$data_row)],
         rec_study = modelled$study[match(data_row, modelled$data_row)])
write_csv(targets, "targets.csv")
print(targets %>% count(insecticide, in_sample))
print(as.data.frame(targets %>% select(row_id, in_sample, year, rec_year,
                                       site_cell, station_cell, station_km,
                                       rec_cell)))
