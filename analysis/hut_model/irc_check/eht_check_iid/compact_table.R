# The compact table (compact_table.csv): per bioassay, the observed
# mortality (% (n)), map % (m + omega + xi, posterior mean), the full fitted
# population mortality % (mean [95% CrI]; in sample with the record's fitted
# u, p, sy; out of sample with the station pixel's fitted p and u where they
# exist, fresh otherwise), the 95% interval of one bioassay of n (%), PIT
# map-only (fresh u, p, sy; in sample at our record's cell and year) and with
# the local terms, the fitted terms (logit, posterior mean (SD)) and the
# number of the type's modelled records at that pixel (p_records).
suppressMessages(library(tidyverse))
here <- getwd()
s <- read_csv("iid_scores.csv", show_col_types = FALSE)
t <- read_csv("targets.csv", show_col_types = FALSE)
setwd(file.path(here, "..", "work"))
suppressMessages({
  source("R/packages.R"); source("R/functions.R"); source("R/bioassay_subset.R")
})
modelled <- subset_modelled_bioassays(
  readRDS("data/clean/all_gambiae_complex_data.RDS"),
  rast("data/clean/raster_mask.tif"))
setwd(here)
counts <- modelled %>% count(insecticide_type, cell, name = "p_records")
x <- s %>%
  left_join(t %>% select(row_id, station, rec_cell, station_cell, station_km),
            by = "row_id") %>%
  mutate(pixel = ifelse(set == "in sample", rec_cell, station_cell)) %>%
  left_join(counts, by = c(type = "insecticide_type", pixel = "cell")) %>%
  transmute(row_id, station, set, year = year_used,
            obs_pct = sprintf("%.1f (%i)", m, n), map_pct = round(map_mean),
            fitted_pct = sprintf("%.0f [%.0f-%.0f]", pop_mean, pop_q025,
                                 pop_q975),
            assay_pi_pct = sprintf("%.0f-%.0f", assay_q025, assay_q975),
            pit_map = round(pit_map_record, 2), pit_local = round(pit, 2),
            inside95, p_logit = p, p_records = replace_na(p_records, 0L),
            u_logit = u, sy_logit = sy, m) %>%
  arrange(set, station)
write_csv(x %>% select(-m), "compact_table.csv")
options(width = 250)
print(as.data.frame(x %>% filter(m < 30) %>% select(-m)), right = FALSE)
