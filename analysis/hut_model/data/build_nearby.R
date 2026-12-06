# Nearby IR cube bioassays of the located hut sites: the pyrethroid WHO tube tests of the IR cube's modelled bioassay
# set within 25 km of a hut site and within 3 years of a hut population at that site. Writes
# <HUT_OUT>/stan_data/tables/nearby.csv (one row per bioassay, with its site group), which build_stan_data.R reads.
#   Rscript analysis/hut_model/data/build_nearby.R   (from the repository root, after build_tables.R)
# Source: the IR cube's prepared bioassay data (data/clean/all_gambiae_complex_data.RDS, written by
# R/prep_bioassays.R from the licensed MTM, IR Mapper and Vector Atlas data, and data/clean/raster_mask.tif; not in
# git), subset as the IR cube model subsets it (R/bioassay_subset.R: An. gambiae complex, the modal concentration of
# each insecticide, years from 1995, cells inside the mask), restricted to permethrin, deltamethrin,
# alpha-cypermethrin and lambda-cyhalothrin. The data are read under the checkout that holds them: environment variable
# IRC_ROOT, default the repository root. The output holds licensed records: it stays in HUT_OUT.
# Records never used (by rid, the record's row in that pyrethroid subset):
#   decisions/nearby_own_matches.csv  copies of the trials' own bioassays (decision "removed": same place, year,
#                                     insecticide and counts, or the same source paper; near matches decided by hand)
#   decisions/nearby_exclusions.csv   copies of trial bioassays and other tests of the same paper on the same population
# Each bioassay goes to the nearest located site (ties: all tied sites, equal weights; distances to 0.01 km); it is kept
# only if within 3 years of some hut population at its site(s).
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
suppressMessages({library(tidyverse); library(terra)})
source("R/functions.R"); source("R/bioassay_subset.R")
IRC <- file.path(Sys.getenv("IRC_ROOT", "."), "data/clean")
EX <- file.path(HUT, "data/extraction")
DE <- file.path(HUT, "data/decisions")
TAB <- file.path(HUT_OUT, "stan_data", "tables")
KM <- 25; WINDOW <- 3
pyrethroids <- c("permethrin", "deltamethrin", "alpha-cypermethrin", "lambda-cyhalothrin")

cube <- subset_modelled_bioassays(readRDS(file.path(IRC, "all_gambiae_complex_data.RDS")),
                                  rast(file.path(IRC, "raster_mask.tif"))) %>%
  mutate(insecticide = tolower(insecticide_type)) %>%
  filter(insecticide %in% pyrethroids) %>%
  transmute(rid = row_number(), database, record_id, study, latitude, longitude, cell, year, insecticide,
            N = mosquito_number, D = died)
stopifnot(!anyNA(cube$N), !anyNA(cube$D), all(cube$D <= cube$N), all(cube$N > 0))
# records never used; their recorded year and counts guard against a change in the IR cube data
own <- read_csv(file.path(DE, "nearby_own_matches.csv"), show_col_types = FALSE) %>% filter(decision == "removed") %>%
  distinct(rid, year = c_year, N = c_N, D = c_D)
excl <- read_csv(file.path(DE, "nearby_exclusions.csv"), show_col_types = FALSE) %>% select(rid, year, N, D)
drop <- bind_rows(own, excl)
stopifnot(identical(as.data.frame(cube[drop$rid, c("year", "N", "D")] %>% mutate(across(everything(), as.numeric))),
                    as.data.frame(drop %>% select(year, N, D) %>% mutate(across(everything(), as.numeric)))))
cube <- cube %>% filter(!rid %in% drop$rid)

# nearest located site within KM (haversine, Earth radius 6371 km, rounded to 0.01 km)
sites <- read_csv(file.path(EX, "sites.csv"), show_col_types = FALSE) %>% filter(!is.na(latitude))
km_between <- function(lat1, lon1, lat2, lon2) {
  r <- pi / 180
  a <- sin((lat2 - lat1) * r / 2)^2 + cos(lat1 * r) * cos(lat2 * r) * sin((lon2 - lon1) * r / 2)^2
  2 * 6371 * asin(pmin(1, sqrt(a)))
}
att <- sites %>% select(site, s_lat = latitude, s_lon = longitude) %>%
  cross_join(cube %>% select(rid, latitude, longitude)) %>%
  mutate(km = round(km_between(s_lat, s_lon, latitude, longitude), 2)) %>%
  filter(km <= KM) %>% group_by(rid) %>% filter(km == min(km)) %>%
  summarise(sites = list(sort(unique(site))), km = first(km), .groups = "drop")
# within WINDOW years of a hut population at its site(s) (a population's year: the mean of its trials' years)
pops <- read_csv(file.path(TAB, "trials.csv"), show_col_types = FALSE) %>% group_by(population) %>%
  summarise(year = mean(year), site = first(site), .groups = "drop") %>% filter(site %in% sites$site)
nb <- cube %>% inner_join(att, by = "rid")
nb <- nb[map2_lgl(nb$sites, nb$year, function(s, y) any(abs(pops$year[pops$site %in% s] - y) <= WINDOW)), ] %>%
  mutate(site_group = map_chr(sites, paste, collapse = ";")) %>%
  select(rid, database, record_id, study, cell, year, insecticide, N, D, km, site_group)
write_csv(nb, file.path(TAB, "nearby.csv"))
cat("nearby bioassays", nrow(nb), "| cells", n_distinct(nb$cell), "| site groups", n_distinct(nb$site_group), "\n")
