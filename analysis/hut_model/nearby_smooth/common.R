# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# nearby_smooth (stage 1, #75): data for nearby_smooth.stan. Reuses nearby_v2's data preparation (sites, own
# bioassays, nearby attachment) unchanged, and adds the B-spline basis of the monotone site trajectory.
source("/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/nearby_v2/common.R")
OUT_V2 <- OUT
OUT <- file.path(BASE, "nearby_smooth")

# Nearby set used here = nearby_v2's, with two changes (Nick, 3 Dec):
#  1. records in bioassay_audit/data_v7/nearby_exclusions.csv (copies of trial bioassays, or other tests of the same
#     paper on the same population) are dropped;
#  2. rid 10200 (Mosha 2008a, Mabogini 2006 deltamethrin 100/100; wild-caught) is KEPT: build_nearby.R had removed it
#     as an exact-count match to Nash trial 12's own deltamethrin row, so it is restored here from the same raw IR cube
#     rows (ircube_pyrethroid_bioassays_raw.rds, rid = row) with build_nearby.R's columns and haversine distances.
# nearby_v2's nearby_for() is wrapped so every option (monotone and the linear refits) uses this set.
EXCL <- read_csv(file.path(BASE, "bioassay_audit", "data_v7", "nearby_exclusions.csv"), show_col_types = FALSE)$rid
RESTORE <- 10200
restored_records <- function() {
  raw <- readRDS(file.path(NB, "ircube_pyrethroid_bioassays_raw.rds"))
  rec <- raw[RESTORE, ] %>%
    transmute(rid = RESTORE, database, record_id, study, ircube_site = site, country = country_name, latitude,
              longitude, cell, year, insecticide = tolower(insecticide_type), concentration, test_type,
              N = mosquito_number, D = died, n_imputed)
  st <- read_csv(file.path(NB, "sites.csv"), show_col_types = FALSE) %>% filter(!is.na(latitude))
  r <- pi / 180
  dist <- st %>% select(site, s_lat = latitude, s_lon = longitude) %>% cross_join(rec %>% select(rid, latitude, longitude)) %>%
    mutate(a = sin((latitude - s_lat) * r / 2)^2 + cos(s_lat * r) * cos(latitude * r) * sin((longitude - s_lon) * r / 2)^2,
           km = round(2 * 6371 * asin(pmin(1, sqrt(a))), 2)) %>% filter(km <= 200) %>% select(rid, site, km)
  list(rec = rec, dist = dist)
}
# nearby_v2's nearby_for() body with the record and distance tables passed in
nearby_for <- function(km, window, sites) {
  if (km == 0) return(NULL)
  extra <- restored_records()
  dist <- bind_rows(read_csv(file.path(NB, "nearby", "distances.csv"), show_col_types = FALSE), extra$dist)
  rec <- bind_rows(read_csv(file.path(NB, "nearby", "records.csv"), show_col_types = FALSE), extra$rec) %>%
    filter(!rid %in% EXCL)
  pops <- all_populations(sites)
  att <- dist %>% filter(km <= !!km, site %in% sites$site) %>% group_by(rid) %>%
    filter(km == min(km)) %>% summarise(sites = list(sort(unique(site))), km = first(km), .groups = "drop")
  nb <- rec %>% inner_join(att, by = "rid")
  if (is.finite(window)) {
    keep <- map2_lgl(nb$sites, nb$year, function(s, y) any(abs(pops$year[pops$site %in% s] - y) <= window))
    nb <- nb[keep, ]
  }
  nb %>% mutate(site_group = map_chr(sites, paste, collapse = ";"), site_first = map_chr(sites, 1))
}

opts <- tribble(~id, ~range, ~km, ~window,
                "s25wall", "smooth, 25 km, all years", 25, Inf,
                "s10wall", "smooth, 10 km, all years", 10, Inf,
                "s25w3", "smooth, 25 km, ±3 y", 25, 3)

# cubic B-splines on year: boundary knots 1996 and 2024 (the nearby years' range in every option), interior knots
# every 4 years (2000, ..., 2020): K = 10 functions; the same basis for all options
KNOTS <- seq(2000, 2020, 4); BOUND <- c(1996, 2024)
bbasis <- function(y) splines::bs(y, knots = KNOTS, Boundary.knots = BOUND, degree = 3, intercept = TRUE)
greville <- function() { t <- c(rep(BOUND[1], 4), KNOTS, rep(BOUND[2], 4)); sapply(1:(length(t) - 4), function(j) mean(t[j + 1:3])) }

stan_data_smooth <- function(own, nb, sites, rho_tbl, pops_own, holdout_site = NULL) {
  S <- nrow(sites)
  if (is.null(nb) || nrow(nb) == 0) stop("no nearby data")
  years <- sort(unique(c(pops_own$year, nb$year)))
  stopifnot(min(years) >= BOUND[1], max(years) <= BOUND[2])
  B <- unclass(bbasis(years)); B0 <- unclass(bbasis(2015))
  Bc <- B - matrix(B0, nrow(B), ncol(B), byrow = TRUE); attributes(Bc) <- list(dim = dim(B))
  fit_own <- if (is.null(holdout_site)) own else filter(own, site != holdout_site)
  s2 <- map_chr(nb$sites, ~ .x[length(.x)])
  stopifnot(all(lengths(nb$sites) <= 2), all(sites$r[match(nb$site_first, sites$site)] == sites$r[match(s2, sites$site)]))
  locs <- unique(nb$cell)
  list(R = length(regions), S = S, r_s = sites$r, free_s = as.integer(sites$region != "Ethiopia"),
       I = length(pyrethroids), K = ncol(B), dxi = diff(greville()), Y = length(years), Bc = Bc,
       P = nrow(pops_own), site_p = match(pops_own$site, sites$site), yi_p = match(pops_own$year, years),
       NB = nrow(fit_own), pop_b = match(fit_own$population, pops_own$population),
       pyr_b = match(fit_own$insecticide, pyrethroids), N_b = fit_own$N, X_b = fit_own$N - fit_own$D,
       rho_b = fit_own$rho,
       NN = nrow(nb), NLOC = length(locs), s1_n = match(nb$site_first, sites$site), s2_n = match(s2, sites$site),
       yi_n = match(nb$year, years), loc_n = match(nb$cell, locs), pyr_n = match(nb$insecticide, pyrethroids),
       N_n = as.integer(nb$N), X_n = as.integer(nb$N - nb$D),
       rho_n = rho_tbl$rho[match(nb$insecticide, rho_tbl$insecticide)], years = years)
}
