# nearby_v2 (stage 1, #75): shared data preparation for the bioassay-only model (nearby_v2.stan).
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
suppressMessages(library(tidyverse))
BASE <- HUT
OUT <- file.path(HUT_OUT, "nearby_v2")   # outputs
DATA <- HUT_DATA   # joint_v4/data_v6 unless HUT_DATA says otherwise (paths.R)
NB <- file.path(BASE, "joint_v4_nearby")
pyrethroids <- c("deltamethrin", "permethrin", "alpha-cypermethrin", "lambda-cyhalothrin")  # first = reference (m = 0)
regions <- c("West of Ghana", "East of Ghana", "Cameroon", "East Africa", "Ethiopia")
region_of_country <- c(Cotedivoire = "West of Ghana", BurkinaFaso = "West of Ghana", Benin = "East of Ghana",
                       Togo = "East of Ghana", Nigeria = "East of Ghana", Cameroon = "Cameroon",
                       Tanzania = "East Africa", Uganda = "East Africa", Kenya = "East Africa", Ethopia = "Ethiopia")

ranges <- tribble(~range, ~km, ~window,
                  "baseline", 0, NA,
                  "10 km, ±1 y", 10, 1, "10 km, ±3 y", 10, 3, "10 km, all years", 10, Inf,
                  "25 km, ±1 y", 25, 1, "25 km, ±3 y", 25, 3, "25 km, all years", 25, Inf,
                  "50 km, ±1 y", 50, 1, "50 km, ±3 y", 50, 3, "50 km, all years", 50, Inf) %>%
  mutate(id = c("base", "r10w1", "r10w3", "r10wall", "r25w1", "r25w3", "r25wall", "r50w1", "r50w3", "r50wall"))

sites_tbl <- function() {
  read_csv(file.path(NB, "sites.csv"), show_col_types = FALSE) %>% filter(!is.na(latitude)) %>%
    transmute(site, label, latitude, longitude,
              region = unname(region_of_country[sub(".*_", "", site)])) %>%
    mutate(r = match(region, regions)) %>% arrange(r, site)
}

# own bioassays at located sites; population year = mean of its trials' years (all populations have one year)
own_bioassays <- function(sites) {
  tr <- read_csv(file.path(DATA, "trials.csv"), show_col_types = FALSE)
  pops <- tr %>% group_by(population) %>% summarise(year = mean(year), site = first(site), .groups = "drop")
  read_csv(file.path(DATA, "bioassays.csv"), show_col_types = FALSE) %>%
    rename(population = trial) %>% left_join(pops, by = "population") %>%
    filter(site %in% sites$site) %>%
    group_by(population, insecticide) %>% mutate(pooled_mort = sum(D) / sum(N)) %>% ungroup() %>%
    mutate(high = pooled_mort >= 0.9, row = row_number())
}

# all hut populations (with or without bioassays) at located sites, for the time windows
all_populations <- function(sites) {
  read_csv(file.path(DATA, "trials.csv"), show_col_types = FALSE) %>% group_by(population) %>%
    summarise(year = mean(year), site = first(site), .groups = "drop") %>% filter(site %in% sites$site)
}

# nearby IR cube bioassays for one range: each goes to the nearest located site within km (ties: all tied sites,
# with equal weights); in windowed ranges it is kept only if within `window` years of some population at its site(s).
# Records the data folder lists in nearby_exclusions.csv (bioassay_audit/data_v7: copies of trial bioassays and other
# tests of the same paper on the same population; Nick, 3-4 Dec 2026) are never used
nearby_for <- function(km, window, sites) {
  if (km == 0) return(NULL)
  dist <- read_csv(file.path(NB, "nearby", "distances.csv"), show_col_types = FALSE)
  rec <- read_csv(file.path(HUT_OUT, "joint_v4_nearby", "nearby", "records.csv"), show_col_types = FALSE)
  excl <- file.path(DATA, "nearby_exclusions.csv")
  if (file.exists(excl)) rec <- rec %>% filter(!rid %in% read_csv(excl, show_col_types = FALSE)$rid)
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

stan_data_for <- function(own, nb, sites, rho_tbl, pops_own, holdout_site = NULL) {
  S <- nrow(sites)
  fit_own <- if (is.null(holdout_site)) own else filter(own, site != holdout_site)
  d <- list(R = length(regions), S = S, r_s = sites$r,
            free_s = as.integer(sites$region != "Ethiopia"),
            I = length(pyrethroids),
            P = nrow(pops_own), site_p = match(pops_own$site, sites$site), t_p = (pops_own$year - 2015) / 10,
            NB = nrow(fit_own), pop_b = match(fit_own$population, pops_own$population),
            pyr_b = match(fit_own$insecticide, pyrethroids), N_b = fit_own$N, X_b = fit_own$N - fit_own$D,
            rho_b = fit_own$rho)
  if (is.null(nb) || nrow(nb) == 0) {
    return(c(d, list(NN = 0L, NLOC = 0L, NG = 0L, W_g = matrix(0, 0, S), grp_n = integer(0), loc_n = integer(0),
                     pyr_n = integer(0), t_n = numeric(0), N_n = integer(0), X_n = integer(0), rho_n = numeric(0))))
  }
  groups <- unique(nb$site_group)
  W <- t(sapply(groups, function(g) {
    s <- str_split(g, ";")[[1]]; w <- numeric(S); w[match(s, sites$site)] <- 1 / length(s); w
  }))
  locs <- unique(nb$cell)
  c(d, list(NN = nrow(nb), NLOC = length(locs), NG = length(groups), W_g = matrix(W, nrow = length(groups)),
            grp_n = match(nb$site_group, groups), loc_n = match(nb$cell, locs),
            pyr_n = match(nb$insecticide, pyrethroids), t_n = (nb$year - 2015) / 10,
            N_n = as.integer(nb$N), X_n = as.integer(nb$N - nb$D),
            rho_n = rho_tbl$rho[match(nb$insecticide, rho_tbl$insecticide)]))
}
