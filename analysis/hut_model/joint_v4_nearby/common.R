# joint_v4_nearby: joint_v4's Stan data (data_v5, hut part unchanged) plus pyrethroid bioassays from the region around
# each located hut site (built by build_nearby.R). Options as key=value arguments, as joint_v4/common.R, plus:
#   nearby_km      radius around each hut site (0: no nearby bioassays, the joint_v4 model)
#   nearby_window  1: only bioassays within +-1 year of an attached population's year; 0: all years
#   loc_slope      1: each nearby location also has its own time slope around the populations' trend
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
suppressMessages({library(tidyverse); library(rstan)})
V4 <- file.path(HUT, "joint_v4")   # read only
NB <- file.path(HUT, "joint_v4_nearby")
DATA <- file.path(V4, "data_v5")
pyrethroids <- c("permethrin", "deltamethrin", "alpha-cypermethrin", "lambda-cyhalothrin")
scenario_flags <- function(s) switch(s, "reversion-only" = c(theta = 0, lambda = 1),
                                     "superiority-only" = c(theta = 1, lambda = 0), free = c(theta = 1, lambda = 1),
                                     churcher = c(theta = 0, lambda = 0))
default_opts <- list(theta_scale_dual = 1.5, concave = 0, drop_pbo = 0, nearby_km = 0, nearby_window = 0,
                     loc_slope = 0)
parse_opts <- function(args) {
  kv <- str_split_fixed(args, "=", 2)
  modifyList(default_opts, setNames(as.list(as.numeric(kv[, 2])), kv[, 1]))
}
run_name <- function(pbo, dual, psi0, opts = default_opts) {
  extra <- unlist(opts)[unlist(opts) != unlist(default_opts)[names(opts)]]
  paste(c("pbo", pbo, "dual", dual, "psi0", psi0, if (length(extra)) paste0(names(extra), extra)), collapse = "_")
}
# labelled options (scenario names, never letters)
option_label <- function(opts) {
  if (opts$nearby_km == 0) return("No nearby data")
  paste0(opts$nearby_km, " km, ", if (opts$nearby_window == 1) "trial year ±1" else "all years",
         if (opts$loc_slope == 1) ", location slopes" else "")
}
populations <- function() {
  trials <- read_csv(file.path(DATA, "trials.csv"), show_col_types = FALSE)
  trials %>% group_by(population) %>% summarise(year = mean(year), site = first(site), .groups = "drop")
}
# Nearby bioassays for one option. Rule: a bioassay within nearby_km of one or more located hut sites (with
# nearby_window = 1, only sites with a population within 1 year of it) is attached to the nearest such site, and there
# to the population closest to it in time. If several populations remain (equally close in time, or two sites at the
# same coordinates), the bioassay is attached to their mean (an anchor group). Each bioassay enters once. Returns the
# records with their group.
nearby_records <- function(opts) {
  pops <- populations()
  dist <- read_csv(file.path(NB, "nearby", "distances.csv"), show_col_types = FALSE)   # record x site, <= 200 km
  rec <- read_csv(file.path(HUT_OUT, "joint_v4_nearby", "nearby", "records.csv"), show_col_types = FALSE)
  cand <- dist %>% filter(km <= opts$nearby_km) %>%
    inner_join(rec %>% select(rid, year), by = "rid") %>%
    inner_join(pops %>% rename(pop_year = year), by = "site", relationship = "many-to-many") %>%
    mutate(gap = abs(year - pop_year))
  if (opts$nearby_window == 1) cand <- filter(cand, gap <= 1)
  att <- cand %>% group_by(rid) %>% filter(km == min(km)) %>% filter(gap == min(gap)) %>%
    summarise(site = paste(sort(unique(site)), collapse = ";"), km = first(km),
              populations = paste(sort(population), collapse = ";"), anchor_year = mean(pop_year), .groups = "drop")
  rec %>% inner_join(att, by = "rid")
}
stan_data <- function(pbo = "free", dual = "free", psi0_free = 1, temper_pyr = 1, temper_pbo = 1,
                      temper_dual = 1, opts = default_opts) {
  arms <- read_csv(file.path(DATA, "arms.csv"), show_col_types = FALSE)
  if (opts$drop_pbo == 1) arms <- filter(arms, type != "pbo")
  bio <- read_csv(file.path(DATA, "bioassays.csv"), show_col_types = FALSE)
  trials <- read_csv(file.path(DATA, "trials.csv"), show_col_types = FALSE)
  if (!"population" %in% names(trials)) trials$population <- trials$trial
  sites <- unique(trials$site)
  pops <- trials %>% group_by(population) %>% summarise(year = mean(year), site = first(site), .groups = "drop")
  pop_of <- function(tr) trials$population[match(tr, trials$trial)]
  treated <- arms$type != "untreated"
  dual_arm <- arms$type == "dual"
  lat <- bind_rows(arms %>% filter(treated) %>% distinct(population = pop_of(trial), pyrethroid),
                   bio %>% distinct(population = pop_of(trial), pyrethroid = insecticide)) %>%
    distinct() %>% arrange(population, pyrethroid)
  lat_id <- function(tr, py) match(paste(pop_of(tr), py), paste(lat$population, lat$pyrethroid))
  ch <- read_csv(file.path(V4, "churcher_scenario.csv"), show_col_types = FALSE)
  out <- list(T = nrow(trials), S = length(sites), site_t = match(trials$site, sites),
       P = nrow(pops), year_p = (pops$year - 2015) / 10, site_p = match(pops$site, sites),
       I = length(pyrethroids), L = nrow(lat), pop_l = match(lat$population, pops$population),
       pyr_l = match(lat$pyrethroid, pyrethroids),
       NB = nrow(bio), lat_b = lat_id(bio$trial, bio$insecticide), N_b = bio$N, X_b = bio$N - bio$D, rho_b = bio$rho,
       A = nrow(arms), type_a = match(arms$type, c("untreated", "pyrethroid", "pbo", "dual")) - 1L,
       trial_a = match(arms$trial, trials$trial),
       lat_a = if_else(treated, lat_id(arms$trial, arms$pyrethroid), 0L), age_a = arms$age_years,
       K = sum(dual_arm), xi_a = if_else(dual_arm, cumsum(dual_arm), 0L),
       n_a = arms$n, has24 = as.integer(!is.na(arms$d24)), has72 = as.integer(!is.na(arms$d72)),
       x24 = as.integer(coalesce(arms$n - arms$d24, 0)), x72 = as.integer(coalesce(arms$n - arms$d72, 0)),
       psi0_free = as.integer(psi0_free),
       theta_free = c(scenario_flags(pbo)[["theta"]], scenario_flags(dual)[["theta"]]),
       lambda_free = c(scenario_flags(pbo)[["lambda"]], scenario_flags(dual)[["lambda"]]),
       theta_scale = c(1.5, opts$theta_scale_dual), concave = as.integer(opts$concave),
       churcher = as.integer(dual == "churcher"), psi1_fix = ch$psi1, gamma_fix = ch$gamma, a_C = ch$a_C,
       b_C = ch$b_C, temper_pyr = temper_pyr, temper_pbo = temper_pbo, temper_dual = temper_dual)
  # nearby bioassays
  nb <- if (opts$nearby_km > 0) nearby_records(opts) else NULL
  if (is.null(nb) || nrow(nb) == 0) {
    return(c(out, list(NN = 0L, NLOC = 0L, NG = 0L, W_g = matrix(0, 0, nrow(pops)), loc_n = integer(0),
                       grp_n = integer(0), pyr_n = integer(0), year_n = numeric(0), dt_n = numeric(0),
                       N_n = integer(0), X_n = integer(0), rho_n = numeric(0), loc_slope = 0L)))
  }
  rho <- bio %>% distinct(insecticide, rho)
  locs <- unique(nb$cell)
  groups <- unique(nb$populations)
  W <- t(sapply(groups, function(g) {
    p <- str_split(g, ";")[[1]]
    w <- numeric(nrow(pops)); w[match(p, pops$population)] <- 1 / length(p); w
  }))
  stopifnot(all(abs(rowSums(W) - 1) < 1e-12))
  c(out, list(NN = nrow(nb), NLOC = length(locs), NG = length(groups), W_g = matrix(W, nrow = length(groups)),
              loc_n = match(nb$cell, locs), grp_n = match(nb$populations, groups),
              pyr_n = match(nb$insecticide, pyrethroids), year_n = (nb$year - 2015) / 10,
              dt_n = (nb$year - nb$anchor_year) / 10, N_n = as.integer(nb$N), X_n = as.integer(nb$N - nb$D),
              rho_n = rho$rho[match(nb$insecticide, rho$insecticide)], loc_slope = as.integer(opts$loc_slope)))
}
