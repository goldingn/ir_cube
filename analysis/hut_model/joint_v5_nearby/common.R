# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# joint_v5_nearby: joint_v5's Stan data (hut part unchanged) plus pyrethroid bioassays from the region around each
# located hut site, as joint_v4_nearby (records built there by build_nearby.R, read here). Options as joint_v5/common.R
# plus:
#   nearby_km      radius around each hut site (0: no nearby bioassays, the joint_v5 model)
#   nearby_window  1: only bioassays within +-1 year of an attached population's year; 0: all years
#   loc_slope      1: each nearby location also has its own time slope around the populations' trend
source("/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/joint_v5/common.R")
V5 <- "/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/joint_v5_nearby"
NB <- "/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/joint_v4_nearby"   # read only: nearby/ records
default_opts_v5 <- c(default_opts_v5, list(nearby_km = 0, nearby_window = 0, loc_slope = 0))
run_name_v5_base <- run_name_v5
run_name_v5 <- function(opts) {
  paste0(run_name_v5_base(opts),
         if (opts$nearby_km > 0) paste0("_nb", opts$nearby_km, if (opts$nearby_window == 1) "_yr1" else "_all",
                                        if (opts$loc_slope == 1) "_slope"))
}
populations <- function() {
  trials <- read_csv(file.path(DATA, "trials.csv"), show_col_types = FALSE)
  trials %>% group_by(population) %>% summarise(year = mean(year), site = first(site), .groups = "drop")
}
# Nearby bioassays for one option (joint_v4_nearby/common.R, unchanged). Rule: a bioassay within nearby_km of one or
# more located hut sites (with nearby_window = 1, only sites with a population within 1 year of it) is attached to the
# nearest such site, and there to the population closest to it in time. If several populations remain, the bioassay is
# attached to their mean (an anchor group). Each bioassay enters once. Returns the records with their group.
nearby_records <- function(opts) {
  pops <- populations()
  dist <- read_csv(file.path(NB, "nearby", "distances.csv"), show_col_types = FALSE)   # record x site, <= 200 km
  rec <- read_csv(file.path(NB, "nearby", "records.csv"), show_col_types = FALSE)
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
stan_data_v5_base <- stan_data_v5
stan_data_v5 <- function(opts = default_opts_v5, temper_pyr = 1, temper_pbo = 1, temper_dual = 1) {
  out <- stan_data_v5_base(opts, temper_pyr = temper_pyr, temper_pbo = temper_pbo, temper_dual = temper_dual)
  pops <- populations()   # stan_data's population order
  stopifnot(nrow(pops) == out$P)
  nb <- if (opts$nearby_km > 0) nearby_records(opts) else NULL
  if (is.null(nb) || nrow(nb) == 0) {
    return(c(out, list(NN = 0L, NLOC = 0L, NG = 0L, W_g = matrix(0, 0, nrow(pops)), loc_n = integer(0),
                       grp_n = integer(0), pyr_n = integer(0), year_n = numeric(0), dt_n = numeric(0),
                       N_n = integer(0), X_n = integer(0), rho_n = numeric(0), loc_slope = 0L)))
  }
  rho <- read_csv(file.path(DATA, "bioassays.csv"), show_col_types = FALSE) %>% distinct(insecticide, rho)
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
