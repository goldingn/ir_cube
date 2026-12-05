# Joint posterior draws of the two-stage correction's latent vector, with its
# fitted iid terms, for one insecticide type, at the targets in targets.csv.
#
#   Rscript iid_draws.R <type>     (from eht_check_iid/)
#
# The fitted iid terms u (pixel-year), p (pixel) and sy (study-year) are
# blocks of the correction's latent vector (correction_setup():
# fit$blocks$u, $p, $sy; their levels' keys in fit$iid_levels, in that order).
# The map's draws (two_stage_setup(), correction_node_draws()) are joint
# draws of that whole vector, N(mode_j, H_j^-1) at each CCD point j plus the
# cut-posterior shift for the paired dynamical draw, of which the maps keep
# only omega and xi. This repeats those draws exactly (same seed, draws,
# years 1995-2030 and CCD allocation, so omega and xi are the published
# maps' draws) and also keeps:
#   in sample (targets with data_row): for the training record, m + omega +
#     xi (m its paired dynamical draw at the record, logit_train; omega + xi
#     from its row of fit$A_latent) and its fitted u, p and sy;
#   out of sample: m + omega + xi at the EHT's cell and year
#     (two_stage_logit_batch(), as the maps), and the fitted p of the station
#     pixel (station_cell) and fitted u of that pixel-year, where those levels
#     exist;
#   the levels near the stations: every p, u and sy level of the type's
#     training records within 10 km of a target's station, for the summary;
#   each draw's CCD point, whose SDs (tau, sigma_p, sigma_sy) give fresh draws
#     of absent levels (as cell_noise()).
# Writes iid_draws_<type>.rds. Each type reruns the fit's 81 CCD conditional
# fits: 10-20 minutes and 5-9 GB.

type <- commandArgs(trailingOnly = TRUE)[1]
here <- getwd()
targets <- readr::read_csv("targets.csv", show_col_types = FALSE)
targets <- targets[targets$insecticide == type, ]
stopifnot(nrow(targets) > 0)
setwd(file.path(here, "..", "work"))
stopifnot(file.mtime("tmb/two_stage_correction.so") >
            file.mtime("tmb/two_stage_correction.cpp"))
pdf(NULL)
suppressMessages({
  source("R/packages.R")
  source("R/functions.R")
  source("R/bioassay_subset.R")
  source("R/two_stage_predictions.R")
})
baseline_year <- 1995
years_all <- baseline_year:2030
invisible(list2env(modelled_bioassays(baseline_year), environment()))
mask <- rast("data/clean/raster_mask.tif")
records <- readRDS("data/clean/all_gambiae_complex_data.RDS") %>%
  mutate(data_row = row_number())
modelled <- subset_modelled_bioassays(records, mask)
stopifnot(nrow(modelled) == nrow(df), identical(modelled$cell, df$cell),
          identical(modelled$died, df$died))
df$data_row <- modelled$data_row

k <- match(type, types)
train <- df[df$type_id == k, ]
fit <- readRDS(file.path(two_stage_maps_dir, type, "fit.rds"))
dynamical <- readRDS(file.path(two_stage_maps_dir, type, "dynamical.rds"))
check_two_stage_data(dynamical, df, type)
stopifnot(fit$n_obs == nrow(train))
draws <- thin_draws(matrix(seq_len(nrow(dynamical$logit_train))), 1000)[, 1]
n_draws <- length(draws)
m_train <- dynamical$logit_train[draws, , drop = FALSE]

# keys of the iid terms (correction_iid_terms)
key_u <- function(cell, year) paste(cell, year)
key_p <- function(cell) as.character(cell)
key_sy <- function(study, year) paste(study, year)
level_position <- function(term, key) {
  fit$blocks[[term]][match(key, fit$iid_levels[[term]])]
}
n_fields <- length(fit$blocks$w_omega) + length(fit$blocks$x)

# in sample: training rows of the targets' records
in_targets <- targets[!is.na(targets$data_row), ]
in_rows <- match(in_targets$data_row, train$data_row)
stopifnot(!anyNA(in_rows))
in_pos <- list(
  u = level_position("u", key_u(train$cell[in_rows], train$year[in_rows])),
  p = level_position("p", key_p(train$cell[in_rows])),
  sy = level_position("sy", key_sy(train$study[in_rows], train$year[in_rows])))
stopifnot(!anyNA(unlist(in_pos)))

# out of sample: the station pixel's fitted p and u where they exist
out_targets <- targets[is.na(targets$data_row), ]
out_pos <- list(
  p = level_position("p", key_p(out_targets$station_cell)),
  u = level_position("u", key_u(out_targets$station_cell, out_targets$year)))

# levels near the stations, for the summary
haversine_km <- function(lon1, lat1, lon2, lat2) {
  to_rad <- pi / 180
  a <- sin((lat2 - lat1) * to_rad / 2) ^ 2 + cos(lat1 * to_rad) *
    cos(lat2 * to_rad) * sin((lon2 - lon1) * to_rad / 2) ^ 2
  2 * 6371 * asin(pmin(1, sqrt(a)))
}
stations <- distinct(targets, station, lon, lat)
near <- bind_rows(lapply(seq_len(nrow(stations)), function(i) {
  d <- haversine_km(stations$lon[i], stations$lat[i], train$longitude,
                    train$latitude)
  train[d <= 10, ] %>% mutate(station = stations$station[i])
}))
level_table <- bind_rows(
  near %>% count(station, key = key_p(cell), name = "n_records") %>%
    mutate(term = "p"),
  near %>% count(station, key = key_u(cell, year), name = "n_records") %>%
    mutate(term = "u"),
  near %>% count(station, key = key_sy(study, year), name = "n_records") %>%
    mutate(term = "sy")) %>%
  # records of the whole type at each level, not only near the station
  rowwise() %>%
  mutate(n_records_type = switch(term,
    p = sum(key_p(train$cell) == key),
    u = sum(key_u(train$cell, train$year) == key),
    sy = sum(key_sy(train$study, train$year) == key)),
    position = level_position(term, key)) %>%
  ungroup()
stopifnot(!anyNA(level_table$position))
level_positions <- unique(level_table$position)

# the joint draws -----------------------------------------------------------

# correction_node_draws_at(), unchanged in its random numbers, also returning
# the latent draws
node_draws_latent <- function(fit, years, n_draws, m_draws_train) {
  latent <- sample_latent_deviation(fit$H_chol, length(fit$mode), n_draws) +
    fit$mode
  stopifnot(nrow(m_draws_train) == n_draws,
            ncol(m_draws_train) == fit$n_obs)
  latent <- latent + correction_mode_shift(fit, t(m_draws_train))
  n_xi <- fit$mesh_xi$n
  x <- latent[fit$blocks$x, , drop = FALSE]
  x_year <- function(year) {
    if (year <= fit$t0) return(matrix(0, n_xi, n_draws))
    x[(year - fit$t0 - 1) * n_xi + seq_len(n_xi), , drop = FALSE]
  }
  xi <- list()
  for (year in unique(years[years <= fit$T])) {
    xi[[as.character(year)]] <- x_year(year)
  }
  max_horizon <- max(c(0, years - fit$T))
  if (max_horizon > 0) {
    phi <- fit$hyper$phi
    Q_eta <- matern_precision_r(fit$fem_xi, fit$hyper$kappa_eta,
                                fit$hyper$sigma_eta)
    Q_eta_chol <- Matrix::Cholesky(Matrix::forceSymmetric(Q_eta),
                                   perm = TRUE, LDL = FALSE, super = TRUE)
    xi_t <- x_year(fit$T)
    eta <- xi_t - x_year(fit$T - 1)
    for (h in seq_len(max_horizon)) {
      eta <- phi * eta + sqrt(1 - phi ^ 2) *
        sample_latent_deviation(Q_eta_chol, n_xi, n_draws)
      xi_t <- xi_t + eta
      if ((fit$T + h) %in% years) xi[[as.character(fit$T + h)]] <- xi_t
    }
  }
  list(omega = latent[fit$blocks$w_omega, , drop = FALSE], xi = xi,
       latent = latent)
}

years_out <- sort(unique(out_targets$year))
time <- system.time({
  set.seed(string_seed(paste("two-stage draws", type)))
  point <- ccd_allocation(fit$ccd$weight, n_draws)
  omega <- NULL
  xi_out <- setNames(vector("list", length(years_out)), years_out)
  in_map <- matrix(NA_real_, n_draws, length(in_rows))
  in_iid <- lapply(in_pos, function(x) matrix(NA_real_, n_draws, length(x)))
  out_iid <- lapply(out_pos, function(x) matrix(NA_real_, n_draws, length(x)))
  levels_draws <- matrix(NA_real_, n_draws, length(level_positions))
  A_in <- fit$A_latent[in_rows, seq_len(n_fields), drop = FALSE]
  for_ccd_points(fit, unique(point), function(j, fit_j) {
    use <- which(point == j)
    d <- node_draws_latent(fit_j, years_all, length(use),
                           m_train[use, , drop = FALSE])
    if (is.null(omega)) omega <<- matrix(0, nrow(d$omega), n_draws)
    omega[, use] <<- d$omega
    for (year in names(xi_out)) {
      if (is.null(xi_out[[year]])) {
        xi_out[[year]] <<- matrix(0, nrow(d$xi[[year]]), n_draws)
      }
      xi_out[[year]][, use] <<- d$xi[[year]]
    }
    fields_part <- as.matrix(A_in %*% d$latent[seq_len(n_fields), ,
                                               drop = FALSE])
    in_map[use, ] <<- m_train[use, in_rows, drop = FALSE] + t(fields_part)
    for (term in names(in_pos)) {
      in_iid[[term]][use, ] <<- t(d$latent[in_pos[[term]], , drop = FALSE])
    }
    for (term in names(out_pos)) {
      have <- which(!is.na(out_pos[[term]]))
      if (length(have)) {
        out_iid[[term]][use, have] <<-
          t(d$latent[out_pos[[term]][have], , drop = FALSE])
      }
    }
    levels_draws[use, ] <<- t(d$latent[level_positions, , drop = FALSE])
  })
})
report("%s: joint draws in %.0f s; peak %.1f GB", type, time[["elapsed"]],
       peak_memory_gb())

# out of sample: m + omega + xi at the EHT cells, as the maps --------------
out_map <- matrix(NA_real_, n_draws, nrow(out_targets))
if (nrow(out_targets) > 0) {
  batches <- split(draws, ceiling(seq_along(draws) / 100))
  offset <- cumsum(c(0, lengths(batches)))
  setup <- list(
    type = type, k = match(type, dynamical$parameters$types), fit = fit,
    years = years_out, baseline_year = baseline_year, batches = batches,
    fields = lapply(seq_along(batches), function(b) {
      cols <- offset[b] + seq_along(batches[[b]])
      list(omega = omega[, cols, drop = FALSE],
           xi = lapply(xi_out, function(x) x[, cols, drop = FALSE]),
           point = point[cols])
    }),
    n_draws = n_draws,
    parameters = lapply(batches, subset_draws,
                        parameters = dynamical$parameters),
    logit_init = dynamical$logit_init,
    design = dynamical$parameters$options$selection_columns)
  cells <- unique(out_targets$site_cell)
  country <- as.character(terra::extract(
    rast("data/clean/country_raster.tif"), cells)$country_name)
  chunk <- two_stage_chunk(setup, two_stage_cells(setup, cells, country))
  for (b in seq_along(batches)) {
    index <- offset[b] + seq_along(batches[[b]])
    logit <- two_stage_logit_batch(setup, b, chunk)
    for (i in seq_len(nrow(out_targets))) {
      j <- match(out_targets$year[i], years_out)
      out_map[index, i] <- logit$two_stage[[j]][, match(out_targets$site_cell[i],
                                                        cells)]
    }
  }
}

sds <- tibble(point = point,
              tau = fit$ccd$hyper$tau[point],
              sigma_p = fit$ccd$hyper$sigma_p[point],
              sigma_sy = fit$ccd$hyper$sigma_sy[point])
rho <- rho_for_record(tibble(insecticide_type = type), rho_lookup())
setwd(here)
saveRDS(list(type = type, rho = rho,
             sds = sds,
             in_targets = in_targets %>%
               mutate(rec_died = train$died[in_rows],
                      rec_n = train$mosquito_number[in_rows],
                      rec_key_u = key_u(train$cell[in_rows], train$year[in_rows]),
                      rec_key_p = key_p(train$cell[in_rows]),
                      rec_key_sy = key_sy(train$study[in_rows],
                                          train$year[in_rows])),
             in_map = in_map, in_iid = in_iid,
             out_targets = out_targets %>%
               mutate(key_p = key_p(station_cell),
                      key_u = key_u(station_cell, year)),
             out_map = out_map, out_iid = out_iid,
             levels = level_table,
             levels_draws = levels_draws, level_positions = level_positions),
        sprintf("iid_draws_%s.rds", type))
report("%s saved; peak %.1f GB", type, peak_memory_gb())
