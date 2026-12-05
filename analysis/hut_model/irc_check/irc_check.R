# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# IR cube predictions and nearby bioassay records at given sites and years,
# e.g. experimental hut trial (EHT) sites.
#
#   Rscript irc_check.R predict <sites.csv> <out_dir> [radius_km] [year_window]
#   Rscript irc_check.R prepare <type>
#
# Run with OpenBLAS preloaded, as the repo's two-stage scripts are, e.g.
#   LD_PRELOAD=~/.local/share/r-miniconda/envs/r-reticulate/lib/libopenblas.so.0 \
#     OPENBLAS_NUM_THREADS=3 nice -n 10 Rscript irc_check.R predict sites.csv out
#
# The repo (IRC_REPO, default /home/nick/Dropbox/github/ir_cube) is only read:
# the script runs in work/ beside this file, where R, data, outputs, tmb and
# temporary are symlinks to the repo, so its relative paths resolve and any
# stray file (e.g. Rplots.pdf) lands in work/, not the repo.
#
# sites.csv: columns id, insecticide, lon, lat, year, and optionally n and
# died, the site's own bioassay of its insecticide (one row per site-year;
# expand year ranges before). `insecticide` is matched to the longest
# modelled type name it contains, ignoring case and non-letters (so
# "Deltamethrin+PBO" is Deltamethrin); unmatched values (a net name alone) are
# kept, and the type-specific columns are then NA.
#
# predict writes to out_dir:
#   predictions.csv  per site-year x output (the nine modelled types and
#     llin_effective) x model (two_stage = the published model; dynamical =
#     stage 1 alone): the posterior mean and SD of population bioassay
#     mortality (fraction 0-1) at the site's 2.5' cell, read off the yearly
#     rasters (outputs/two_stage/ir_maps, outputs/ir_maps), and a 95% interval
#     from a beta distribution with that mean and SD (approx_lower/upper). For
#     types whose posterior draws have been cached (`prepare`), also exact
#     quantiles from 1000 paired draws (q025, q500, q975; for llin_effective
#     when its three types are cached) and the 95% predictive interval of one
#     new bioassay of assay_n mosquitoes (new_assay_q025/q975: fresh u, p and
#     sy for the two-stage model, beta-binomial at the type's external rho,
#     as the cross-validation scores held-out bioassays; of the site's n if
#     given, else assay_n = 100: new_assay_n). With died, for the site's
#     insecticide: p_le = P(Y <= died) and p_ge = P(Y >= died) under that
#     predictive distribution (inside its central 95% interval when both
#     exceed 0.025).
#   nearby_records.csv  every record in data/clean/all_gambiae_complex_data.RDS
#     (all types and concentrations) within radius_km (default 50) and
#     year_window years (default 2) of a site-year, with distance, mortality,
#     n, species, citation; in_model (in the modelled subset: modelled type,
#     modal concentration, 1995 on, in the mask) and, for those, the in-sample
#     map values at the record's pixel-year (outputs/full_fit_maps_at_assays.csv).
#   nearby_cv.csv  the cross-validation scores (outputs/cv_scores.csv) of the
#     nearby records that some experiment held out: held-out map prediction,
#     PIT and expected 95% coverage, two-stage and dynamical models.
#   site_summary.csv  per site-year: the nearby records of its insecticide
#     (pooled mortality = sum died / sum tested) beside the model's prediction.
#
# prepare caches the two-stage setup of one type (two_stage_setup(), years
# 1995-2030, 1000 draws in batches of 100: the draws the published maps were
# made from) in cache/ beside this file, without its fit, which predict
# reloads from the repo. Permethrin took 17 minutes and 7.3 GB peak memory
# (2026-11-30, OpenBLAS, 3 threads) and 0.63 GB of disk; Deltamethrin, the
# largest fit, will take more. predict then needs ~8.5 GB while it draws (one
# type at a time; ~1 minute per type for a few sites). Set IRC_DRAWS=false to
# use the rasters only.

arguments <- commandArgs(trailingOnly = TRUE)
step <- arguments[1]
stopifnot(step %in% c("predict", "prepare"))

script_file <- sub("^--file=", "",
                   grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
script_dir <- normalizePath(dirname(script_file))
repo <- Sys.getenv("IRC_REPO", "/home/nick/Dropbox/github/ir_cube")
# predict's paths, resolved before moving to work/
if (step == "predict") {
  sites_file <- arguments[2]
  out_dir <- arguments[3]
  radius_km <- if (length(arguments) >= 4) as.numeric(arguments[4]) else 50
  year_window <- if (length(arguments) >= 5) as.numeric(arguments[5]) else 2
  assay_n <- 100
  stopifnot(!is.na(sites_file), !is.na(out_dir))
  sites_file <- normalizePath(sites_file, mustWork = TRUE)
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  out_dir <- normalizePath(out_dir)
  stopifnot(!startsWith(out_dir, normalizePath(repo)))
}
work_dir <- file.path(script_dir, "work")
cache_dir <- file.path(script_dir, "cache")
dir.create(work_dir, showWarnings = FALSE)
dir.create(cache_dir, showWarnings = FALSE)
for (link in c("R", "data", "outputs", "tmb", "temporary")) {
  target <- file.path(repo, link)
  path <- file.path(work_dir, link)
  if (!file.exists(path)) file.symlink(target, path)
  stopifnot(normalizePath(path) == normalizePath(target))
}
setwd(work_dir)
pdf(NULL)

# the TMB template is compiled into the repo's tmb/ if its object is stale:
# refuse rather than write there
stopifnot("tmb/two_stage_correction.so is older than its .cpp" =
            file.mtime("tmb/two_stage_correction.so") >
            file.mtime("tmb/two_stage_correction.cpp"))

suppressMessages({
  source("R/packages.R")
  source("R/functions.R")
  source("R/bioassay_subset.R")
  source("R/two_stage_predictions.R")
})

baseline_year <- 1995
years_cached <- baseline_year:2030
invisible(list2env(modelled_bioassays(baseline_year), environment()))

cache_file <- function(type) file.path(cache_dir, paste0(type, ".rds"))


# prepare: one type's setup ----------------------------------------------------

if (step == "prepare") {
  type <- arguments[2]
  stopifnot(type %in% types)
  time <- system.time({
    setup <- two_stage_setup(type, years_cached, df)
  })
  setup$fit <- NULL
  saveRDS(setup, cache_file(type))
  report("%s cached in %.0f s; peak memory %.1f GB", type, time[["elapsed"]],
         peak_memory_gb())
  quit(save = "no")
}


# predict ----------------------------------------------------------------------

sites <- read_csv(sites_file, col_types = cols(.default = "c")) %>%
  mutate(across(c(lon, lat), as.numeric),
         across(any_of(c("year", "n", "died")), as.integer))
stopifnot(all(c("id", "insecticide", "lon", "lat", "year") %in% names(sites)),
          !anyNA(sites$lon), !anyNA(sites$lat), !anyNA(sites$year))

# names compared in lower case, letters only
normalise <- function(x) gsub("[^a-z]", "", tolower(x))
llin_types <- names(unlist(readRDS("temporary/ingredient_weights.RDS")))
llin_weights <- unlist(readRDS("temporary/ingredient_weights.RDS"))
type_class <- setNames(classes[classes_index], types)
# the longest modelled type name that `insecticide` contains (so
# "Deltamethrin+PBO" is Deltamethrin, and "alpha-cypermethrin" is
# Alpha-cypermethrin, not Permethrin)
match_type <- function(x) {
  hits <- types[vapply(normalise(types), grepl, logical(1), normalise(x),
                       fixed = TRUE)]
  if (length(hits) == 0) NA_character_ else hits[which.max(nchar(hits))]
}
sites <- sites %>%
  mutate(matched_type = vapply(insecticide, match_type, ""))

# great-circle distance (km)
haversine_km <- function(lon1, lat1, lon2, lat2) {
  to_rad <- pi / 180
  dlat <- (lat2 - lat1) * to_rad
  dlon <- (lon2 - lon1) * to_rad
  a <- sin(dlat / 2) ^ 2 +
    cos(lat1 * to_rad) * cos(lat2 * to_rad) * sin(dlon / 2) ^ 2
  2 * 6371 * asin(pmin(1, sqrt(a)))
}

# the site's mapped cell: its own, or the nearest mapped cell within ~25 km
# when it falls on water or outside the mask (snap_km says how far)
mask <- rast("data/clean/raster_mask.tif")
country_raster <- rast("data/clean/country_raster.tif")
mapped_cell <- function(lon, lat) {
  cell <- cellFromXY(mask, cbind(lon, lat))
  if (is.na(cell)) return(c(cell = NA, snap_km = NA))
  ok <- function(cells) {
    !is.na(terra::extract(mask, cells)[, 1]) &
      !is.na(terra::extract(country_raster, cells)[, 1])
  }
  if (!is.na(cell) && ok(cell)) return(c(cell = cell, snap_km = 0))
  rc <- rowColFromCell(mask, cell)
  window <- expand.grid(row = rc[1] + -6:6, col = rc[2] + -6:6)
  window <- window[window$row >= 1 & window$row <= nrow(mask) &
                     window$col >= 1 & window$col <= ncol(mask), ]
  candidates <- cellFromRowCol(mask, window$row, window$col)
  candidates <- candidates[ok(candidates)]
  if (length(candidates) == 0) return(c(cell = NA, snap_km = NA))
  xy <- xyFromCell(mask, candidates)
  d <- haversine_km(lon, lat, xy[, 1], xy[, 2])
  c(cell = candidates[which.min(d)], snap_km = min(d))
}
located <- t(mapply(mapped_cell, sites$lon, sites$lat))
regions_lookup <- country_region_lookup()
sites <- sites %>%
  mutate(cell = as.integer(located[, "cell"]),
         snap_km = located[, "snap_km"],
         cell_lon = xFromCell(mask, cell),
         cell_lat = yFromCell(mask, cell),
         country = as.character(terra::extract(country_raster,
                                               cell)$country_name),
         region = regions_lookup$region[match(country,
                                               regions_lookup$country_name)],
         in_years = year >= baseline_year & year <= max(years_cached))
if (any(is.na(sites$cell))) {
  warning("no mapped cell within ~25 km of: ",
          paste(sites$id[is.na(sites$cell)], collapse = ", "))
}
if (any(!sites$in_years)) {
  warning("years outside ", baseline_year, "-", max(years_cached),
          " are not predicted: ",
          paste(unique(sites$id[!sites$in_years]), collapse = ", "))
}
predictable <- which(!is.na(sites$cell) & sites$in_years)


# (a1) the mapped posterior mean and SD -------------------------------------

outputs_all <- c(types[order(match(types, insecticides_plot_order))],
                 "llin_effective")
map_dirs <- c(two_stage = "outputs/two_stage/ir_maps",
              dynamical = "outputs/ir_maps")

# a beta distribution's quantiles at a mean and SD (NA if the SD is too
# large for a beta)
beta_quantile <- function(mean, sd, p) {
  k <- mean * (1 - mean) / sd ^ 2 - 1
  ok <- is.finite(k) & k > 0 & mean > 0 & mean < 1
  out <- rep(NA_real_, length(mean))
  out[ok] <- qbeta(p, mean[ok] * k[ok], (1 - mean[ok]) * k[ok])
  out
}

raster_values <- bind_rows(lapply(split(predictable,
                                        sites$year[predictable]),
                                  function(rows) {
  year <- sites$year[rows[1]]
  bind_rows(lapply(names(map_dirs), function(model) {
    bind_rows(lapply(outputs_all, function(output) {
      files <- file.path(map_dirs[[model]], output,
                         sprintf("ir_%i_%s.tif", year,
                                 c("susceptibility", "susceptibility_sd")))
      values <- terra::extract(rast(files), sites$cell[rows])
      tibble(row = rows, model = model, output = output,
             mean = values[, 1], sd = values[, 2])
    }))
  }))
}))

predictions <- raster_values %>%
  mutate(approx_lower = beta_quantile(mean, sd, 0.025),
         approx_upper = beta_quantile(mean, sd, 0.975))


# (a2) exact quantiles from cached draws -------------------------------------

# IRC_DRAWS=false skips them (the rasters alone take seconds)
cached <- types[file.exists(cache_file(types))]
if (identical(tolower(Sys.getenv("IRC_DRAWS", "true")), "false")) {
  cached <- character(0)
}
draw_summaries <- NULL
if (length(cached) > 0 && length(predictable) > 0) {
  rho <- setNames(rho_for_record(tibble(insecticide_type = types),
                                 rho_lookup()), types)
  unique_cells <- unique(sites$cell[predictable])
  cell_country <- sites$country[predictable][match(unique_cells,
                                                   sites$cell[predictable])]
  site_cell <- match(sites$cell[predictable], unique_cells)
  site_year <- as.character(sites$year[predictable])
  identity_weights <- diag(length(unique_cells))
  # per type, draws x site-years of the two-stage model's and the dynamical
  # model's population mortality and of a new assay's
  site_draws <- function(array) {
    sapply(seq_along(predictable), function(i) {
      array[, site_cell[i], site_year[i]]
    })
  }
  draws <- list()
  for (type in cached) {
    report("draws: %s", type)
    setup <- readRDS(cache_file(type))
    setup$fit <- readRDS(file.path(two_stage_maps_dir, type, "fit.rds"))
    population <- two_stage_weighted_draws(setup, unique_cells, cell_country,
                                           identity_weights)
    set.seed(string_seed(paste("irc_check new assay", type)))
    # the repo's noise key reads d$study from a table without it (a new
    # assay is its own study), which tibble warns about
    new <- withCallingHandlers(
      two_stage_weighted_draws(setup, unique_cells, cell_country,
                               identity_weights, noise = TRUE)$two_stage,
      warning = function(w) {
        if (grepl("column: `study`", conditionMessage(w))) {
          invokeRestart("muffleWarning")
        }
      })
    draws[[type]] <- list(two_stage = site_draws(population$two_stage),
                          dynamical = site_draws(population$dynamical),
                          new_two_stage = site_draws(new))
    rm(setup, population, new)
    invisible(gc())
  }
  # llin_effective, draw by draw: the types' setups share their dynamical
  # draws batch for batch; their corrections are separate fits, so are
  # independent given the dynamical draws (the maps' SD instead takes the
  # types' errors as perfectly correlated, its upper bound)
  if (all(llin_types %in% cached)) {
    draws$llin_effective <- lapply(c(two_stage = "two_stage",
                                     dynamical = "dynamical"),
                                   function(model) {
      Reduce(`+`, Map(function(type, w) w * draws[[type]][[model]],
                      llin_types, llin_weights))
    })
  }
  # the new assay's size: the site's own n where given, else assay_n
  size <- if ("n" %in% names(sites)) {
    ifelse(is.na(sites$n[predictable]), assay_n, sites$n[predictable])
  } else {
    rep(assay_n, length(predictable))
  }
  set.seed(string_seed("irc_check beta-binomial"))
  new_assay <- function(p, rho_type) {
    y <- rbetabinom(length(p), rep(size, each = nrow(p)), as.vector(p),
                    rho_type)
    matrix(y, nrow(p)) / matrix(size, nrow(p), ncol(p), byrow = TRUE)
  }
  # where the site gives its own bioassay (died of n) for its insecticide, the
  # predictive probabilities of a count as low or lower, P(Y <= died), and as
  # high or higher, P(Y >= died), under the same beta-binomial mixture; the
  # count is inside the central 95% predictive interval when both exceed 0.025
  observed_tails <- function(p_new, output) {
    out <- tibble(p_le = rep(NA_real_, length(predictable)),
                  p_ge = NA_real_)
    if (!"died" %in% names(sites)) return(out)
    use <- which(sites$matched_type[predictable] %in% output &
                   !is.na(sites$died[predictable]))
    if (length(use) == 0) return(out)
    summary <- ppd_summary(sites$died[predictable][use], size[use],
                           p_new[, use, drop = FALSE], rho[[output]])
    out$p_le[use] <- summary$cdf_below + summary$pmf_at
    out$p_ge[use] <- 1 - summary$cdf_below
    out
  }
  quantiles <- function(x, prefix = "q") {
    q <- apply(x, 2, quantile, c(0.025, 0.5, 0.975), names = FALSE)
    setNames(as.data.frame(t(q)), paste0(prefix, c("025", "500", "975")))
  }
  draw_summaries <- bind_rows(lapply(names(draws), function(output) {
    bind_rows(lapply(c("two_stage", "dynamical"), function(model) {
      x <- draws[[output]][[model]]
      out <- bind_cols(tibble(row = predictable, model = model,
                              output = output, draws_mean = colMeans(x)),
                       quantiles(x))
      if (output %in% types) {
        p_new <- if (model == "two_stage") {
          draws[[output]]$new_two_stage
        } else {
          x
        }
        new_q <- quantiles(new_assay(p_new, rho[[output]]), "new_assay_q")
        out <- bind_cols(out, new_q[c("new_assay_q025", "new_assay_q975")],
                         tibble(new_assay_n = size),
                         observed_tails(p_new, output))
      }
      out
    }))
  }))
  saveRDS(list(sites = sites[predictable, ], draws = draws),
          file.path(out_dir, "draws.rds"))
}

predictions <- predictions %>%
  { if (is.null(draw_summaries)) . else
      left_join(., draw_summaries, by = c("row", "model", "output")) } %>%
  mutate(class = ifelse(output == "llin_effective", "LLIN pyrethroids",
                        type_class[output]))
site_columns <- sites %>%
  mutate(row = row_number()) %>%
  select(row, id, insecticide, matched_type, lon, lat, year, country, region,
         cell, cell_lon, cell_lat, snap_km)
predictions <- site_columns %>%
  inner_join(predictions, by = "row") %>%
  mutate(site_insecticide = output == matched_type) %>%
  select(-row) %>%
  relocate(class, .after = output)
write_csv(predictions, file.path(out_dir, "predictions.csv"))
report("wrote predictions.csv: %i rows (%s cached for draws)",
       nrow(predictions),
       if (length(cached)) paste(cached, collapse = ", ") else "no types")


# (b) nearby records ---------------------------------------------------------

# data_row is the record's row in the cleaned data (record_id is unique only
# within a database); in_model marks the rows the modelled subset keeps
all_records <- readRDS("data/clean/all_gambiae_complex_data.RDS") %>%
  mutate(data_row = row_number(),
         record_cell = cellFromXY(mask, cbind(longitude, latitude)))
modelled_rows <- subset_modelled_bioassays(all_records, mask)$data_row
stopifnot(length(modelled_rows) == nrow(df))
in_sample <- read_csv("outputs/full_fit_maps_at_assays.csv",
                      show_col_types = FALSE) %>%
  rename(insample_dynamical = dynamical, insample_two_stage = two_stage)

nearby <- bind_rows(lapply(seq_len(nrow(sites)), function(i) {
  d <- haversine_km(sites$lon[i], sites$lat[i], all_records$longitude,
                    all_records$latitude)
  keep <- which(d <= radius_km &
                  abs(all_records$year - sites$year[i]) <= year_window)
  if (length(keep) == 0) return(NULL)
  all_records[keep, ] %>%
    mutate(id = sites$id[i], site_year = sites$year[i],
           site_insecticide = sites$insecticide[i],
           distance_km = d[keep],
           year_diff = year - sites$year[i])
}))

if (nrow(nearby) > 0) {
  nearby <- nearby %>%
    mutate(in_model = data_row %in% modelled_rows,
           same_insecticide = insecticide_type ==
             sites$matched_type[match(id, sites$id)]) %>%
    left_join(in_sample, by = c(record_cell = "cell", "year",
                                "insecticide_type")) %>%
    mutate(across(c(insample_dynamical, insample_two_stage),
                  ~ ifelse(in_model, .x, NA_real_))) %>%
    transmute(id, site_year, site_insecticide, distance_km, year_diff,
              data_row, record_id, insecticide_type, insecticide_class, concentration,
              same_insecticide, in_model, year, month, site, latitude,
              longitude, country_name, species, species_complex, test_type,
              mosquito_number, died, mortality = died / mosquito_number,
              mortality_adjusted, n_imputed, insample_two_stage,
              insample_dynamical, study, citation, source, database,
              record_cell) %>%
    arrange(id, site_year, insecticide_type, distance_km, year)

  # the cross-validation scores of these records, where an experiment held
  # them out; matched on the keys the scores carry
  cv <- read_csv("outputs/cv_scores.csv", show_col_types = FALSE) %>%
    filter(model %in% c("two_stage", "dynamical")) %>%
    mutate(cover95 = expected_coverage(cdf_below, pmf_at, 0.95))
  keys <- c("cell", "year", "insecticide_type", "died", "mosquito_number",
            "study")
  nearby_cv <- nearby %>%
    filter(in_model) %>%
    distinct(id, site_year, data_row, record_cell, year, insecticide_type,
             died, mosquito_number, study, distance_km) %>%
    rename(cell = record_cell) %>%
    inner_join(cv %>%
                 group_by(across(all_of(c(keys, "model", "experiment",
                                          "fold")))) %>%
                 summarise(observed = first(observed), map = first(map),
                           pit = first(pit), cover95 = first(cover95),
                           .groups = "drop"),
               by = keys, relationship = "many-to-many") %>%
    select(id, site_year, data_row, distance_km, year, insecticide_type,
           died, mosquito_number, experiment, fold, model, observed,
           cv_map = map, pit, cover95) %>%
    arrange(id, site_year, insecticide_type, data_row, experiment, model)
} else {
  nearby_cv <- tibble()
}
write_csv(nearby, file.path(out_dir, "nearby_records.csv"))
write_csv(nearby_cv, file.path(out_dir, "nearby_cv.csv"))
report("wrote nearby_records.csv (%i rows) and nearby_cv.csv (%i rows)",
       nrow(nearby), nrow(nearby_cv))


# summary per site-year -------------------------------------------------------

same <- if (nrow(nearby) > 0) filter(nearby, same_insecticide) else nearby
summary_records <- if (nrow(same) > 0) {
  same %>%
    group_by(id, site_year) %>%
    summarise(n_records = n(),
              n_in_model = sum(in_model),
              n_tested = sum(mosquito_number),
              pooled_mortality = sum(died) / sum(mosquito_number),
              min_mortality = min(mortality),
              max_mortality = max(mortality),
              record_years = paste(sort(unique(year)), collapse = " "),
              studies = paste(unique(study), collapse = "; "),
              .groups = "drop")
} else {
  tibble(id = character(), site_year = integer())
}
model_columns <- c("mean", "approx_lower", "approx_upper",
                   intersect(c("q025", "q975"), names(predictions)))
site_summary <- predictions %>%
  filter(site_insecticide %in% TRUE) %>%
  select(id, insecticide, year, country, model, all_of(model_columns)) %>%
  pivot_wider(names_from = model, values_from = all_of(model_columns),
              names_glue = "{model}_{.value}") %>%
  left_join(summary_records, by = c("id", year = "site_year"))
write_csv(site_summary, file.path(out_dir, "site_summary.csv"))
report("wrote site_summary.csv")
