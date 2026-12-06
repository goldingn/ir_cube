# Fig. 5 (#75): the decline (2000-2025 and projected 2025-2030) in the
# effectiveness of pyrethroid-only ITNs across Africa due to IR, its cost to
# the effective coverage of the nets in use, and where pyrethroid-only or
# dual-AI nets are more cost-effective. Effectiveness e(k) is the share of a
# net's clinical cases averted, relative to a pyrethroid-only net against
# susceptible mosquitoes, from our malariasimulation runs with nets from the
# hut-trial model (analysis/hut_model/simulation/: curves.R gives the curves of
# every stratum, prevalence level and hut-model draw, for each region's
# resistance scalings; ratio_panel.R the ratio panel). Each map cell takes the
# prevalence level nearest its PfPR in 2000, and the eight strata (MINT's
# biting and seasonality settings) and the hut-model draws as equally likely
# settings; each cell takes its own region's curves (East: Eastern and
# Southern Africa and Sudan; West and Central: elsewhere), and the panels over
# Africa mix the regions' curves in each band of PfPR by the regions' shares of
# the panel's weights. The break-even, where pyrethroid-only and dual-AI nets
# give the same effective coverage for the same budget, is e*(D) e_d(k)
# (R/net_effectiveness.R).
#
# Two figures:
#   figures/epi_impact.png         single map: A effective coverage, B the
#                                  ratio of dual-AI to pyrethroid-only effective
#                                  coverage, C effectiveness over time, D the
#                                  map averaged over the hut-model posterior
#   figures/epi_impact_pinned.png  two maps: A, B and C stacked, and the maps
#                                  with the hut model pinned at the 10th (D)
#                                  and 90th (E) percentiles of the break-even
#                                  difference
#
# Panels:
#
# Effective coverage, 2000-2025 (the years of net use data): net use times
# effectiveness, summed over three groups of net types
# (R/prep_net_use_pyrethroid.R) and averaged across Africa over the population
# at risk of each year (the year's population times PfPR in 2000), as stacked
# areas: dual-AI nets, PBO nets, then pyrethroid-only nets (LLINs, and
# conventional ITNs counting as 0.25 of an LLIN), each type with its own
# simulated effectiveness against resistance, PBO nets by region. The dotted
# lines are the counterfactual without resistance, every net at its
# effectiveness against susceptible mosquitoes (1 for pyrethroid-only nets);
# the gap between the top line and the stack is the coverage lost to
# resistance
#
# The ratio of dual-AI to pyrethroid-only effective coverage against bioassay
# mortality, at the mean PfPR2-10 in 2000 over the population at risk in 2025
# (ratio_panel())
#
# Effectiveness over time: the effectiveness, relative to a fully susceptible
# population, that a pyrethroid-only LLIN would have for each person at risk,
# whether or not nets are in use there: averaged across Africa over the
# population at risk (population times PfPR, both in 2000, fixed over time),
# with the break-even. In A and C, each cell's effectiveness is the mean of its
# settings' posterior-mean curves
#
# The maps: where pyrethroid-only or dual-AI nets give more effective coverage
# for the same budget in 2025, at the mean delivery cost per net of two mass
# campaigns in Mali (Scates et al. 2020): pyrethroid-only nets where the
# posterior probability that they do, averaged over the cell's settings, is at
# least 0.9, or at least 0.75, and likewise for dual-AI nets, uncertain
# between. The single map averages over the hut-model posterior too (every
# draw a setting); the two maps pin the hut model at the 10th and 90th
# percentiles of the break-even difference, so that their probabilities come
# from the posterior of susceptibility only
#
# C is projected to 2030 from the two-stage model's forecasts
# (compute_epi_impact() also holds net use at its 2025 values after 2025,
# unplotted). The ribbons are credible intervals of the two-stage posterior
# (compute_epi_draws()), the three pyrethroids taken as perfectly correlated,
# and the settings' effectiveness curves as known. The numbers for the text are
# printed after the panels' data.


# load packages and functions
source("R/packages.R")
source("R/functions.R")
source("R/model_covariates.R")
source("R/bioassay_subset.R")
source("R/two_stage_predictions.R")
source("R/figure_cache.R")
# the break-even (net prices and delivery costs)
source("R/net_effectiveness.R")
# the outputs of the hut-model analysis (HUT_OUT): the effectiveness curves
source("analysis/hut_model/paths.R")
fig5_dir <- out_dir("fig5")

# The panels' data are cached in temporary/fig_ento_epi_impact*.rds
# (R/figure_cache.R), so changes to the plots alone rerun in seconds

# years to plot for
years_plot <- 2000:2030

# load admin borders for plotting
borders <- readRDS("data/clean/country_borders.RDS")


# The deterministic parts of the panels: the use of the PBO and dual-AI nets,
# the pyrethroid-only nets' use, and all nets' use, averaged over the
# population at risk of each year; each type's share of net use in 2024; and
# the year of the last net use data. From net use by type (net_type_files),
# PfPR 2000 and population, at the cells with a susceptibility map (all but
# 1e-5 of the population at risk)
compute_epi_impact <- function(years_plot, net_type_files) {
  # write the cubes terra computes to temporary files: held in memory, they
  # peaked at 26 GB; on disk, at 8 GB, for a minute and a half longer
  terraOptions(todisk = TRUE)

  # - IR layers (susceptibility to the pyrethroids used in LLINs), of the
  # two-stage model (R/two_stage_maps.R), for the cells they cover
  ir <- rast(ir_map_files("llin_effective", years_plot))
  names(ir) <- years_plot

  # - net use by type (net_type_files), carried forward from its last year to
  # 2030, which holds both use and the mix of types
  nets_by_type <- lapply(net_type_files, function(file) {
    nets <- rast(file)
    names(nets) <- str_remove(names(nets), "^nets_")
    nets
  })
  latest_nets <- max(as.numeric(names(nets_by_type$pyrethroid)))
  end_year <- max(years_plot)
  nets_by_type <- lapply(nets_by_type, post_pad_cube, end_year)
  stopifnot(all(vapply(nets_by_type, function(nets) {
    identical(names(nets), names(ir))
  }, logical(1))))

  # - MAP PR 2000 baseline
  pr2000 <- rast("data/clean/pfpr_2000.tif")

  # - MAP populations by year (projected to 2030)
  pop <- rast("data/clean/pop_cube.tif")
  names(pop) <- str_remove(names(pop), "^pop_")
  pop_future <- rast("data/clean/pop_cube_future.tif")
  names(pop_future) <- str_remove(names(pop_future), "^pop_")
  pop_all <- c(pop, pop_future)

  # convert a raster layer into spatial weights (pixels sum to 1) to get averages
  # over space
  normalise <- function(x) {
    total <- global(x, "sum", na.rm = TRUE)[1, 1]
    x / total
  }

  # cube of population at risk (potential infected population, in absence of
  # interventions) weights, by year: population times PfPR in 2000
  infection_weights <- sapp(terra::mask(pop_all * pr2000, ir), normalise)

  # Net use averaged across Africa over the population at risk, for each
  # group of net types: the effective coverage if every net were fully
  # effective. If net use was 100% for all populations at risk, this would
  # equal 1. It is lower due to imperfect net coverage (but not due to IR).
  # The nets' effectiveness is applied in compute_epi_draws()
  coverage <- function(x) {
    global(x * infection_weights, fun = "sum", na.rm = TRUE)$sum
  }
  coverage_pyrethroid_use <- coverage(nets_by_type$pyrethroid)
  coverage_pbo <- coverage(nets_by_type$pbo)
  coverage_dual_ai <- coverage(nets_by_type$dual_ai)

  # each type's share of net use in 2024, Africa-wide: the people using a net
  # of the type over the people using any
  use_2024 <- vapply(nets_by_type, function(nets) {
    global(nets[["2024"]] * pop_all[["2024"]], "sum", na.rm = TRUE)$sum
  }, numeric(1))

  list(coverage = tibble(
         year = years_plot,
         pyrethroid_use = coverage_pyrethroid_use,
         pbo = coverage_pbo,
         dual_ai = coverage_dual_ai,
         no_ir = coverage_pyrethroid_use + coverage_pbo + coverage_dual_ai
       ),
       type_shares_2024 = use_2024 / sum(use_2024),
       latest_nets = latest_nets)
}

# The two-stage posterior of llin_effective susceptibility k as the panels
# weight it. The draws are those `map` of R/two_stage_maps.R summarises: 1000
# paired draws of each LLIN pyrethroid's two-stage model
# (R/two_stage_predictions.R), at every cell with a population at risk in any
# year or within the limits of transmission. They are combined with the
# llin_effective weights (llin_weights) as perfectly correlated, as the
# published llin_effective SD map takes them (R/two_stage_maps.R): at each
# cell and year, draw for draw, the weighted sum of the pyrethroids' draws
# sorted (comonotone), put in the order of the weighted sum of their draws as
# drawn, so that each draw keeps that sum's pattern across cells and years.
# Sorting keeps each cell's posterior mean.
#
# Any effectiveness curve e(k) that is linear between the knots k = 0, 0.01,
# ..., 1 is a weighted sum of the hat functions at the knots, with weights
# e(knot), so its sums over cells are those of the hat functions, weighted by
# e(knot) (curve_draws()). Each cell is in the band of its PfPR in 2000
# between prevalence_breaks, for the curves of the band's prevalence level.
# For each draw, band and year, the sums over the band's cells of the hat
# functions of k, weighted:
#   basis_2000  by the population at risk in 2000, for the mean effectiveness
#               (panel C)
#   basis_use   by pyrethroid-only net use times the year's population at
#               risk weights, for their effective coverage (panel A);
#               use_weight the sum of these weights
#   basis_use_pbo, basis_use_dual_ai (and use_weight_pbo,
#               use_weight_dual_ai)  likewise for PBO and dual-AI net use
# and for each cell, its population at risk in 2025, its band, and from its
# 2025 susceptibility: the posterior means of the hat functions at k = 0,
# 0.2, ..., 1, for the mean of any curve linear between them; and the number
# of its draws at or below each knot (below, cells x knots), for its posterior
# probability of exceeding any break-even susceptibility k* (the maps;
# cost_effective_class()), or a mixture of them, by interpolation. So a change
# in the effectiveness curves or in k* needs no rerun. The cells are processed
# in chunks of chunk_size cells, each holding all the draws of its cells; the
# results do not depend on it
compute_epi_draws <- function(years_plot, net_type_files, llin_weights,
                              prevalence_breaks, chunk_size = 1250) {
  terraOptions(todisk = TRUE)
  baseline_year <- 1995
  years_all <- baseline_year:max(years_plot)
  year_index <- match(years_plot, years_all)
  index_2025 <- match(2025, years_plot)

  # the cells, and their weights: population at risk as compute_epi_impact()
  ir <- rast(ir_map_files("llin_effective", years_plot))
  names(ir) <- years_plot
  pr2000 <- rast("data/clean/pfpr_2000.tif")
  pop_all <- c(rast("data/clean/pop_cube.tif"),
               rast("data/clean/pop_cube_future.tif"))
  names(pop_all) <- str_remove(names(pop_all), "^pop_")
  population_at_risk <- terra::mask(pop_all[[as.character(years_plot)]] *
                                      pr2000, ir)
  nets_by_type <- lapply(net_type_files, function(file) {
    nets <- rast(file)
    names(nets) <- str_remove(names(nets), "^nets_")
    post_pad_cube(nets, max(years_plot))[[as.character(years_plot)]]
  })
  selected <- terra::app(population_at_risk, sum, na.rm = TRUE) > 0 |
    !is.na(rast("data/clean/pfpr_water_mask.tif"))
  selected <- terra::mask(selected, ir[["2025"]])
  cells <- which(terra::values(selected, mat = FALSE) == 1)
  country <- as.character(terra::extract(
    rast("data/clean/country_raster.tif"), cells)$country_name)
  cells <- cells[!is.na(country)]
  country <- country[!is.na(country)]
  at_cells <- function(x) {
    values <- as.matrix(terra::extract(x, cells))
    values[is.na(values)] <- 0
    values
  }
  people <- at_cells(population_at_risk)
  stopifnot(isTRUE(all.equal(
    colSums(people),
    global(population_at_risk, "sum", na.rm = TRUE)$sum,
    check.attributes = FALSE)))
  weight_2000 <- people[, "2000"] / sum(people[, "2000"])
  # net use weights by type: cells x years each
  weight_people <- sweep(people, 2, colSums(people), "/")
  weight_use <- lapply(nets_by_type, function(nets) {
    weight_people * at_cells(nets)
  })
  people_2025 <- people[, "2025"]
  map_2025 <- at_cells(ir[["2025"]])[, 1]
  band <- findInterval(at_cells(pr2000)[, 1], prevalence_breaks) + 1
  n_bands <- length(prevalence_breaks) + 1
  rm(people, weight_people, population_at_risk, nets_by_type, selected, ir,
     pop_all, pr2000)

  # the draws of each pyrethroid (the map's: same draws, batches and seeds)
  data <- modelled_bioassays(baseline_year)$df
  setups <- lapply(names(llin_weights), function(type) {
    setup <- two_stage_setup(type, years = years_all, data = data,
                             n_draws = 1000, batch_size = 100,
                             baseline_year = baseline_year)
    # of the fit, the draws need only the meshes and t0 (project_cells(),
    # without noise): the rest, mostly the Hessian's factor, is 0.85 GB a type
    setup$fit <- setup$fit[c("t0", "mesh", "mesh_xi")]
    message(format(Sys.time(), "%H:%M:%S"), " set up ", type)
    setup
  })
  rm(data)
  stopifnot(length(unique(lapply(setups, `[[`, "design"))) == 1,
            length(unique(lapply(setups, `[[`, "batches"))) == 1)
  n_draws <- setups[[1]]$n_draws

  # the columns of x, each sorted; and x with each column's values replaced by
  # those of `sorted`, rank for rank
  column_sort <- function(x) {
    matrix(x[order(col(x), x, method = "radix")], nrow(x))
  }
  by_rank <- function(x, sorted) {
    x[order(col(x), x, method = "radix")] <- sorted
    x
  }

  # the posterior means of the hat functions at k = 0, 0.2, ..., 1 of each
  # cell's 2025 susceptibility, from its draws (draws x cells)
  cell_summary <- function(k_2025) {
    out <- cell_basis(k_2025)
    colnames(out) <- paste0("basis_", seq(0, 100, by = 20))
    out
  }

  # each k (draws x cells) split between its two neighbouring knots, in
  # proportion to its closeness: the knot below (0 to n_knots - 2) and the
  # share of the knot above
  n_knots <- 101
  split_knots <- function(k, n_knots) {
    position <- k * (n_knots - 1)
    lower <- pmin(floor(position), n_knots - 2)
    list(lower = lower, upper_share = position - lower)
  }
  # the sums over each band's cells of the hat functions at the knots, draws
  # x knots x bands x columns of weights (cells x 4), from the cells' bands
  basis_sums <- function(k, weights, band) {
    knots <- split_knots(k, n_knots)
    lower <- knots$lower + n_knots * (band[col(k)] - 1)
    group <- as.integer(c(row(k) + n_draws * lower,
                          row(k) + n_draws * (lower + 1)))
    sums <- rowsum(c(1 - knots$upper_share, knots$upper_share) *
                     weights[c(col(k), col(k)), , drop = FALSE],
                   group, reorder = FALSE)
    out <- matrix(0, n_draws * n_knots * n_bands, ncol(weights))
    out[as.integer(rownames(sums)), ] <- sums
    array(out, c(n_draws, n_knots, n_bands, ncol(weights)))
  }
  # the number of draws at or below each knot (cells x knots)
  knots <- seq(0, 1, length.out = n_knots)
  cell_below <- function(sorted_2025) {
    below <- matrix(vapply(knots, function(knot) colSums(sorted_2025 <= knot),
                           numeric(ncol(sorted_2025))),
                    ncol = n_knots)
    storage.mode(below) <- "integer"
    below
  }
  # the posterior means of the hat functions at k = 0, 0.2, ..., 1 (cells x 6,
  # a matrix also for one cell)
  cell_basis <- function(k) {
    knots <- split_knots(k, 6)
    matrix(sapply(0:5, function(knot) {
      colMeans((knots$lower == knot) * (1 - knots$upper_share) +
                 (knots$lower == knot - 1) * knots$upper_share)
    }), ncol = 6)
  }

  # the sums of a group of cells (rows of the cells above): the draws of all
  # their cells and years, a chunk of cells at a time, then weighted and summed
  group_sums <- function(group) {
    group_cells <- two_stage_cells(setups[[1]], cells[group], country[group])
    chunks <- split(seq_along(group), ceiling(seq_along(group) / chunk_size))
    empty <- array(0, c(n_draws, n_knots, n_bands, length(years_plot)))
    sums <- list(basis_2000 = empty, basis_use = empty, basis_use_pbo = empty,
                 basis_use_dual_ai = empty)
    stats <- vector("list", length(chunks))
    below <- vector("list", length(chunks))
    for (i in seq_along(chunks)) {
      rows <- group[chunks[[i]]]
      chunk <- two_stage_chunk(setups[[1]], group_cells, chunks[[i]])
      # k as drawn, and the weighted sum of the sorted draws
      k <- array(0, c(n_draws, length(rows), length(years_plot)))
      k_sorted <- k
      for (t in seq_along(setups)) {
        k_t <- array(0, dim(k))
        start <- 0
        for (b in seq_along(setups[[t]]$batches)) {
          index <- start + seq_along(setups[[t]]$batches[[b]])
          logit <- two_stage_logit_batch(setups[[t]], b, chunk)$two_stage
          for (j in seq_along(years_plot)) {
            k_t[index, , j] <- plogis(logit[[year_index[j]]])
          }
          start <- max(index)
        }
        k <- k + llin_weights[[t]] * k_t
        for (j in seq_along(years_plot)) {
          k_sorted[, , j] <- k_sorted[, , j] + llin_weights[[t]] *
            column_sort(matrix(k_t[, , j], n_draws))
        }
        rm(k_t)
      }
      for (j in seq_along(years_plot)) {
        k[, , j] <- by_rank(matrix(k[, , j], n_draws),
                            matrix(k_sorted[, , j], n_draws))
      }
      stats[[i]] <- cbind(cell = cells[rows], people_2025 = people_2025[rows],
                          band = band[rows],
                          cell_summary(matrix(k_sorted[, , index_2025],
                                              n_draws)))
      below[[i]] <- cell_below(matrix(k_sorted[, , index_2025], n_draws))
      rm(k_sorted)
      # check: these are the map's draws (their means)
      stopifnot(max(abs(colMeans(matrix(k[, , index_2025], n_draws)) -
                          map_2025[rows])) < 1e-5)
      for (j in seq_along(years_plot)) {
        sums_j <- basis_sums(matrix(k[, , j], n_draws),
                             cbind(weight_2000[rows],
                                   weight_use$pyrethroid[rows, j],
                                   weight_use$pbo[rows, j],
                                   weight_use$dual_ai[rows, j]),
                             band[rows])
        for (w in seq_along(sums)) {
          sums[[w]][, , , j] <- sums[[w]][, , , j] + sums_j[, , , w]
        }
      }
      rm(k, chunk)
      if (i %% 5 == 0) {
        message(format(Sys.time(), "%H:%M:%S"), " cells ", min(group), "-",
                max(group), ": ", i, " of ", length(chunks), " chunks")
      }
    }
    sums$stats <- do.call(rbind, stats)
    sums$below <- do.call(rbind, below)
    sums
  }

  # in one process: 6 h with OpenBLAS (8 threads), 23 GB at peak (forked
  # workers deadlocked on the Linux box, each waiting on a lock held at the
  # fork)
  invisible(gc())
  message(format(Sys.time(), "%H:%M:%S"), " drawing ", length(cells), " cells")
  sums <- group_sums(seq_along(cells))
  list(
    knots = knots,
    basis_2000 = sums$basis_2000,
    basis_use = sums$basis_use,
    basis_use_pbo = sums$basis_use_pbo,
    basis_use_dual_ai = sums$basis_use_dual_ai,
    use_weight = colSums(weight_use$pyrethroid),
    use_weight_pbo = colSums(weight_use$pbo),
    use_weight_dual_ai = colSums(weight_use$dual_ai),
    n_draws = n_draws,
    cells = as_tibble(sums$stats),
    below = sums$below
  )
}

# net use by type (R/prep_net_use_pyrethroid.R): MITN run 06 use times each
# group's share of the net crop in the admin 1 unit. The pyrethroid-only nets
# are the model's (net_use_file(), R/model_covariates.R): LLINs, and
# conventional ITNs counting as 0.25 of an LLIN
net_type_files <- c(pyrethroid = net_use_file(selection_design()),
                    pbo = "data/clean/net_use_pbo_cube.tif",
                    dual_ai = "data/clean/net_use_dual_ai_cube.tif")

epi <- cached_figure_data(
  "temporary/fig_ento_epi_impact.rds", compute_epi_impact,
  args = list(years_plot = years_plot, net_type_files = net_type_files),
  sources = c("R/packages.R", "R/functions.R", "R/model_covariates.R"),
  inputs = c(ir_map_files("llin_effective", years_plot), net_type_files,
             "data/clean/pfpr_2000.tif", "data/clean/pop_cube.tif",
             "data/clean/pop_cube_future.tif")
)

# The effectiveness curves of each region's nets (curves.R): for every
# stratum, prevalence level, hut-model draw and k = 0, 0.01, ..., 1, the
# effectiveness of pyrethroid-only (e), dual-AI (e_d) and PBO nets (e_pbo_east,
# e_pbo_west), relative to a pyrethroid-only net at k = 1
regions <- c("east", "west")
stratum_curves <- lapply(setNames(nm = regions), function(region) {
  curves <- readRDS(file.path(fig5_dir, paste0("curves_", region, ".rds")))
  stopifnot(curves$region == region,
            isTRUE(all.equal(curves$break_even, break_even)))
  mutate(curves$stratum_curves, threshold = break_even * e_d)
})
prevalence_levels <- sort(unique(stratum_curves$east$prevalence))
stopifnot(identical(prevalence_levels,
                    sort(unique(stratum_curves$west$prevalence))))

# the posterior of effectiveness and susceptibility, as the panels weight it
# (6 h in one process; see compute_epi_draws())
llin_weights <- unlist(readRDS("temporary/ingredient_weights.RDS"))
# the bands of PfPR in 2000 nearest each prevalence level, between their
# midpoints
prevalence_breaks <- head(prevalence_levels, -1) + diff(prevalence_levels) / 2
draws <- cached_figure_data(
  "temporary/fig_ento_epi_impact_draws.rds", compute_epi_draws,
  args = list(years_plot = years_plot, net_type_files = net_type_files,
              llin_weights = llin_weights,
              prevalence_breaks = prevalence_breaks),
  sources = c("R/packages.R", "R/functions.R", "R/model_covariates.R",
              "R/bioassay_subset.R", "R/two_stage_predictions.R"),
  inputs = c(ir_map_files("llin_effective", years_plot), net_type_files,
             two_stage_figure_inputs(names(llin_weights)))
)
latest_nets <- epi$latest_nets

# Each region's curves as the points of piecewise linear curves, each stratum
# at each prevalence level a setting (curve_points[[<region><variant>]]):
#   <region>             the posterior-mean curves over the hut-model draws:
#                        effectiveness (e), threshold (the break-even
#                        e*(D) e_d), dual, pbo_east, pbo_west; and the
#                        break-evens of panel C below (threshold_lo,
#                        threshold_hi, threshold_band_lo, threshold_band_hi)
#   <region>_draws       every hut-model draw of every stratum a setting,
#                        equally likely, so that the single map's probability
#                        also averages over the curves' posterior
#   <region>_pinned_<q>  for the two maps: each setting's break-even
#                        difference d(k) = e(k) - e*(D) e_d(k) at a quantile
#                        over the hut-model draws, pointwise in k, so that the
#                        maps' probabilities come from the posterior of
#                        susceptibility only: the 10th percentile (lo) and the
#                        90th (hi); stored as effectiveness d and threshold 0
pinned_quantiles <- c(lo = 0.1, hi = 0.9)
curve_points <- list()
for (region in regions) {
  sc <- stratum_curves[[region]]
  # the posterior-MEAN curves, consistent with A and C's posterior means
  curve_points[[region]] <- sc %>%
    group_by(prevalence, setting = stratum, susceptibility = k) %>%
    summarise(effectiveness = mean(e), threshold = mean(threshold),
              dual = mean(e_d), pbo_east = mean(e_pbo_east),
              pbo_west = mean(e_pbo_west), .groups = "drop")
  curve_points[[paste0(region, "_draws")]] <- sc %>%
    transmute(prevalence, setting = paste(stratum, draw),
              susceptibility = k, effectiveness = e, threshold)
  for (quantile_name in names(pinned_quantiles)) {
    curve_points[[paste0(region, "_pinned_", quantile_name)]] <- sc %>%
      group_by(prevalence, setting = stratum, susceptibility = k) %>%
      summarise(effectiveness = quantile(e - threshold,
                                         pinned_quantiles[[quantile_name]]),
                .groups = "drop") %>%
      mutate(threshold = 0)
  }
  # for the single map's panel C: the break-even's 95% interval, at the 2.5%
  # and 97.5% quantiles of d over the hut-model draws (those of its ratio
  # panel's band), as the pinned break-evens below: threshold_band_<lo|hi> =
  # e(k) - d_q(k), the upper line from the lower quantile of d
  curve_points[[region]] <- curve_points[[region]] %>%
    left_join(sc %>%
                group_by(prevalence, setting = stratum, susceptibility = k) %>%
                summarise(d_upper = quantile(e - threshold, 0.975),
                          d_lower = quantile(e - threshold, 0.025),
                          .groups = "drop"),
              by = c("prevalence", "setting", "susceptibility")) %>%
    mutate(threshold_band_lo = effectiveness - d_upper,
           threshold_band_hi = effectiveness - d_lower) %>%
    select(-d_upper, -d_lower)
  # for the pinned figure's panel C: the break-even at each pinned quantile q,
  # threshold_<lo|hi>(k) = e(k) - d_q(k), with e the posterior-mean
  # effectiveness curve and d_q the pinned break-even difference of the maps,
  # per setting; so where the effectiveness is above it, d_q > 0
  for (quantile_name in names(pinned_quantiles)) {
    pinned <- curve_points[[paste0(region, "_pinned_", quantile_name)]] %>%
      select(prevalence, setting, susceptibility, d = effectiveness)
    curve_points[[region]] <- curve_points[[region]] %>%
      left_join(pinned, by = c("prevalence", "setting", "susceptibility")) %>%
      mutate("threshold_{quantile_name}" := effectiveness - d) %>%
      select(-d)
  }
  stopifnot(!anyNA(curve_points[[region]]))
}

# a set of curves (its column `column`) at k, for each prevalence band: k x
# the band's settings
band_curves <- function(set, k, column = "effectiveness") {
  points <- curve_points[[set]]
  lapply(prevalence_levels, function(level) {
    band <- filter(points, prevalence == level)
    vapply(split(band, band$setting), function(curve) {
      approx(curve$susceptibility, curve[[column]], xout = k)$y
    }, numeric(length(k)))
  })
}

# PBO nets' effectiveness depends on region (East: phi_E; West and Central:
# phi), as do all the nets' through the resistance scalings, but the sums of
# hat functions (compute_epi_draws()) are by band of PfPR only. So each band's
# curve in each year is the mixture of the regions' curves, weighted by the
# band's net use of that type in each region (net use times the year's
# population at risk), or by its population at risk in 2000 (panel C): exact
# where those weights in the two regions share a distribution of k. Regions
# from the UN M49 scheme (country_region_lookup(), R/functions.R): East =
# Eastern Africa, Southern Africa and Sudan; West and Central = the rest
# (Western and Middle Africa; the rest of Northern Africa has almost no
# population at risk). Returns bands x years of the East's share of PBO use
# (0.5 where a band has none), and the cells' regions (each cell's map takes
# its own region's curves)
compute_pbo_region_shares <- function(years_plot, net_type_files, cells,
                                      band, n_bands) {
  terraOptions(todisk = TRUE)
  ir <- rast(ir_map_files("llin_effective", years_plot))
  pr2000 <- rast("data/clean/pfpr_2000.tif")
  pop_all <- c(rast("data/clean/pop_cube.tif"),
               rast("data/clean/pop_cube_future.tif"))
  names(pop_all) <- str_remove(names(pop_all), "^pop_")
  pbo <- rast(net_type_files[["pbo"]])
  names(pbo) <- str_remove(names(pbo), "^nets_")
  pbo <- post_pad_cube(pbo, max(years_plot))[[as.character(years_plot)]]
  at_cells <- function(x) {
    values <- as.matrix(terra::extract(x, cells))
    values[is.na(values)] <- 0
    values
  }
  people <- at_cells(pop_all[[as.character(years_plot)]]) *
    at_cells(pr2000)[, 1] * (at_cells(!is.na(ir)) > 0)
  use <- people * at_cells(pbo)
  country <- as.character(terra::extract(
    rast("data/clean/country_raster.tif"), cells)$country_name)
  regions <- country_region_lookup()
  region <- regions$region[match(country, regions$country_name)]
  east <- region %in% c("Eastern Africa", "Southern Africa") |
    country %in% "Sudan"
  total <- rowsum(use, factor(band, seq_len(n_bands)))
  east_use <- rowsum(use * east, factor(band, seq_len(n_bands)))
  share <- east_use / total
  share[total == 0] <- 0.5
  dimnames(share) <- list(NULL, years_plot)
  list(east_share = share, east = east, use_2025 = use[, "2025"])
}
pbo_regions <- cached_figure_data(
  "temporary/fig_ento_epi_impact_pbo_regions.rds", compute_pbo_region_shares,
  args = list(years_plot = years_plot, net_type_files = net_type_files,
              cells = draws$cells$cell, band = draws$cells$band,
              n_bands = length(prevalence_breaks) + 1),
  sources = c("R/packages.R", "R/functions.R", "R/model_covariates.R"),
  inputs = c(ir_map_files("llin_effective", years_plot), net_type_files,
             "data/clean/pfpr_2000.tif", "data/clean/pop_cube.tif",
             "data/clean/pop_cube_future.tif",
             "data/clean/country_raster.tif",
             "data/raw/UNSD — Methodology.csv")
)

# the same regional shares, in each band and year: of pyrethroid-only and
# dual-AI net use (panel A), and of the population at risk in 2000 (panel C's
# weights, the same in every year; par_2000), from the regions of pbo_regions:
# bands x years each
compute_net_region_shares <- function(years_plot, net_type_files, cells,
                                      band, east, n_bands) {
  terraOptions(todisk = TRUE)
  ir <- rast(ir_map_files("llin_effective", years_plot))
  pr2000 <- rast("data/clean/pfpr_2000.tif")
  pop_all <- c(rast("data/clean/pop_cube.tif"),
               rast("data/clean/pop_cube_future.tif"))
  names(pop_all) <- str_remove(names(pop_all), "^pop_")
  at_cells <- function(x) {
    values <- as.matrix(terra::extract(x, cells))
    values[is.na(values)] <- 0
    values
  }
  people <- at_cells(pop_all[[as.character(years_plot)]]) *
    at_cells(pr2000)[, 1] * (at_cells(!is.na(ir)) > 0)
  shares_of <- function(weight) {
    total <- rowsum(weight, factor(band, seq_len(n_bands)))
    share <- rowsum(weight * east, factor(band, seq_len(n_bands))) / total
    share[total == 0] <- 0.5
    dimnames(share) <- list(NULL, years_plot)
    share
  }
  use_shares <- lapply(net_type_files[c("pyrethroid", "dual_ai")],
                       function(file) {
    nets <- rast(file)
    names(nets) <- str_remove(names(nets), "^nets_")
    nets <- post_pad_cube(nets, max(years_plot))[[as.character(years_plot)]]
    shares_of(people * at_cells(nets))
  })
  par_2000 <- matrix(people[, "2000"], nrow(people), length(years_plot))
  c(use_shares, list(par_2000 = shares_of(par_2000)))
}
net_regions <- cached_figure_data(
  "temporary/fig_ento_epi_impact_net_regions.rds",
  compute_net_region_shares,
  args = list(years_plot = years_plot, net_type_files = net_type_files,
              cells = draws$cells$cell, band = draws$cells$band,
              east = pbo_regions$east,
              n_bands = length(prevalence_breaks) + 1),
  sources = c("R/packages.R", "R/functions.R", "R/model_covariates.R"),
  inputs = c(ir_map_files("llin_effective", years_plot), net_type_files,
             "data/clean/pfpr_2000.tif", "data/clean/pop_cube.tif",
             "data/clean/pop_cube_future.tif")
)

# each draw's sum over cells of a curve, each band's settings averaged, the
# regions' curves of each band mixed by east_share (bands x years), from the
# sums of the hat functions (basis, draws x knots x bands x years;
# compute_epi_draws()): east_column of the East's curves (east_set) and
# west_column of West and Central's (west_set). draws x years
mixed_curve_draws <- function(basis, east_set, west_set, east_column,
                              west_column, east_share) {
  east <- sapply(band_curves(east_set, draws$knots, east_column), rowMeans)
  west <- sapply(band_curves(west_set, draws$knots, west_column), rowMeans)
  `colnames<-`(sapply(seq_along(years_plot), function(j) {
    e_knots <- sweep(east, 2, east_share[, j], "*") +
      sweep(west, 2, 1 - east_share[, j], "*")
    matrix(basis[, , , j], dim(basis)[1]) %*% as.vector(e_knots)
  }), years_plot)
}
# the same for one column of both regions' curves of a variant ("" for the
# posterior-mean curves, or "_pinned_<q>")
curve_draws <- function(basis, east_share, column = "effectiveness",
                        variant = "") {
  mixed_curve_draws(basis, paste0("east", variant), paste0("west", variant),
                    column, column, east_share)
}
# PBO nets: the East's PBO curve mixed with West and Central's by the bands'
# shares of PBO use in each year
pbo_curve_draws <- function(basis) {
  mixed_curve_draws(basis, "east", "west", "pbo_east", "pbo_west",
                    pbo_regions$east_share)
}

# the coverage of a net type without resistance, every net at its curve's
# value at k = 1 (its band's settings averaged): the band's use (the sum of
# its hat functions, the same in every draw) times that value, the regions'
# values mixed as above (PBO: pbo_curve_draws()): a vector over years
no_resistance_coverage <- function(basis, column, east_share = NULL) {
  use <- apply(basis[1, , , , drop = FALSE], c(3, 4), sum)   # bands x years
  at_1 <- function(column, region) {
    sapply(band_curves(region, 1, column), mean)
  }
  if (column == "pbo") {
    e_1 <- at_1("pbo_east", "east") * pbo_regions$east_share +
      at_1("pbo_west", "west") * (1 - pbo_regions$east_share)
  } else {
    e_1 <- at_1(column, "east") * east_share +
      at_1(column, "west") * (1 - east_share)
  }
  colSums(use * e_1)
}

# the credible intervals of the ribbons
interval <- 0.95

# the posterior mean and credible interval of draws x years
posterior_summary <- function(x) {
  tibble(
    year = years_plot,
    mean = colMeans(x),
    lower = apply(x, 2, quantile, (1 - interval) / 2),
    upper = apply(x, 2, quantile, 1 - (1 - interval) / 2)
  )
}

# the data of panels A and C:
#   a  effective coverage by net type, its total and interval, and the
#      counterfactual without IR. Columns: pbo_use and dual_ai_use, their
#      use; pyrethroid, pbo and dual_ai, effective coverage; pbo_no_ir and
#      dual_ai_no_ir, it without resistance
#   b  the effectiveness of a pyrethroid-only net over the population at risk
#      in 2000, and the break-evens there (their posterior means)
stopifnot(isTRUE(all.equal(draws$use_weight, epi$coverage$pyrethroid_use,
                           check.attributes = FALSE, tolerance = 1e-6)),
          isTRUE(all.equal(draws$use_weight_pbo, epi$coverage$pbo,
                           check.attributes = FALSE, tolerance = 1e-6)),
          isTRUE(all.equal(draws$use_weight_dual_ai, epi$coverage$dual_ai,
                           check.attributes = FALSE, tolerance = 1e-6)))
coverage_pyrethroid <- curve_draws(draws$basis_use, net_regions$pyrethroid)
coverage_pbo <- pbo_curve_draws(draws$basis_use_pbo)
coverage_dual <- curve_draws(draws$basis_use_dual_ai, net_regions$dual_ai,
                             "dual")
pbo_no_ir <- no_resistance_coverage(draws$basis_use_pbo, "pbo")
dual_no_ir <- no_resistance_coverage(draws$basis_use_dual_ai, "dual",
                                     net_regions$dual_ai)
coverage_total <- coverage_pyrethroid + coverage_pbo + coverage_dual
panel_data <- list(
  a = epi$coverage %>%
    rename(pbo_use = pbo, dual_ai_use = dual_ai) %>%
    mutate(
      pyrethroid = colMeans(coverage_pyrethroid),
      pbo = colMeans(coverage_pbo),
      dual_ai = colMeans(coverage_dual),
      pbo_no_ir = pbo_no_ir,
      dual_ai_no_ir = dual_no_ir,
      no_ir = pyrethroid_use + pbo_no_ir + dual_ai_no_ir,
      mean = pyrethroid + pbo + dual_ai
    ) %>%
    bind_cols(select(posterior_summary(coverage_total), lower, upper)),
  b = reduce(
    c(paste0("threshold_", names(pinned_quantiles)), "threshold_band_lo",
      "threshold_band_hi"),
    function(b, column) {
      b[[column]] <- colMeans(curve_draws(draws$basis_2000,
                                          net_regions$par_2000, column))
      b
    },
    .init = posterior_summary(curve_draws(draws$basis_2000,
                                          net_regions$par_2000)) %>%
      mutate(threshold = colMeans(curve_draws(draws$basis_2000,
                                              net_regions$par_2000,
                                              "threshold")))
  )
)

# the pinned figure's panel C break-evens at the maps' quantiles: check that
# the effectiveness line minus each is the population-weighted mean of the
# pinned difference d_q in each year (so their signs agree), and the 2025
# values
b <- panel_data$b
cat(sprintf("\nPanel C of the pinned figure in 2025 (%%): effectiveness %.1f",
            100 * b$mean[b$year == 2025]))
for (quantile_name in names(pinned_quantiles)) {
  threshold_q <- b[[paste0("threshold_", quantile_name)]]
  d_mean <- colMeans(curve_draws(draws$basis_2000, net_regions$par_2000,
                                 variant = paste0("_pinned_", quantile_name)))
  stopifnot(max(abs((b$mean - threshold_q) - d_mean)) < 1e-9,
            all(sign(b$mean - threshold_q) == sign(d_mean)))
  cat(sprintf("; break-even at the %.0fth percentile %.1f (mean d %.2f)",
              100 * pinned_quantiles[[quantile_name]],
              100 * threshold_q[b$year == 2025],
              100 * d_mean[years_plot == 2025]))
}
cat("\n")

# The maps: the posterior probability p that pyrethroid-only nets are more
# cost-effective in each cell in 2025, that their effectiveness is above the
# break-even, averaged over its band's settings of its region's curves. From
# each cell's counts of draws at or below the knots k = 0, 0.01, ..., 1
# (compute_epi_draws()), k taken as uniform between knots: the probability of
# each interval between knots, times the share of the interval where the
# curve is above the break-even (their difference linear across it). The
# maps: averaged over the hut-model posterior (variant "_draws"), and pinned
# at its quantiles ("_pinned_lo", "_pinned_hi")
interval_probability <- (draws$below[, -1] -
                           draws$below[, -length(draws$knots)]) /
  draws$n_draws
above_share <- function(e0, e1, e_star) {
  share <- (pmax(e0, e1) - e_star) / abs(e1 - e0)
  share[e0 == e1] <- (e0 > e_star)[e0 == e1]
  pmin(pmax(share, 0), 1)
}
region_probability <- function(set) {
  differences <- map2(band_curves(set, draws$knots),
                      band_curves(set, draws$knots, "threshold"), `-`)
  shares <- sapply(differences, function(d) {
    rowMeans(above_share(d[-nrow(d), , drop = FALSE], d[-1, , drop = FALSE],
                         0))
  })
  band <- draws$cells$band
  (interval_probability %*% shares)[cbind(seq_along(band), band)]
}
cost_effective_probability <- function(variant) {
  if_else(pbo_regions$east, region_probability(paste0("east", variant)),
          region_probability(paste0("west", variant)))
}
# the classes: pyrethroid-only where p is at least `confidence`, or else at
# least `probable`; dual-AI likewise where 1 - p is; uncertain between. The
# map, and the numbers for the text, are within the limits of transmission
# (in_limits)
confidence <- 0.9
probable <- 0.75
class_names <- c("pyrethroid", "pyrethroid_probable", "uncertain",
                 "dual_ai_probable", "dual_ai")
cost_effective_class <- function(variant) {
  p <- cost_effective_probability(variant)
  case_when(p >= confidence ~ 1,
            p >= probable ~ 2,
            1 - p >= confidence ~ 5,
            1 - p >= probable ~ 4,
            .default = 3)
}
limits_mask <- rast("data/clean/pfpr_water_mask.tif")
in_limits <- !is.na(terra::values(limits_mask, mat = FALSE)[draws$cells$cell])
cost_effective_map <- function(variant) {
  classes <- rast(rast("data/clean/raster_mask.tif"))
  classes[draws$cells$cell] <- cost_effective_class(variant)
  levels(classes) <- data.frame(id = seq_along(class_names),
                                band = class_names)
  terra::mask(classes, limits_mask)
}
map_variants <- c(averaged = "_draws", pinned_lo = "_pinned_lo",
                  pinned_hi = "_pinned_hi")


# numbers for the text --------------------------------------------------------

# percentages: a mean with its credible interval
with_interval <- function(mean, lower, upper) {
  sprintf("%.1f [%.1f, %.1f]", 100 * mean, 100 * lower, 100 * upper)
}

cat(sprintf(paste0("\nAfrica-wide effective coverage (%% of the population at",
                   " risk, as panel A; posterior mean [%.0f%% credible",
                   " interval]):\n"), 100 * interval))
panel_data$a %>%
  filter(year %in% c(2017, 2024)) %>%
  mutate(lost = no_ir - mean) %>%
  rowwise() %>%
  mutate(
    text = paste0(
      year, ": pyrethroid-only ", sprintf("%.1f", 100 * pyrethroid),
      ", PBO ", sprintf("%.1f", 100 * pbo),
      ", dual-AI ", sprintf("%.1f", 100 * dual_ai),
      "\n  total ", with_interval(mean, lower, upper),
      "\n  no resistance ", sprintf("%.1f", 100 * no_ir),
      " (PBO ", sprintf("%.1f", 100 * pbo_no_ir),
      ", dual-AI ", sprintf("%.1f", 100 * dual_ai_no_ir), ")",
      "\n  lost to resistance (percentage points) ",
      with_interval(lost, no_ir - upper, no_ir - lower),
      "\n  lost to resistance (% of no resistance) ",
      with_interval(lost / no_ir, 1 - upper / no_ir, 1 - lower / no_ir)
    )
  ) %>%
  pull(text) %>%
  cat(sep = "\n")

cat("\nEffectiveness of a pyrethroid-only LLIN, weighted by the population at",
    "risk in 2000 (%, panel C):\n")
panel_data$b %>%
  filter(year %in% c(2017, 2024, 2030)) %>%
  mutate(text = paste0(year, ": ", with_interval(mean, lower, upper))) %>%
  pull(text) %>%
  cat(sep = "\n")

cat("\nShares of net use in 2024, Africa-wide (% of the people using a net,",
    "conventional ITNs counting 0.25):\n")
cat(sprintf("%s %.1f", names(epi$type_shares_2024),
            100 * epi$type_shares_2024), sep = "\n")

cat("\nDelivery cost per net (USD per net distributed; Scates et al. 2020):",
    sprintf("\n  PPP ratio k %.3f, net cost %s (2016 USD)", ppp_ratio,
            paste(sprintf("%.3f", campaigns$net_2016), collapse = ", ")),
    sprintf("\n  %s: %.2f (2016 USD), %.2f (2026 USD)", campaigns$site,
            campaigns$delivery_2016, campaigns$delivery),
    sprintf("\n  CPI 2026 / 2016: %.4f", inflation), "\n")
cat(sprintf(paste0("Mean of the two sites, D: %.2f (2026 USD); break-even",
                   " effectiveness e*(D): %.4f\n"), delivery, break_even))

# the break-even susceptibility of each region's posterior-mean curves, the
# strata averaged
for (region in regions) {
  k_star <- curve_points[[region]] %>%
    group_by(prevalence, susceptibility) %>%
    summarise(effectiveness = mean(effectiveness),
              threshold = mean(threshold), .groups = "drop") %>%
    group_by(prevalence) %>%
    summarise(k_star = break_even_susceptibility(
      susceptibility, effectiveness - threshold))
  cat("\nBreak-even susceptibility k* (bioassay mortality, %) of the",
      region, "curves (posterior-mean curves, strata averaged), by",
      "prevalence (PfPR2-10, %; none: dual-AI nets more cost-effective at",
      "any k):\n")
  cat(sprintf("%.0f: %s", 100 * k_star$prevalence,
              if_else(k_star$k_star < 1, sprintf("%.1f", 100 * k_star$k_star),
                      "none")), sep = "\n")
}

# the classes' shares of the population at risk in 2025 within the limits of
# transmission, on each map; written for the tornado's check of its baseline
# (analysis/hut_model/simulation/tornado.R)
class_shares <- map_dfr(names(map_variants), function(map) {
  tibble(map = map,
         class = factor(class_names[cost_effective_class(map_variants[[map]])],
                        levels = class_names),
         people = draws$cells$people_2025)[in_limits, ]
}) %>%
  group_by(map, class) %>%
  summarise(people = sum(people), .groups = "drop_last") %>%
  mutate(share = people / sum(people)) %>%
  ungroup() %>%
  complete(map, class, fill = list(people = 0, share = 0))
write_csv(class_shares, file.path(fig5_dir, "class_shares.csv"))
cat(sprintf(paste0("\nClasses of the maps, at posterior probability %.2f",
                   " and %.2f (share: %% of the population at risk in 2025,",
                   " within the limits of transmission):\n"),
            confidence, probable))
class_shares %>%
  mutate(text = sprintf("%s, %s: share %.1f", map, class, 100 * share)) %>%
  pull(text) %>%
  cat(sep = "\n")

# the gain in effective coverage from buying pyrethroid-only instead of dual-AI
# nets with the same budget, where pyrethroid-only nets are more cost-effective
# (their class 1 under one region's curves everywhere): the effective coverage
# they give over the population at risk, relative to that of dual-AI nets,
# (P_dual + D) / (P_pyr + D) sum(e) / sum(e_d) - 1 = sum(e) / sum(e*(D) e_d)
# - 1, both sums linear in the curves, so from each cell's posterior means of
# e(k) and of the break-even, its band's settings averaged, from the posterior
# means of its hat functions at k = 0, 0.2, ..., 1 (exact for the curves, all
# linear between those points)
cell_basis <- as.matrix(select(draws$cells, starts_with("basis_")))
gain <- vapply(paste0(rep(regions, each = 2), c("", "_draws")),
               function(set) {
  pyrethroid_cells <- region_probability(set) >= confidence & in_limits
  cell_mean <- function(column) {
    points <- sapply(band_curves(set, seq(0, 1, by = 0.2), column),
                     rowMeans)
    rowSums(cell_basis * t(points)[draws$cells$band, ])
  }
  people <- draws$cells$people_2025[pyrethroid_cells]
  sum(people * cell_mean("effectiveness")[pyrethroid_cells]) /
    sum(people * cell_mean("threshold")[pyrethroid_cells]) - 1
}, numeric(1))
cat("\nGain in effective coverage from pyrethroid-only nets, where they are",
    "more cost-effective with one region's curves everywhere (% of that from",
    "dual-AI nets; posterior-mean curves, and averaged over the draws):\n")
cat(sprintf("%s: %.1f", names(gain), 100 * gain), sep = "\n")

# check of panel A's mixture of the PBO regions' curves, in 2025: the mean
# effectiveness of PBO nets in use (weighted by PBO use times population at
# risk), with each cell's own region's curve (exact) against the band
# mixture, and with the East's or the West's curve everywhere (bounds); all
# from the cells' posterior-mean hat functions at k = 0, 0.2, ..., 1. The PBO
# curves are the same in both regions' sets
band <- draws$cells$band
cell_curve <- function(column) {
  points <- sapply(band_curves("east", seq(0, 1, by = 0.2), column),
                   rowMeans)
  rowSums(cell_basis * t(points)[band, ])
}
east <- cell_curve("pbo_east")
west <- cell_curve("pbo_west")
share <- pbo_regions$east_share[band, "2025"]
w <- pbo_regions$use_2025 / sum(pbo_regions$use_2025)
cat(sprintf(paste0("\nPBO nets in use in 2025, mean effectiveness (%%): own",
                   " region %.1f; band mixture %.1f; all East %.1f; all West",
                   " %.1f; East share of PBO use %.1f%%\n"),
            100 * sum(w * if_else(pbo_regions$east, east, west)),
            100 * sum(w * (share * east + (1 - share) * west)),
            100 * sum(w * east), 100 * sum(w * west),
            100 * sum(w * pbo_regions$east)))


# the panels ------------------------------------------------------------------

# Effectiveness over time (C)
effectiveness_panel <- function(thresholds = "threshold",
                                y_limits = c(0.6, 1.1),
                                interval_thresholds = character()) {
  panel_b_data <- panel_data$b

  # split into past and future, both including the latest year of data so there is
  # no break in lines or ribbons
  panel_b_data_past <- filter(panel_b_data, year <= latest_nets)
  panel_b_data_future <- filter(panel_b_data, year >= latest_nets)

  panel_b <- ggplot(
    mapping = aes(
      x = year,
      y = mean,
      ymin = lower,
      ymax = upper
    )
  ) +
    scale_y_continuous(
      labels = scales::percent,
      breaks = seq(y_limits[1], y_limits[2], by = 0.1),
      name = "Pyrethroid-only\nLLIN effectiveness"
    ) +
    # zoomed, without dropping the ribbon where it goes outside; to 110%, as
    # the break-even is above 100% while mosquitoes are susceptible
    coord_cartesian(
      ylim = y_limits
    ) +
    # vertical dividing line for past and future, light grey and solid,
    # unlike the break-even line
    geom_vline(
      xintercept = latest_nets,
      colour = grey(0.85)
    ) +
    # past data
    geom_ribbon(
      data = panel_b_data_past,
      fill = "#56B1F7"
    ) +
    geom_line(
      data = panel_b_data_past,
      colour = grey(0.2)
    ) +
    # future projections, at half the alpha; the line solid, as dotted lines
    # are counterfactuals
    geom_ribbon(
      data = panel_b_data_future,
      fill = "#56B1F7",
      alpha = 0.5
    ) +
    geom_line(
      data = panel_b_data_future,
      colour = grey(0.2),
      alpha = 0.5
    ) +
    # the break-even e*(D) e_d(k) at the mean delivery cost, over the same
    # population: above it, pyrethroid-only nets give more effective coverage
    # than dual-AI nets for the same budget
    # (or the break-evens named in thresholds, each so drawn: the pinned
    # figure's two)
    lapply(thresholds, function(column) {
      list(
        geom_line(
          data = panel_b_data_past,
          aes(y = .data[[column]]),
          colour = grey(0.4),
          linetype = 2
        ),
        geom_line(
          data = panel_b_data_future,
          aes(y = .data[[column]]),
          colour = grey(0.4),
          linetype = 2,
          alpha = 0.5
        )
      )
    }) +
    # the break-evens named in interval_thresholds (the single-map figure's
    # 95% interval), dotted as the ratio panel's band-edge drop lines
    lapply(interval_thresholds, function(column) {
      list(
        geom_line(
          data = panel_b_data_past,
          aes(y = .data[[column]]),
          colour = grey(0.4),
          linetype = 3,
          linewidth = 0.3
        ),
        geom_line(
          data = panel_b_data_future,
          aes(y = .data[[column]]),
          colour = grey(0.4),
          linetype = 3,
          linewidth = 0.3,
          alpha = 0.5
        )
      )
    }) +
    # which nets are more cost-effective on either side of the line, in the
    # corners the effectiveness leaves clear: top right above it, bottom left
    # below it; on three lines, so the top one stays clear of the line
    annotate(
      "text",
      x = c(max(years_plot), min(years_plot)),
      y = y_limits[c(2, 1)],
      label = c("Pyrethroid-only\nmore\ncost-effective",
                "Dual-AI\nmore\ncost-effective"),
      hjust = c(1, 0),
      vjust = c(1, 0),
      size = 2.6,
      lineheight = 0.9,
      colour = grey(0.4)
    ) +
    xlab("") +
    theme_minimal() +
    theme(
      panel.grid = element_blank(),
      axis.line = element_line(colour = grey(0.3), linewidth = 0.3),
      axis.ticks = element_line(colour = grey(0.3), linewidth = 0.3)
    )

  panel_b
}


# The ratio of the effective coverage of dual-AI to pyrethroid-only nets,
# e_d(k) / e(k), against bioassay mortality k, at the mean PfPR2-10 in 2000
# over the population at risk in 2025 (about 50%); the spread over the
# hut-model draws (strata averaged, the regions mixed) as a 95% band; the
# break-even 1 / e*(D), above which dual-AI nets are more cost-effective
# (analysis/hut_model/simulation/ratio_panel.R: ratio_quantiles.csv, k, lo95,
# q10, q25, q75, q90, hi95, mean, prevalence; ratio_crossings.csv, quantity
# and value of threshold, prevalence, cross_q10, ..., cross_hi95). Styled as
# panel C. With mean_line (the single-map figure), the posterior mean of the
# ratio as a solid line, the break-even solid, and the drops where the mean
# (dashed, as panel C's break-even) and the 95% band's edges (dotted) cross
# it, with one label at the mean's: its k with the edges' in brackets.
# Otherwise (the pinned figure) the quantiles ratio_quantiles of the ratio as
# dashed lines, those that match its maps (map D's lower quantile q of d is
# the ratio's 1 - q), the break-even dotted, and where each crosses it, a
# dashed line to the x axis labelled with k
ratio_panel <- function(ratio_quantiles = 1 - pinned_quantiles,
                        mean_line = FALSE) {
  columns <- if (mean_line) character() else
    paste0("q", round(100 * ratio_quantiles))
  drop_columns <- if (mean_line) c("mean", "lo95", "hi95") else columns
  quantiles <- read_csv(file.path(fig5_dir, "ratio_quantiles.csv"),
                        show_col_types = FALSE)
  crossings <- read_csv(file.path(fig5_dir, "ratio_crossings.csv"),
                        show_col_types = FALSE)
  threshold <- crossings$value[crossings$quantity == "threshold"]
  stopifnot(isTRUE(all.equal(threshold, 1 / break_even, tolerance = 1e-6)))
  stopifnot(all(columns %in% names(quantiles)),
            all(paste0("cross_", drop_columns) %in% crossings$quantity))
  drops <- crossings %>%
    filter(quantity %in% paste0("cross_", drop_columns), !is.na(value)) %>%
    transmute(k = value, mean = quantity == "cross_mean")
  if (mean_line) {
    cross_at <- function(x) crossings$value[crossings$quantity == x]
    stopifnot(sum(drops$mean) == 1)
    labels <- tibble(k = cross_at("cross_mean"),
                     label = sprintf("%.0f%% (%.0f–%.0f%%)",
                                     100 * k, 100 * cross_at("cross_lo95"),
                                     100 * cross_at("cross_hi95")))
  } else {
    labels <- transmute(drops, k, label = sprintf("%.0f%%", 100 * k))
  }
  ggplot(quantiles, aes(x = k)) +
    geom_ribbon(
      aes(ymin = lo95, ymax = hi95),
      fill = "#B7CDB0",
      alpha = 0.6
    ) +
    # the quantile lines styled as panel C's break-even line
    lapply(columns, function(column) {
      geom_line(aes(y = .data[[column]]), colour = grey(0.4), linetype = 2)
    }) +
    # or the posterior mean, solid, as panel C's
    (if (mean_line) geom_line(aes(y = mean), colour = grey(0.2))) +
    geom_hline(yintercept = threshold, colour = grey(0.4),
               linetype = if (mean_line) 1 else 3) +
    (if (mean_line) {
      list(
        geom_segment(
          data = filter(drops, mean),
          aes(x = k, xend = k, y = threshold, yend = -Inf),
          colour = grey(0.4),
          linetype = 2
        ),
        geom_segment(
          data = filter(drops, !mean),
          aes(x = k, xend = k, y = threshold, yend = -Inf),
          colour = grey(0.4),
          linetype = 3,
          linewidth = 0.3
        ),
        # on white, so the band-edge drop it crosses passes behind it
        geom_label(
          data = labels,
          aes(x = k, y = -Inf, label = label),
          vjust = -0.15,
          hjust = -0.05,
          size = 2.6,
          colour = grey(0.3),
          fill = "white",
          border.colour = NA,
          label.padding = unit(0.05, "lines")
        )
      )
    } else {
      list(
        geom_segment(
          data = drops,
          aes(x = k, xend = k, y = threshold, yend = -Inf),
          colour = grey(0.4),
          linetype = 2,
          linewidth = 0.3
        ),
        geom_text(
          data = labels,
          aes(x = k, y = -Inf, label = label),
          vjust = -0.4,
          hjust = -0.1,
          size = 2.6,
          colour = grey(0.3)
        )
      )
    }) +
    scale_x_continuous(
      labels = scales::percent,
      breaks = c(0, 0.5, 1),
      expand = expansion(mult = c(0, 0.05)),
      name = "Bioassay mortality"
    ) +
    scale_y_continuous(
      name = "Dual-AI /\npyrethroid-only"
    ) +
    coord_cartesian(
      xlim = c(0, 1),
      ylim = c(min(0.9, min(quantiles$lo95)), max(quantiles$hi95)),
      clip = "off"
    ) +
    theme_minimal() +
    theme(
      panel.grid = element_blank(),
      axis.line = element_line(colour = grey(0.3), linewidth = 0.3),
      axis.ticks = element_line(colour = grey(0.3), linewidth = 0.3)
    )
}


# Effective coverage by net type (A): stacked areas of dual-AI, PBO, then
# pyrethroid-only nets, at their posterior means, and the line of the
# counterfactual without resistance above. The gap between the line and the
# top of the stack is the coverage lost to resistance

net_type_labels <- c(pyrethroid = "Pyrethroid-only",
                     pbo = "PBO",
                     dual_ai = "Dual-AI")
# pyrethroid-only nets blue, dual-AI nets maroon, and PBO nets violet, at the
# lightness halfway between them (L* 54), unlike the lighter maroon of panel
# C. None is close to the insecticide colours of the other figures
# (insecticide_colours(), R/functions.R)
dual_ai_col <- "#AE017E"
net_type_cols <- c(pyrethroid = "#56B1F7",
                   pbo = "#8279BE",
                   dual_ai = dual_ai_col)

# panel A
coverage_panel <- function(y_max = 0.55) {
  # the years of net use data only
  panel_a_data <- panel_data$a %>%
    filter(
      year <= latest_nets
    )

  # the bands of the stack, from the bottom
  panel_a_stack <- panel_a_data %>%
    select(year, dual_ai, pbo, pyrethroid) %>%
    pivot_longer(
      cols = -year,
      names_to = "type",
      values_to = "coverage"
    ) %>%
    mutate(
      type = factor(type,
                    levels = c("dual_ai", "pbo", "pyrethroid"))
    ) %>%
    arrange(year, type) %>%
    group_by(year) %>%
    mutate(
      top = cumsum(coverage),
      bottom = top - coverage
    ) %>%
    ungroup()
  panel_a_no_ir <- panel_a_data %>%
    transmute(year, dual_ai = dual_ai_no_ir,
              pbo = dual_ai_no_ir + pbo_no_ir,
              dual_ai_use, pbo_use) %>%
    pivot_longer(c(dual_ai, pbo), names_to = "type", values_to = "top") %>%
    filter(if_else(type == "pbo", pbo_use, dual_ai_use) > 0)

  panel_a <- ggplot(
    mapping = aes(
      x = year
    )
  ) +
    scale_x_continuous(
      breaks = c(2000, 2010, 2020)
    ) +
    scale_y_continuous(
      labels = scales::percent,
      limits = c(0, y_max),
      breaks = seq(0, y_max, by = 0.2),
      name = "Effective coverage"
    ) +
    scale_fill_manual(
      values = net_type_cols,
      labels = net_type_labels,
      breaks = c("pyrethroid", "pbo", "dual_ai"),
      name = NULL
    ) +
    # the stack
    geom_ribbon(
      data = panel_a_stack,
      aes(
        ymin = bottom,
        ymax = top,
        fill = type
      )
    ) +
    # the counterfactual without resistance, dotted: the tops of the dual-AI
    # and PBO bands without resistance (where those nets are in use), and the
    # total for all nets
    geom_line(
      data = panel_a_no_ir,
      aes(
        y = top,
        group = type,
        colour = "No resistance"
      ),
      linetype = 3
    ) +
    geom_line(
      data = panel_a_data,
      aes(
        y = no_ir,
        colour = "No resistance"
      ),
      linetype = 3
    ) +
    scale_colour_manual(
      values = c("No resistance" = "black"),
      name = NULL
    ) +
    xlab("") +
    theme_minimal() +
    theme(
      panel.grid = element_blank(),
      axis.line = element_line(colour = grey(0.3), linewidth = 0.3),
      axis.ticks = element_line(colour = grey(0.3), linewidth = 0.3)
    ) +
    theme(
      legend.position = "inside",
      legend.position.inside = c(0.02, 0.98),
      legend.justification = c(0, 1),
      legend.key.size = unit(0.3, "cm"),
      legend.text = element_text(size = rel(0.7)),
      legend.spacing.y = unit(0, "cm"),
      legend.margin = margin(0, 0, 0, 0)
    ) +
    guides(
      colour = guide_legend(order = 1),
      fill = guide_legend(order = 2)
    )

  panel_a
}

# The maps: the classes of 2025 susceptibility by the more cost-effective net

# grey background for Africa
africa_bg <- geom_sf(data = borders,
                     linewidth = 0,
                     fill = grey(0.75))

border_col <- grey(0.4)

# the colours of panel A's pyrethroid-only and dual-AI nets for the classes
# where they are more cost-effective at probability 0.9; lighter at 0.75: the
# maroon halfway to white, the blue (already light) less, at L* 78 rather
# than 70, so that both stand out alike from the uncertain class, a colour
# halfway between them lightened three quarters of the way to white
pyrethroid_col <- net_type_cols[["pyrethroid"]]
uncertain_col <- colorRampPalette(
  c(colorRampPalette(c(pyrethroid_col, dual_ai_col))(3)[2], "white")
)(5)[4]
band_cols <- c(pyrethroid = pyrethroid_col,
               pyrethroid_probable = "#98C5F4",
               uncertain = uncertain_col,
               dual_ai_probable = colorRampPalette(c(dual_ai_col,
                                                     "white"))(3)[2],
               dual_ai = dual_ai_col)

cost_effective_panel <- function(variant) {
  ggplot() +
    africa_bg +
    geom_spatraster(
      data = cost_effective_map(variant)
    ) +
    geom_sf(data = borders,
            col = border_col,
            linewidth = 0.1,
            fill = "transparent") +
    scale_fill_manual(
      values = band_cols,
      na.value = "transparent",
      guide = "none"
    ) +
    # no padding around Africa, so it fills the panel
    coord_sf(expand = FALSE) +
    theme_ir_maps() +
    theme(
      plot.margin = unit(rep(0, 4), "cm")
    )
}

# panel C's legend, drawn as a plot so that the net types are left-aligned
# and the probabilities right-aligned: the text at the size of the map
# legends' (theme_ir_maps(), 0.7 and 0.8 of 11 pt), in npc of the inset
cost_effective_legend <- function(text_scale = 1) {
  rows <- tibble(
    class = factor(names(band_cols), levels = names(band_cols)),
    y = rev(seq_along(band_cols)),
    type = c("Pyrethroid-only", "", "Uncertain", "", "Dual-AI"),
    probability = c("\u226590%", "\u226575%", "<75%", "\u226575%",
                    "\u226590%")
  )
  ggplot(rows, aes(y = y)) +
    geom_tile(aes(x = 0.93, fill = class), width = 0.14, height = 1) +
    geom_text(aes(x = 0.12, label = type), hjust = 0,
              size = text_scale * 0.7 * 11 / .pt) +
    geom_text(aes(x = 0.83, label = probability), hjust = 1,
              size = text_scale * 0.62 * 11 / .pt, colour = grey(0.4)) +
    annotate("text", x = 1, y = 5.7, label = "Most cost-effective",
             hjust = 1, vjust = 0, size = text_scale * 0.8 * 11 / .pt) +
    scale_fill_manual(values = band_cols, guide = "none") +
    scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
    scale_y_continuous(limits = c(0.5, 6.4), expand = c(0, 0)) +
    coord_cartesian(clip = "off") +
    theme_void() +
    # masking the islet of Annobon, which would sit among the labels
    theme(plot.background = element_rect(fill = "white", colour = NA))
}

# the two-map figure: on the left, coverage (A), the ratio of dual-AI to
# pyrethroid-only effective coverage (B) and effectiveness over time (C)
# stacked, and on the right the two maps with the hut model pinned (D at the
# lower quantile, E at the upper) side by side, the maps' legend in the
# Atlantic of map D. Sizes in inches on the device (at ggsave()'s scale of
# 0.75): each map 4.46 wide; the left panels 1.63 wide, their heights
# (pinned_heights) set so that the left stack fills the maps' height; a
# column of 0.3 between the left panels and map D clears the legend's
# overhang to the left of the map. The legend's place is set so that it has
# the size and place relative to the map that it has in the single-map figure
pinned_heights <- c(1.14, 0.95, 1.14)
pinned_map_width <- 4.46
epi_impact_pinned_figure <- function() {
  # A's axis title next to its axis, as in the single-map figure, not aligned
  # with the panels' below it; A's empty x axis title dropped, so that its
  # space does not separate A from B
  free(coverage_panel() + labs(x = NULL), type = "label", side = "l") +
    # B: the ratio's quantiles that match the maps'
    ratio_panel() +
    # C: the break-evens at the maps' two quantiles in place of the mean's
    # (its y range down to 50%, so that both stay inside); its empty x axis
    # title and bottom margin dropped, so that the maps can reach down to the
    # bottom of its axis labels
    (effectiveness_panel(paste0("threshold_", names(pinned_quantiles)),
                         y_limits = c(0.5, 1.1)) +
       labs(x = NULL) +
       theme(plot.margin = margin(5.5, 5.5, 0, 5.5))) +
    cost_effective_panel("_pinned_lo") +
    inset_element(cost_effective_legend(), left = -0.0716, bottom = 0.1446,
                  right = 0.2713, top = 0.3988, align_to = "panel",
                  ignore_tag = TRUE) +
    cost_effective_panel("_pinned_hi") +
    plot_layout(
      design = "A#DE\nB#DE\nC#DE\n##DE",
      widths = unit(c(1.63, 0.3, pinned_map_width, pinned_map_width), "in"),
      heights = unit(c(pinned_heights, 0), "in")
    ) +
    plot_annotation(
      tag_levels = "A"
    )
}

# the single-map figure: three panels above, each 3.5 by 2.7: coverage (A, its
# y axis to 50%), the ratio with its posterior mean (B) and effectiveness over
# time (C, from 50 to 100%, with the break-even's 95% interval); and the map
# averaged over the hut-model posterior (D) below, 10.5 by 10.5, its legend in
# the Atlantic, scaled with the map (its text 1.5 times as large)
epi_impact_figure <- function() {
  coverage_panel(y_max = 0.5) +
    ratio_panel(mean_line = TRUE) +
    effectiveness_panel(y_limits = c(0.5, 1),
                        interval_thresholds = c("threshold_band_lo",
                                                "threshold_band_hi")) +
    cost_effective_panel("_draws") +
    inset_element(cost_effective_legend(text_scale = 1.5), left = -0.085,
                  bottom = 0.14, right = 0.275, top = 0.405,
                  align_to = "panel", ignore_tag = TRUE) +
    plot_layout(
      design = "ABC\nDDD",
      heights = c(2.7, 10.5)
    ) +
    plot_annotation(
      tag_levels = "A"
    )
}

ggsave(
  filename = "figures/epi_impact.png",
  plot = epi_impact_figure(),
  bg = "white",
  width = 10.5,
  height = 13.2,
  scale = 0.75,
  dpi = 400
)
ggsave(
  filename = "figures/epi_impact_pinned.png",
  plot = epi_impact_pinned_figure(),
  bg = "white",
  width = 16.36,
  height = 6.983,
  scale = 0.75,
  dpi = 400
)
