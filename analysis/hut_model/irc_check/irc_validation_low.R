# How well the IR cube fits low bioassay mortality: a descriptive summary of
# the repo's existing validation outputs (nothing is refitted or rescored).
#
#   Rscript irc_validation_low.R [out_dir]   (default: validation/ beside this)
#
# Reads (repo, read-only, through work/ symlinks as irc_check.R):
#   outputs/cv_scores.csv              per held-out assay, per model and
#                                      experiment: observed, map (the point
#                                      prediction: the two-stage model's
#                                      posterior mean of ilogit(m + omega +
#                                      xi)), cdf_below, pmf_at (the predictive
#                                      distribution of the observed count:
#                                      beta-binomial at the external rho, the
#                                      two-stage model with fresh u, p, sy)
#   outputs/full_fit_maps_at_assays.csv  the full fit's maps at every modelled
#                                      assay's pixel-year (in sample)
#   data/clean/all_gambiae_complex_data.RDS (via modelled_bioassays())
#
# Writes:
#   low_by_observed.csv   assays grouped by observed mortality (< 10, < 20,
#                         < 30%): mean observed and mapped mortality, and the
#                         shares of assays below / inside / above the 95%
#                         predictive interval. Conditioning on a low observed
#                         value selects assays with negative noise, so even a
#                         calibrated model sits above them and has more than
#                         2.5% below its interval here: read with the next
#   low_by_predicted.csv  the same, grouped by the map prediction (< 20,
#                         < 30%): the selection-free calibration check (mean
#                         observed should equal mean map, coverage 95%)
#   low_in_sample.csv     in-sample maps at modelled assays with observed
#                         mortality < 20% and < 30%
# each by experiment, model, region (all regions and each) and insecticide
# group (pyrethroids, all types).

arguments <- commandArgs(trailingOnly = TRUE)
script_file <- sub("^--file=", "",
                   grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
script_dir <- normalizePath(dirname(script_file))
out_dir <- if (length(arguments) >= 1) arguments[1] else
  file.path(script_dir, "validation")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
out_dir <- normalizePath(out_dir)
setwd(file.path(script_dir, "work"))
pdf(NULL)

suppressMessages({
  source("R/packages.R")
  source("R/functions.R")
  source("R/bioassay_subset.R")
  source("R/validation_scoring.R")
})
invisible(list2env(modelled_bioassays(1995), environment()))

country_region <- df %>% distinct(country_name, region)
stopifnot(!anyDuplicated(country_region$country_name))

scores <- read_csv("outputs/cv_scores.csv", show_col_types = FALSE) %>%
  filter(model %in% c("two_stage", "dynamical", "nearest_neighbour")) %>%
  left_join(country_region, by = "country_name") %>%
  # the forecasting origins are separate experiments, as in cv_summary.csv
  mutate(experiment = ifelse(experiment == "temporal_forecasting",
                             paste0(experiment, "_", fold), experiment)) %>%
  mutate(below95 = cdf_below + pmf_at < 0.025,
         above95 = cdf_below > 0.975,
         cover95 = expected_coverage(cdf_below, pmf_at, 0.95),
         pyrethroid = insecticide_class == "Pyrethroids")
stopifnot(!anyNA(scores$region))

# each grouping for all regions and per region, all types and pyrethroids
expand_groups <- function(d) {
  bind_rows(
    d %>% mutate(region = "All"),
    d
  ) %>%
    { bind_rows(mutate(., types = "All types"),
                filter(., pyrethroid) %>% mutate(types = "Pyrethroids")) }
}

summarise_low <- function(d) {
  d %>%
    summarise(n = n(),
              n_pixels = n_distinct(cell),
              mean_observed = mean(observed),
              mean_map = mean(map),
              median_map = median(map),
              bias = mean(map - observed),
              share_map_above_50 = mean(map > 0.5),
              below95 = mean(below95),
              cover95 = mean(cover95),
              above95 = mean(above95),
              mean_pit = mean(pit),
              .groups = "drop")
}

thresholds <- c(0.1, 0.2, 0.3)
by_observed <- bind_rows(lapply(thresholds, function(t) {
  scores %>%
    filter(observed < t) %>%
    expand_groups() %>%
    group_by(threshold = t, experiment, model, region, types) %>%
    summarise_low()
}))
by_predicted <- bind_rows(lapply(thresholds[-1], function(t) {
  scores %>%
    filter(map < t) %>%
    expand_groups() %>%
    group_by(threshold = t, experiment, model, region, types) %>%
    summarise_low()
}))
write_csv(by_observed, file.path(out_dir, "low_by_observed.csv"))
write_csv(by_predicted, file.path(out_dir, "low_by_predicted.csv"))

in_sample <- df %>%
  left_join(read_csv("outputs/full_fit_maps_at_assays.csv",
                     show_col_types = FALSE),
            by = c("cell", "year", "insecticide_type")) %>%
  mutate(observed = died / mosquito_number,
         pyrethroid = insecticide_class == "Pyrethroids")
stopifnot(!anyNA(in_sample$two_stage))
low_in_sample <- bind_rows(lapply(thresholds, function(t) {
  in_sample %>%
    filter(observed < t) %>%
    expand_groups() %>%
    group_by(threshold = t, region, types) %>%
    summarise(n = n(), n_pixels = n_distinct(cell),
              mean_observed = mean(observed),
              mean_two_stage = mean(two_stage),
              mean_dynamical = mean(dynamical),
              share_two_stage_above_50 = mean(two_stage > 0.5),
              share_dynamical_above_50 = mean(dynamical > 0.5),
              .groups = "drop")
}))
write_csv(low_in_sample, file.path(out_dir, "low_in_sample.csv"))

# printed: pyrethroids, the two models
show <- function(d, ...) {
  d %>%
    filter(types == "Pyrethroids", ...) %>%
    mutate(across(where(is.double), ~ round(.x, 3))) %>%
    as.data.frame() %>%
    print(row.names = FALSE)
}
cat("\n== held out, observed < 20%, pyrethroids\n")
show(by_observed, threshold == 0.2, model != "nearest_neighbour")
cat("\n== held out, map < 20%, pyrethroids\n")
show(by_predicted, threshold == 0.2, model != "nearest_neighbour")
cat("\n== in sample, observed < 20%, pyrethroids\n")
show(low_in_sample, threshold == 0.2)
