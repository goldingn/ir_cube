# ITN access at each survey round of the 13 PMI durability-monitoring (DM)
# sites, back-cast to the time of the mass campaign with the IR cube net
# retention curve.
#
# Access (RBM MERG / DHS): share of the de facto population that could sleep
# under an ITN if each ITN were used by up to two people:
#   access = sum_h n_h * min(1, 2 * itn_h / n_h) / sum_h n_h,
# itn_h = household-file nitn, n_h = de facto members (individual-file rows
# with stay = 1/Yes). Survey weights (where present) multiply n_h.
# Households absent from their round's individual file (all of most m12 and
# m24 rounds, which have none) take n_h from the same household's nearest
# round that lists it (households are followed as a cohort; hhid links
# rounds); size_source says which.
#
# Retention: compact sigmoid S(t) = exp(k - k / (1 - (t / tau)^2)), t < tau,
# t in years, k = 20, half-life 2.5 y: tau = 2.5 / sqrt(log 2 / (k + log 2)).
# Back-cast, household level: itn_h / S(t_h), t_h = the household's months
# since the campaign (round mean where missing), then access as above.
# Back-cast, population level: min(1, access / S(round mean months)).
#
# Some raw rows hold an unquoted date such as "October 8, 2018" whose comma
# shifts every later column (Niger baseline household file); the comma is
# removed before parsing.
#
# Usage: Rscript dm_access_backcast.R <durability data dir> <output dir>

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(purrr)
  library(stringr)
  library(tidyr)
})

args <- commandArgs(trailingOnly = TRUE)
dm_dir <- args[1]
out_dir <- args[2]

k <- 20
half_life <- 2.5
tau <- half_life / sqrt(log(2) / (k + log(2)))
retention <- function(t_years) exp(k - k / (1 - (t_years / tau)^2))

read_dm <- function(file) {
  read_lines(file) |>
    str_replace_all("([A-Z][a-z]+ [0-9]{1,2}), ([0-9]{4})", "\\1 \\2") |>
    I() |>
    read_csv(col_types = cols(.default = col_character()))
}

yes <- function(x) tolower(x) %in% c("1", "yes")

parse_dm_date <- function(x) {
  x <- str_squish(x)
  as.Date(coalesce(
    as.character(as.Date(x, "%d%b%Y")),
    as.character(as.Date(x, "%B %d %Y")),
    as.character(as.Date(x, "%d %b %Y"))
  ))
}

file_site <- function(file) {
  str_extract(basename(file), "^[^_]+") |>
    recode(drc = "DRC", nga = "Nigeria", moz = "Mozambique")
}

file_round <- function(file) {
  str_extract(basename(file), "base|m12|m24|m36") |>
    recode(base = "baseline")
}

# One row per household and round: ITNs, months since the campaign, weight.
read_households <- function(hh_file) {
  hh <- read_dm(hh_file)
  months_from_dates <- as.numeric(parse_dm_date(hh$date) -
                                    parse_dm_date(hh$ddate)) / (365.25 / 12)
  hh |>
    transmute(site = file_site(hh_file),
              round = file_round(hh_file),
              hhid,
              itn = as.numeric(nitn),
              months = coalesce(as.numeric(tdistr), months_from_dates),
              wt = if ("wt" %in% names(hh)) as.numeric(wt) else 1)
}

# One row per household listed in a round's individual file (de facto
# members may be 0).
read_defacto <- function(ind_file) {
  read_dm(ind_file) |>
    summarise(n_defacto = sum(yes(stay)), .by = hhid) |>
    mutate(site = file_site(ind_file), round = file_round(ind_file),
           .before = 1)
}

all_files <- list.files(dm_dir, recursive = TRUE, full.names = TRUE)
hh_files <- str_subset(all_files, "_hh_") |> str_subset("master", negate = TRUE)
ind_files <- str_subset(all_files, "_ind_")

households <- map(hh_files, read_households) |> list_rbind()
defacto <- map(ind_files, read_defacto) |> list_rbind()

round_months <- c(baseline = 0, m12 = 12, m24 = 24, m36 = 36)

# Size from the household's roster in its own round; households absent from
# that round's individual file take it from their nearest round with a
# non-empty roster.
linked_size <- households |>
  distinct(site, round, hhid) |>
  anti_join(defacto, by = c("site", "round", "hhid")) |>
  inner_join(filter(defacto, n_defacto > 0), by = c("site", "hhid"),
             suffix = c("", "_roster"),
             relationship = "many-to-many") |>
  mutate(gap = abs(round_months[round] - round_months[round_roster])) |>
  slice_min(gap, by = c(site, round, hhid), with_ties = FALSE) |>
  transmute(site, round, hhid, n_defacto,
            size_source = paste("linked", round_roster)) |>
  bind_rows(mutate(defacto, size_source = "own round"))

hh_sized <- households |>
  inner_join(linked_size, by = c("site", "round", "hhid")) |>
  filter(!is.na(itn), n_defacto > 0) |>
  mutate(months = coalesce(months, mean(months, na.rm = TRUE)),
         .by = c(site, round)) |>
  mutate(w = coalesce(wt, 1) * n_defacto,
         access_h = pmin(1, 2 * itn / n_defacto),
         access_bc_h = pmin(1, 2 * itn / retention(months / 12) / n_defacto))

by_round <- hh_sized |>
  summarise(
    size_source = paste(sort(unique(size_source)), collapse = "+"),
    n_hh = n(),
    hh_unsized = NA_integer_,
    months = weighted.mean(months, w),
    access = weighted.mean(access_h, w),
    access_bc_hh = weighted.mean(access_bc_h, w),
    weights_all_one = all(coalesce(wt, 1) == 1),
    .by = c(site, round)
  ) |>
  mutate(retention = retention(months / 12),
         access_bc_pop = pmin(1, access / retention)) |>
  left_join(count(households, site, round, name = "n_hh_file"),
            by = c("site", "round")) |>
  mutate(hh_unsized = n_hh_file - n_hh) |>
  select(-n_hh_file) |>
  arrange(site, round)

write_csv(by_round, file.path(out_dir, "dm_access_backcast_by_round.csv"))

summarise_sites <- function(d) {
  summarise(d,
            sites = n(),
            months = mean(months),
            across(c(access, access_bc_hh, access_bc_pop),
                   list(mean = mean, min = min, max = max)))
}

baseline <- filter(by_round, round == "baseline")
use_given_access <- c(0.82, 0.84, 0.87)

summary_table <- bind_rows(
  summarise_sites(baseline) |> mutate(set = "baseline, all sites"),
  summarise_sites(filter(baseline, site != "Burundi")) |>
    mutate(set = "baseline, without Burundi"),
  by_round |>
    filter(round != "baseline") |>
    group_by(round) |>
    summarise_sites() |>
    mutate(set = paste(round, "(consistency check)")) |>
    select(-round)
) |>
  relocate(set)

use_table <- summary_table |>
  slice(1:2) |>
  select(set, access_bc_hh_mean, access_bc_hh_min, access_bc_hh_max) |>
  crossing(use_given_access) |>
  mutate(across(starts_with("access"), \(x) x * use_given_access,
                .names = "use_{.col}")) |>
  select(set, use_given_access, starts_with("use_access"))

write_csv(summary_table, file.path(out_dir, "dm_access_backcast_summary.csv"))
write_csv(use_table, file.path(out_dir, "dm_access_backcast_use.csv"))

pct <- \(d) mutate(d, across(where(is.double) & !matches("months|sites|use_given"),
                             \(x) round(100 * x, 1)),
                   across(matches("months"), \(x) round(x, 1)))
cat(sprintf("tau = %.2f y; S(0.5 y) = %.3f; S(1) = %.3f; S(2) = %.3f; S(3) = %.3f\n",
            tau, retention(0.5), retention(1), retention(2), retention(3)))
print(pct(by_round), n = Inf, width = Inf)
print(pct(summary_table), width = Inf)
print(pct(use_table), width = Inf)
