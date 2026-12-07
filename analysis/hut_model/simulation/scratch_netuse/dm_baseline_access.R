# ITN access at the baseline round (1-8 months after the mass campaign) of
# all 13 PMI durability-monitoring (DM) sites, computed the same way at every
# site from the household and individual files.
#
# Access (RBM MERG / DHS): share of the de facto population that could sleep
# under an ITN if each ITN in the household were used by up to two people:
#   access_h = min(1, 2 * ITNs_h / de facto members_h), averaged over people
#   (households weighted by de facto members; baseline survey weights are all
#   1 or absent).
# ITNs_h = household-file nitn. De facto members = individual-file rows with
# stay = 1/Yes (slept in the household last night).
# Campaign-net access uses only campaign ITNs: nitn - nitn_ncnet.
# Checks: the DM's own person-level access flag (popaccess_itn or access).
#
# Some raw rows hold an unquoted date such as "October 8, 2018" whose comma
# shifts every later column (Niger household file); the comma is removed
# before parsing.
#
# Usage: Rscript dm_baseline_access.R <durability data dir> <output csv>

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(purrr)
  library(stringr)
})

args <- commandArgs(trailingOnly = TRUE)
dm_dir <- args[1]
out_file <- args[2]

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

site_name <- function(file) {
  str_extract(basename(file), "^[^_]+") |>
    recode(drc = "DRC", nga = "Nigeria", moz = "Mozambique")
}

baseline_access <- function(ind_file) {
  ind <- read_dm(ind_file)
  hh <- read_dm(str_replace(ind_file, "_ind_", "_hh_"))

  access_flag <- intersect(c("popaccess_itn", "access"), names(ind))[1]
  has_slept <- "slept_itn" %in% names(ind)

  persons <- ind |>
    filter(yes(stay)) |>
    mutate(flag = as.numeric(.data[[access_flag]]),
           slept = if (has_slept) as.numeric(slept_itn) else NA_real_) |>
    group_by(hhid) |>
    summarise(n_defacto = n(), flag = sum(flag), slept = sum(slept))

  months_from_dates <- as.numeric(parse_dm_date(hh$date) -
                                    parse_dm_date(hh$ddate)) / (365.25 / 12)

  hh |>
    transmute(hhid,
              nitn = as.numeric(nitn),
              nitn_cnet = nitn - as.numeric(nitn_ncnet),
              got_cnet = as.numeric(if ("numgotc" %in% names(hh)) numgotc else numgotc2),
              months = coalesce(as.numeric(tdistr), months_from_dates)) |>
    inner_join(persons, by = "hhid") |>
    filter(!is.na(nitn)) |>
    mutate(access_h = pmin(1, 2 * nitn / n_defacto),
           access_cnet_h = pmin(1, 2 * nitn_cnet / n_defacto)) |>
    summarise(
      n_hh = n(),
      months_median = median(months),
      months_min = min(months),
      months_max = max(months),
      access = weighted.mean(access_h, n_defacto),
      access_dm_flag = sum(flag) / sum(n_defacto),
      access_cnet = weighted.mean(access_cnet_h, n_defacto),
      itn_per_person = sum(nitn) / sum(n_defacto),
      hh_any_itn = mean(nitn > 0),
      hh_one_per_two = mean(2 * nitn >= n_defacto),
      hh_got_cnet = mean(got_cnet > 0, na.rm = TRUE),
      use = sum(slept) / sum(n_defacto),
      n_persons = sum(n_defacto)
    ) |>
    mutate(site = site_name(ind_file), access_flag = access_flag, .before = 1)
}

ind_files <- list.files(dm_dir, pattern = "(baseline|base)_ind_",
                        recursive = TRUE, full.names = TRUE)

results <- map(ind_files, baseline_access) |>
  list_rbind() |>
  arrange(site)

write_csv(results, out_file)

results |>
  mutate(across(c(access, access_dm_flag, access_cnet, hh_any_itn,
                  hh_one_per_two, hh_got_cnet, use), \(x) round(100 * x, 1)),
         across(c(starts_with("months"), itn_per_person), \(x) round(x, 2))) |>
  print(n = Inf, width = Inf)

pooled <- results |>
  summarise(sites = n(),
            median_access = median(access),
            min_access = min(access),
            max_access = max(access),
            pooled_access = weighted.mean(access, n_persons),
            median_access_cnet = median(access_cnet),
            median_use = median(use, na.rm = TRUE))
print(pooled, width = Inf)
