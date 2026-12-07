# ITN access and use by site and round in the PMI durability-monitoring
# (DM) individual files.
#
# Fields (inferred; there is no codebook):
#   stay           1 = slept in the household last night (de facto member)
#   potuse_itn     2 x number of ITNs in the household (potential users)
#   slept_itn      1 = this person slept under an ITN last night
#   slept_citn     ... under a campaign ITN; slept_ncitn under a non-campaign ITN
#   wt             survey weight
# Household tdistr = months from the district's campaign date (ddate) to the
# interview date.
#
# Access (standard RBM-MERG definition): person-weighted mean over de facto
# members of min(1, potuse_itn / de facto household size).
# Use: weighted share of de facto members with slept_itn == 1.
# Use given access: use / access (Koenker & Kilian 2014 use:access ratio).
#
# Usage: Rscript dm_net_use.R <durability data dir> <output csv>

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(purrr)
  library(stringr)
  library(tidyr)
})

args <- commandArgs(trailingOnly = TRUE)
dm_dir <- args[1]
out_file <- args[2]

ind_files <- list.files(dm_dir, pattern = "_ind_", recursive = TRUE,
                        full.names = TRUE)

read_round <- function(ind_file) {
  ind <- read_csv(ind_file, show_col_types = FALSE, guess_max = 1e5)
  if (!"slept_itn" %in% names(ind)) return(NULL)

  site <- str_extract(basename(ind_file), "^[^_]+")
  round <- str_extract(basename(ind_file), "baseline|m12|m24|m36")
  hh_file <- str_replace(ind_file, "_ind_", "_hh_")
  hh <- read_csv(hh_file, show_col_types = FALSE, guess_max = 1e5) |>
    select(hhid, tdistr)

  ind |>
    filter(stay == 1) |>
    mutate(wt = coalesce(wt, 1)) |>
    group_by(hhid) |>
    mutate(n_defacto = n(),
           access_hh = pmin(1, potuse_itn / n_defacto)) |>
    ungroup() |>
    left_join(hh, by = "hhid") |>
    summarise(
      n_persons = n(),
      n_hh = n_distinct(hhid),
      months = weighted.mean(tdistr, wt, na.rm = TRUE),
      months_min = min(tdistr, na.rm = TRUE),
      months_max = max(tdistr, na.rm = TRUE),
      access = weighted.mean(access_hh, wt, na.rm = TRUE),
      access_popaccess = weighted.mean(popaccess_itn, wt, na.rm = TRUE),
      use = weighted.mean(slept_itn, wt),
      use_cnet = weighted.mean(slept_citn, wt),
      use_full_access = weighted.mean(slept_itn[access_hh %in% 1],
                                      wt[access_hh %in% 1]),
      check_or = mean(slept_itn == pmax(slept_citn, slept_ncitn)),
      check_nonet = sum(slept_itn == 1 & potuse_itn == 0)
    ) |>
    mutate(site = site, round = round, .before = 1)
}

results <- map(ind_files, read_round) |>
  list_rbind() |>
  mutate(round = factor(round, c("baseline", "m12", "m24", "m36")),
         use_given_access = use / access) |>
  arrange(site, round)

write_csv(results, out_file)

results |>
  mutate(across(c(access, access_popaccess, use, use_cnet, use_full_access,
                  use_given_access),
                \(x) round(100 * x)),
         across(c(months, months_min, months_max), \(x) round(x, 1))) |>
  print(n = Inf, width = Inf)
