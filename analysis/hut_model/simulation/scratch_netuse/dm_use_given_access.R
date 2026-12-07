# ITN use given access from the PMI durability-monitoring (DM) individual
# files, per site and round, and campaign use = access back-cast to the
# campaign x the site's use given access.
#
# Among de facto members (stay = 1/Yes) of rounds whose individual file has
# slept_itn (slept under an ITN last night):
#   access   = sum_h w_h n_h min(1, 2 itn_h / n_h) / sum_h w_h n_h, as in
#              dm_access_backcast.R (itn_h = household-file nitn);
#   use      = weighted share of members with slept_itn = 1;
#   ratio    = use / access;
#   full_hh  = use among members of households with access_h = 1 (at least
#              one ITN per two de facto members).
# w_h = household-file survey weight (1 where absent).
# Sierra Leone m36 is excluded: its slept_ncitn is broken.
#
# Campaign use per site = household back-cast baseline access (from
# dm_access_backcast_by_round.csv) x use given access from, in order of
# preference: the site's baseline round; the mean over the site's rounds;
# the mean over the sites that have a value.
#
# Usage: Rscript dm_use_given_access.R <durability data dir> <output dir>
# (the output dir must hold dm_access_backcast_by_round.csv)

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

read_dm <- function(file) {
  read_lines(file) |>
    str_replace_all("([A-Z][a-z]+ [0-9]{1,2}), ([0-9]{4})", "\\1 \\2") |>
    I() |>
    read_csv(col_types = cols(.default = col_character()))
}

yes <- function(x) tolower(x) %in% c("1", "yes")

file_site <- function(file) {
  str_extract(basename(file), "^[^_]+") |>
    recode(drc = "DRC", nga = "Nigeria", moz = "Mozambique")
}

file_round <- function(file) {
  str_extract(basename(file), "base|m12|m24|m36") |>
    recode(base = "baseline")
}

use_in_round <- function(ind_file) {
  hh <- read_dm(str_replace(ind_file, "_ind_", "_hh_"))
  hh <- hh |>
    transmute(hhid,
              itn = as.numeric(nitn),
              months = as.numeric(tdistr),
              wt = if ("wt" %in% names(hh)) as.numeric(wt) else 1)

  read_dm(ind_file) |>
    filter(yes(stay)) |>
    transmute(hhid, slept = as.numeric(slept_itn)) |>
    add_count(hhid, name = "n_defacto") |>
    inner_join(hh, by = "hhid") |>
    filter(!is.na(itn), !is.na(slept)) |>
    mutate(wt = coalesce(wt, 1),
           access_h = pmin(1, 2 * itn / n_defacto)) |>
    summarise(
      n_persons = n(),
      months = weighted.mean(months, wt, na.rm = TRUE),
      access = weighted.mean(access_h, wt),
      use = weighted.mean(slept, wt),
      full_hh = weighted.mean(slept[access_h == 1], wt[access_h == 1])
    ) |>
    mutate(site = file_site(ind_file), round = file_round(ind_file),
           ratio = use / access, .before = 1)
}

ind_files <- list.files(dm_dir, pattern = "_ind_", recursive = TRUE,
                        full.names = TRUE)
has_slept <- map_lgl(ind_files, \(f) "slept_itn" %in%
                       names(read_csv(f, n_max = 0, show_col_types = FALSE)))

by_round <- map(ind_files[has_slept], use_in_round) |>
  list_rbind() |>
  filter(!(site == "Sierra Leone" & round == "m36")) |>
  arrange(site, round)

write_csv(by_round, file.path(out_dir, "dm_use_given_access_by_round.csv"))

# Use given access per site.
site_uga <- by_round |>
  summarise(
    source = if_else(any(round == "baseline"), "own baseline",
                     paste("own mean:", paste(round, collapse = "+"))),
    ratio = if (any(round == "baseline")) ratio[round == "baseline"]
            else mean(ratio),
    full_hh = if (any(round == "baseline")) full_hh[round == "baseline"]
              else mean(full_hh),
    .by = site
  )

backcast <- read_csv(file.path(out_dir, "dm_access_backcast_by_round.csv"),
                     show_col_types = FALSE) |>
  filter(round == "baseline") |>
  select(site, months, access_bc_hh)

campaign <- backcast |>
  left_join(site_uga, by = "site") |>
  mutate(source = coalesce(source, "mean across sites"),
         ratio = coalesce(ratio, mean(site_uga$ratio)),
         full_hh = coalesce(full_hh, mean(site_uga$full_hh)),
         use_ratio = access_bc_hh * ratio,
         use_full_hh = access_bc_hh * full_hh)

write_csv(campaign, file.path(out_dir, "dm_campaign_use.csv"))

summarise_sites <- function(d) {
  summarise(d, sites = n(),
            across(c(access_bc_hh, ratio, full_hh, use_ratio, use_full_hh),
                   list(mean = mean, min = min, max = max)))
}

campaign_summary <- bind_rows(
  summarise_sites(campaign) |> mutate(set = "all sites"),
  summarise_sites(filter(campaign, site != "Burundi")) |>
    mutate(set = "without Burundi")
) |>
  relocate(set)

drift <- by_round |>
  summarise(sites = n(), months = mean(months),
            across(c(ratio, full_hh), list(mean = mean, min = min, max = max)),
            .by = round) |>
  arrange(round)

write_csv(campaign_summary, file.path(out_dir, "dm_campaign_use_summary.csv"))

pct <- \(d) mutate(d, across(where(is.double) & !matches("months|sites"),
                             \(x) round(100 * x, 1)),
                   across(matches("months"), \(x) round(x, 1)))
print(pct(by_round), n = Inf, width = Inf)
print(pct(campaign), n = Inf, width = Inf)
print(pct(campaign_summary), width = Inf)
print(pct(drift), width = Inf)
