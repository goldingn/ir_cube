# Approximate ITN use from the DM net rosters, for rounds whose individual
# file has no person-level slept_itn field (all the older-protocol baselines).
#
# The net rosters (cnet, ncnet) record per net whether it was used last
# night (uselast) and which age groups slept under it (0/1 flags, not
# counts), so the number of users per net is not recorded. Approximation:
# each used ITN covers k people, capped at the household's de facto size:
#   users_hh = min(n_defacto, k * used ITNs in household).
# k = 2 is checked against the person-level slept_itn field where both exist.
#
# Usage: Rscript dm_net_use_from_nets.R <durability data dir> <output csv>

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(purrr)
  library(stringr)
})

args <- commandArgs(trailingOnly = TRUE)
dm_dir <- args[1]
out_file <- args[2]
k_users <- 2

yes <- function(x) tolower(as.character(x)) %in% c("1", "yes")

read_chr <- function(file) {
  read_csv(file, col_types = cols(.default = col_character()))
}

used_itns <- function(file, itn_only) {
  if (!file.exists(file)) return(tibble(hhid = character(), n_used = integer()))
  nets <- read_chr(file)
  if (itn_only) nets <- filter(nets, yes(itn))
  nets |>
    filter(yes(uselast)) |>
    count(hhid, name = "n_used")
}

read_round <- function(ind_file) {
  site <- str_extract(basename(ind_file), "^[^_]+")
  round <- str_extract(basename(ind_file), "baseline|base|m12|m24|m36") |>
    str_replace("^base$", "baseline")

  ind <- read_chr(ind_file)
  if (!"potuse_itn" %in% names(ind)) ind$potuse_itn <- ind$potuse
  has_slept <- "slept_itn" %in% names(ind)

  hh <- read_chr(str_replace(ind_file, "_ind_", "_hh_")) |>
    transmute(hhid, tdistr = as.numeric(tdistr))
  used <- bind_rows(
    used_itns(str_replace(ind_file, "_ind_", "_cnet_"), itn_only = FALSE),
    used_itns(str_replace(ind_file, "_ind_", "_ncnet_"), itn_only = TRUE)
  ) |>
    group_by(hhid) |>
    summarise(n_used = sum(n_used))

  ind |>
    filter(yes(stay)) |>
    mutate(potuse_itn = as.numeric(potuse_itn),
           slept_itn = if (has_slept) as.numeric(slept_itn) else NA_real_) |>
    group_by(hhid) |>
    summarise(n_defacto = n(),
              potuse_itn = first(potuse_itn),
              n_slept = sum(slept_itn)) |>
    left_join(used, by = "hhid") |>
    left_join(hh, by = "hhid") |>
    mutate(n_used = coalesce(n_used, 0L),
           access_n = pmin(n_defacto, potuse_itn),
           users_est = pmin(n_defacto, k_users * n_used)) |>
    summarise(
      n_hh = n(),
      n_persons = sum(n_defacto),
      months = weighted.mean(tdistr, n_defacto, na.rm = TRUE),
      access = sum(access_n, na.rm = TRUE) / sum(n_defacto[!is.na(access_n)]),
      use_est = sum(users_est) / sum(n_defacto),
      use_slept = sum(n_slept) / sum(n_defacto),
      persons_per_used_itn = sum(n_slept) / sum(n_used)
    ) |>
    mutate(site = site, round = round, .before = 1)
}

ind_files <- list.files(dm_dir, pattern = "_ind_", recursive = TRUE,
                        full.names = TRUE)

results <- map(ind_files, read_round) |>
  list_rbind() |>
  mutate(site = recode(site, drc = "DRC", nga = "Nigeria", moz = "Mozambique"),
         round = factor(round, c("baseline", "m12", "m24", "m36")),
         ratio_est = use_est / access) |>
  arrange(round, site)

write_csv(results, out_file)

results |>
  mutate(across(c(access, use_est, use_slept, ratio_est), \(x) round(100 * x)),
         across(c(months, persons_per_used_itn), \(x) round(x, 1))) |>
  print(n = Inf, width = Inf)
