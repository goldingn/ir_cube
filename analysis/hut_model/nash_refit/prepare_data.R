# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# Data for the refits of Nash et al. 2021's bioassay vs EHT mortality models.
# Sourced by fit_models.R and summarise_fits.R.
#
# Data sets (one row = one bioassay paired with one EHT arm):
# - churcher51: the 51 rows Churcher et al. 2024 fitted (Mosq-Net-Efficacy
#   Part 1 filter), the relationship MINT uses; main analysis.
# - nash77: the 77 public rows Nash et al. 2021 fitted (East and West huts).
# - churcher51_clean: churcher51 without trial 34 (probable duplicate of trial
#   15), with each distinct bioassay and each distinct hut arm entered once and
#   one latent bioassay value per group of linked bioassays and hut arms.
#
# Location index: as.numeric(factor(Site)), as in the Churcher 2024 fit script.

library(tidyverse)

dir_check <- "/home/nick/ir_cube_checks/2026-11-30_epi_impact/churcher_check"
rho_file <- "/home/nick/Dropbox/github/ir_cube/outputs/bioassay_rho_hierarchical.csv"

# beta-binomial ICC rho of discriminating-dose bioassays, by insecticide
rho_by_type <- read_csv(rho_file, show_col_types = FALSE) %>%
  select(insecticide_type, rho) %>%
  deframe()

# the rho-file insecticide for each bioassay. Rows with bioassay insecticide
# "pyrethroid" are pre-2000 trials to which Nash assigned 50 tested, 50 dead;
# they take the net's insecticide. Cypermethrin takes alpha-cypermethrin's rho
# (its enriched isomer) and bifenthrin permethrin's (both non-cyano type I).
rho_insecticide <- function(bioassay_insecticide, net_insecticide) {
  insecticide <- if_else(bioassay_insecticide == "pyrethroid",
                         net_insecticide, bioassay_insecticide)
  recode(insecticide,
         deltamethrin = "Deltamethrin",
         permethrin = "Permethrin",
         alphacypermethrin = "Alpha-cypermethrin",
         lambdacyhalothrin = "Lambda-cyhalothrin",
         cypermethrin = "Alpha-cypermethrin",
         bifenthrin = "Permethrin")
}

load_rows <- function() {
  churcher <- read_csv(
    file.path(dir_check, "data/mosqnetefficacy_bioassay_eht_with_churcher2024_fit_flag.csv"),
    show_col_types = FALSE) %>%
    filter(in_churcher2024_fit)
  nash <- read_csv(
    file.path(dir_check, "data/nash2021_databaseA1_bioassay_eht.csv"),
    show_col_types = FALSE) %>%
    filter(used_in_nash_fit)
  stopifnot(nrow(churcher) == 51, nrow(nash) == 77)
  list(churcher51 = churcher, nash77 = nash)
}

# add the columns the model needs
tidy_rows <- function(rows) {
  out <- rows %>%
    mutate(
      row = row_number(),
      site = as.numeric(factor(Site)),
      rho_type = rho_insecticide(Bioassay_insecticide, Net_insecticide),
      rho = unname(rho_by_type[rho_type]),
      bioassay_mortality = Bioassay_N_dead / Bioassay_N_tested,
      eht_mortality = N_dead / N_total
    )
  stopifnot(!anyNA(out$rho))
  out
}

# Stan data with Nash's handling: one population, bioassay and hut arm per row
stan_data_rows <- function(d) {
  list(
    P = nrow(d), nsite = max(d$site),
    B = nrow(d), N_b = d$Bioassay_N_tested,
    X_b = d$Bioassay_N_tested - d$Bioassay_N_dead,
    pop_b = d$row, site_b = d$site, rho_b = d$rho,
    K = nrow(d), N_h = d$N_total, X_h = d$N_total - d$N_dead,
    pop_h = d$row, site_h = d$site
  )
}

# Stan data with each distinct bioassay and hut arm once; a population is a
# connected group of bioassays and hut arms that were paired in the data
stan_data_dedup <- function(d) {
  d <- d %>%
    mutate(
      bioassay_key = paste(Trial_code, Site, Bioassay_insecticide, conc,
                           Bioassay_N_tested, Bioassay_N_dead, sep = "|"),
      arm_key = paste(Trial_code, Site, Net, N_total, N_dead, sep = "|")
    )
  links <- igraph::graph_from_data_frame(
    tibble(from = paste0("b:", d$bioassay_key), to = paste0("h:", d$arm_key)),
    directed = FALSE)
  membership <- igraph::components(links)$membership
  bioassays <- d %>%
    distinct(bioassay_key, .keep_all = TRUE) %>%
    mutate(pop = unname(membership[paste0("b:", bioassay_key)]))
  arms <- d %>%
    distinct(arm_key, .keep_all = TRUE) %>%
    mutate(pop = unname(membership[paste0("h:", arm_key)]))
  list(
    data = list(
      P = max(membership), nsite = max(d$site),
      B = nrow(bioassays), N_b = bioassays$Bioassay_N_tested,
      X_b = bioassays$Bioassay_N_tested - bioassays$Bioassay_N_dead,
      pop_b = bioassays$pop, site_b = bioassays$site, rho_b = bioassays$rho,
      K = nrow(arms), N_h = arms$N_total, X_h = arms$N_total - arms$N_dead,
      pop_h = arms$pop, site_h = arms$site
    ),
    bioassays = bioassays,
    arms = arms
  )
}

data_sets <- function() {
  rows <- load_rows()
  churcher51 <- tidy_rows(rows$churcher51)
  nash77 <- tidy_rows(rows$nash77)
  churcher51_clean <- churcher51 %>%
    filter(Trial_code != 34) %>%
    mutate(row = row_number())
  dedup <- stan_data_dedup(churcher51_clean)
  list(
    churcher51 = list(rows = churcher51, data = stan_data_rows(churcher51)),
    nash77 = list(rows = nash77, data = stan_data_rows(nash77)),
    churcher51_clean = list(rows = churcher51_clean, data = dedup$data,
                            bioassays = dedup$bioassays, arms = dedup$arms)
  )
}
