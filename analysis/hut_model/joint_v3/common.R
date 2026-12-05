# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# joint_v3: Stan data from the assembled tables (build_data.R), and scenario flags
suppressMessages({library(tidyverse); library(rstan)})
V3 <- "/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/joint_v3"
pyrethroids <- c("permethrin", "deltamethrin", "alpha-cypermethrin", "lambda-cyhalothrin")
scenario_flags <- function(s) switch(s, "reversion-only" = c(theta = 0, lambda = 1),
                                     "superiority-only" = c(theta = 1, lambda = 0), free = c(theta = 1, lambda = 1))
stan_data <- function(form, pbo = "free", dual = "free", temper_pbo = 1, temper_dual = 1) {
  arms <- read_csv(file.path(V3, "arms.csv"), show_col_types = FALSE)
  bio <- read_csv(file.path(V3, "bioassays.csv"), show_col_types = FALSE)
  trials <- read_csv(file.path(V3, "trials.csv"), show_col_types = FALSE)
  sites <- unique(trials$site)
  lat <- bind_rows(arms %>% distinct(trial, pyrethroid), bio %>% distinct(trial, pyrethroid = insecticide)) %>%
    distinct() %>% arrange(trial, pyrethroid)
  lat_id <- function(tr, py) match(paste(tr, py), paste(lat$trial, lat$pyrethroid))
  pyr_arms <- arms$arm_id[arms$type == "pyrethroid"]
  trt <- arms$arm_id[arms$type != "pyrethroid"]
  stopifnot(all(arms$d72 >= arms$d24, na.rm = TRUE))
  list(form = as.integer(form == "logistic"),
       T = nrow(trials), year_c = (trials$year - 2015) / 10, S = length(sites), site_t = match(trials$site, sites),
       I = length(pyrethroids), L = nrow(lat), trial_l = match(lat$trial, trials$trial),
       pyr_l = match(lat$pyrethroid, pyrethroids),
       NB = nrow(bio), lat_b = lat_id(bio$trial, bio$insecticide), N_b = bio$N, X_b = bio$N - bio$D, rho_b = bio$rho,
       A = nrow(arms), lat_a = lat_id(arms$trial, arms$pyrethroid),
       type_a = match(arms$type, c("pyrethroid", "pbo", "dual")),
       P = length(pyr_arms), eps_a = match(coalesce(arms$comparator, arms$arm_id), pyr_arms),
       K = length(trt), zeta_a = coalesce(match(arms$arm_id, trt), 0L),
       n_a = arms$n, has24 = as.integer(!is.na(arms$d24)), has72 = as.integer(!is.na(arms$d72)),
       x24 = as.integer(coalesce(arms$n - arms$d24, 0)), x72 = as.integer(coalesce(arms$n - arms$d72, 0)),
       theta_free = c(scenario_flags(pbo)[["theta"]], scenario_flags(dual)[["theta"]]),
       lambda_free = c(scenario_flags(pbo)[["lambda"]], scenario_flags(dual)[["lambda"]]),
       temper_pbo = temper_pbo, temper_dual = temper_dual)
}
