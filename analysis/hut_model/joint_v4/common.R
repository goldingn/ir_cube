# joint_v4: Stan data from the assembled tables (data_v5/), scenario flags and fit options
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
suppressMessages({library(tidyverse); library(rstan)})
V4 <- file.path(HUT, "joint_v4")
# model data: build_data_v5.R (all pyrethroid bioassays, shared tests as populations), built on build_data.R's tables
DATA <- file.path(V4, "data_v5")
pyrethroids <- c("permethrin", "deltamethrin", "alpha-cypermethrin", "lambda-cyhalothrin")
# scenarios of a second ingredient: which of theta_t, lambda_t are free (else 0); "churcher" (dual-AI only) fixes
# Churcher et al.'s chain (churcher_scenario.csv), pyrethroid curve included
scenario_flags <- function(s) switch(s, "reversion-only" = c(theta = 0, lambda = 1),
                                     "superiority-only" = c(theta = 1, lambda = 0), free = c(theta = 1, lambda = 1),
                                     churcher = c(theta = 0, lambda = 0))
# options beyond the scenarios, as key=value arguments: theta_scale_dual (prior scale of theta_D, default 1.5),
# concave (1: gamma = exp(-omega) <= 1, sensitivity test), drop_pbo (1: PBO arms left out)
default_opts <- list(theta_scale_dual = 1.5, concave = 0, drop_pbo = 0)
parse_opts <- function(args) {
  kv <- str_split_fixed(args, "=", 2)
  modifyList(default_opts, setNames(as.list(as.numeric(kv[, 2])), kv[, 1]))
}
# file name of a fit or stepping-stone run: scenarios, psi0, then the options that differ from the defaults
run_name <- function(pbo, dual, psi0, opts = default_opts) {
  extra <- unlist(opts)[unlist(opts) != unlist(default_opts)[names(opts)]]
  paste(c("pbo", pbo, "dual", dual, "psi0", psi0, if (length(extra)) paste0(names(extra), extra)), collapse = "_")
}
stan_data <- function(pbo = "free", dual = "free", psi0_free = 1, temper_pyr = 1, temper_pbo = 1,
                      temper_dual = 1, opts = default_opts) {
  arms <- read_csv(file.path(DATA, "arms.csv"), show_col_types = FALSE)
  if (opts$drop_pbo == 1) arms <- filter(arms, type != "pbo")
  bio <- read_csv(file.path(DATA, "bioassays.csv"), show_col_types = FALSE)
  trials <- read_csv(file.path(DATA, "trials.csv"), show_col_types = FALSE)
  if (!"population" %in% names(trials)) trials$population <- trials$trial
  sites <- unique(trials$site)
  pops <- trials %>% group_by(population) %>% summarise(year = mean(year), site = first(site), .groups = "drop")
  pop_of <- function(tr) trials$population[match(tr, trials$trial)]
  treated <- arms$type != "untreated"
  dual_arm <- arms$type == "dual"
  lat <- bind_rows(arms %>% filter(treated) %>% distinct(population = pop_of(trial), pyrethroid),
                   bio %>% distinct(population = pop_of(trial), pyrethroid = insecticide)) %>%
    distinct() %>% arrange(population, pyrethroid)
  lat_id <- function(tr, py) match(paste(pop_of(tr), py), paste(lat$population, lat$pyrethroid))
  ch <- read_csv(file.path(V4, "churcher_scenario.csv"), show_col_types = FALSE)
  list(T = nrow(trials), S = length(sites), site_t = match(trials$site, sites),
       P = nrow(pops), year_p = (pops$year - 2015) / 10, site_p = match(pops$site, sites),
       I = length(pyrethroids), L = nrow(lat), pop_l = match(lat$population, pops$population),
       pyr_l = match(lat$pyrethroid, pyrethroids),
       NB = nrow(bio), lat_b = lat_id(bio$trial, bio$insecticide), N_b = bio$N, X_b = bio$N - bio$D, rho_b = bio$rho,
       A = nrow(arms), type_a = match(arms$type, c("untreated", "pyrethroid", "pbo", "dual")) - 1L,
       trial_a = match(arms$trial, trials$trial),
       lat_a = if_else(treated, lat_id(arms$trial, arms$pyrethroid), 0L), age_a = arms$age_years,
       K = sum(dual_arm), xi_a = if_else(dual_arm, cumsum(dual_arm), 0L),
       n_a = arms$n, has24 = as.integer(!is.na(arms$d24)), has72 = as.integer(!is.na(arms$d72)),
       x24 = as.integer(coalesce(arms$n - arms$d24, 0)), x72 = as.integer(coalesce(arms$n - arms$d72, 0)),
       psi0_free = as.integer(psi0_free),
       theta_free = c(scenario_flags(pbo)[["theta"]], scenario_flags(dual)[["theta"]]),
       lambda_free = c(scenario_flags(pbo)[["lambda"]], scenario_flags(dual)[["lambda"]]),
       theta_scale = c(1.5, opts$theta_scale_dual), concave = as.integer(opts$concave),
       churcher = as.integer(dual == "churcher"), psi1_fix = ch$psi1, gamma_fix = ch$gamma, a_C = ch$a_C,
       b_C = ch$b_C, temper_pyr = temper_pyr, temper_pbo = temper_pbo, temper_dual = temper_dual)
}
