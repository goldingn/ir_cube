# Per-year emulator of the second malariasimulation design: exactly as
# mint_sim/emulator_v2.R (per stratum, y ~ te(log_eir, m, log_g), cubic
# regression splines, basis k_effect, REML), but with
#   y_t = log(cases in year t with nets / cases in year t without), t = 1, 2, 3
# (cases_year<t>: clinical cases per person per year, all ages, in year t
# after the campaign). Cases floored at one case in a year in 100,000 people.
# Validation as emulator_v2.R: 5-fold cross-validation by burn-in within each
# stratum (fold = Sobol index mod 5).
# Writes emulator_year.rds, emulator_year_validation.csv here.
suppressMessages({
  library(tidyverse)
  library(mgcv)
  library(parallel)
})
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
source(file.path(HUT, "mint_sim/common.R"))
source(file.path(HUT, "mint_sim/load_runs.R"))
OUT <- file.path(HUT_OUT, "fig5_v2")
simulator <- "malariasimulation_v2"
k_effect <- c(8, 6, 5)
years_after <- 1:3

runs <- load_runs(simulator, file.path(mint_sim_dir, "results", "design_v2.csv"))
floor_year <- 1 / 100000
nets <- runs %>%
  group_by(burn_in) %>%
  mutate(across(c(cases, cases_year1, cases_year2, cases_year3),
                ~ .x[branch == 0], .names = "{.col}_none")) %>%
  ungroup() %>%
  filter(branch > 0) %>%
  mutate(log_g = log(gamman_days),
         y = log(pmax(cases, 1 / (100000 * post_years)) / cases_none),
         y1 = log(pmax(cases_year1, floor_year) / cases_year1_none),
         y2 = log(pmax(cases_year2, floor_year) / cases_year2_none),
         y3 = log(pmax(cases_year3, floor_year) / cases_year3_none))
cat(n_distinct(nets$burn_in), "burn-ins,", nrow(nets), "net branches; floored (years 1-3):",
    sum(nets$cases_year1 < floor_year), sum(nets$cases_year2 < floor_year),
    sum(nets$cases_year3 < floor_year), "\n")

fit_effect <- function(data, response) {
  k_eir <- min(k_effect[1], max(3, n_distinct(data$burn_in) - 1))
  data$y <- data[[response]]
  gam(y ~ te(log_eir, m, log_g, bs = "cr", k = c(k_eir, k_effect[-1])),
      data = data, method = "REML")
}

jobs <- expand_grid(stratum = strata$stratum, t = years_after)
fits <- mclapply(seq_len(nrow(jobs)), function(i) {
  fit_effect(filter(nets, stratum == jobs$stratum[i]), paste0("y", jobs$t[i]))
}, mc.cores = 6)
emulator_year <- lapply(strata$stratum, function(s) {
  setNames(fits[jobs$stratum == s], paste0("year", years_after))
})
saveRDS(emulator_year, file.path(OUT, "emulator_year.rds"))

folds <- 5
cv_jobs <- expand_grid(stratum = strata$stratum, t = years_after, f = 0:(folds - 1))
cv <- bind_rows(mclapply(seq_len(nrow(cv_jobs)), function(i) {
  s <- cv_jobs$stratum[i]; t <- cv_jobs$t[i]; f <- cv_jobs$f[i]
  train <- filter(nets, stratum == s, burn_in_index %% folds != f)
  test <- filter(nets, stratum == s, burn_in_index %% folds == f)
  tibble(stratum = s, year = t, burn_in = test$burn_in, m = test$m,
         y = test[[paste0("y", t)]],
         y_hat = as.vector(predict(fit_effect(train, paste0("y", t)), test)))
}, mc.cores = 6)) %>%
  mutate(a = 1 - exp(y), a_hat = 1 - exp(y_hat))
saveRDS(cv, file.path(OUT, "emulator_year_cv.rds"))
rmse <- function(x) sqrt(mean(x^2))
validation <- bind_rows(cv %>% mutate(stratum = as.character(stratum)),
                        cv %>% mutate(stratum = "all")) %>%
  group_by(year, stratum) %>%
  summarise(burn_ins = n_distinct(burn_in), y_rmse = rmse(y_hat - y),
            y_max_abs = max(abs(y_hat - y)), a_rmse = rmse(a_hat - a),
            a_q95_abs = quantile(abs(a_hat - a), 0.95),
            a_max_abs = max(abs(a_hat - a)), .groups = "drop")
write_csv(validation, file.path(OUT, "emulator_year_validation.csv"))
cat("\nHeld-out error (5-fold CV by burn-in), all strata. y: log cases ratio in the year;",
    "a: share of the year's cases averted, 1 - exp(y):\n")
print(as.data.frame(filter(validation, stratum == "all")), digits = 3, row.names = FALSE)

# consistency with the 3-year emulator: the 3-year share averted implied by
# the per-year fits (years weighted by the no-net cases of each year, at the
# design's points) against the 3-year emulator's, at the design's points
em3 <- readRDS(file.path(results_dir(simulator), "emulator.rds"))
chk <- nets %>% group_by(stratum) %>% group_modify(function(d, key) {
  s <- key$stratum
  p <- sapply(years_after, function(t) exp(predict(emulator_year[[s]][[t]], d)))
  c0 <- as.matrix(d[, paste0("cases_year", years_after, "_none")])
  tibble(a_years = 1 - rowSums(p * c0) / rowSums(c0),
         a_3y = 1 - exp(as.vector(predict(em3[[s]]$effect, d))),
         a_sim = 1 - exp(d$y))
}) %>% ungroup()
cat(sprintf("3-year share averted, per-year fits vs 3-year emulator: RMSE %.4f, max |diff| %.4f; vs simulated: %.4f, %.4f (3-year emulator vs simulated, in sample: %.4f)\n",
            rmse(chk$a_years - chk$a_3y), max(abs(chk$a_years - chk$a_3y)),
            rmse(chk$a_years - chk$a_sim), max(abs(chk$a_years - chk$a_sim)),
            rmse(chk$a_3y - chk$a_sim)))
