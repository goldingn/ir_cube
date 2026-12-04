# Fit and validate the emulator of one simulator's design runs. Per stratum:
#   effect      y = log(cases with nets / cases without), a tensor-product
#               smooth of (log EIR, hut mortality m): te(log_eir, m), cubic
#               regression splines, 8 x 6 basis (fewer in log EIR with
#               fewer than 9 burn-ins), REML
#   prevalence  logit PfPR2-10 (or PfPR0-5) before distribution, a smooth of
#               log EIR: s(log_eir), cubic regression spline, 10 basis, REML
# Validation: 5-fold cross-validation by burn-in within each stratum (fold =
# Sobol index mod 5, so each fold is spread over the EIR range): every
# burn-in's branches predicted from the fit without it. Reported errors:
#   - in y, the log cases ratio;
#   - in relative effectiveness, the cases averted at each branch's m
#     relative to those averted at the burn-in's highest m (its branch 8, m in
#     [0.83, 0.95]): (1 - exp(y_j)) / (1 - exp(y_8)), simulated against
#     emulated, for branches 1-7;
#   - in logit prevalence.
# Writes results/<simulator>/emulator.rds, emulator_validation.csv and
# figures/emulator_validation[_<simulator>].png.
# Usage: Rscript emulator.R <simulator>
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
suppressMessages({
  library(tidyverse)
  library(mgcv)
})
source(file.path(HUT, "mint_sim/common.R"))
source(file.path(HUT, "mint_sim", "load_runs.R"))
simulator <- commandArgs(trailingOnly = TRUE)[1]
stopifnot(simulator %in% c("malariasimple", "malariasimulation"))

runs <- load_runs(simulator)
nets <- net_branches(runs)
# each burn-in's prevalence, from its no-net branch (malariasimple's net
# branches differ from it by about 2e-5: set_bednets splits the population
# into net groups at equilibrium)
burn_ins <- filter(runs, branch == 0) %>%
  select(stratum, burn_in, burn_in_index, log_eir, pfpr_2_10_point,
         pfpr_2_10_mean365, pfpr_0_5_mean365)
cat(simulator, ":", n_distinct(runs$burn_in), "complete burn-ins,",
    nrow(nets), "net branches\n")

# the log EIR basis shrinks when a stratum has fewer than 9 burn-ins (a
# partly finished run)
fit_effect <- function(data) {
  k_eir <- min(8, max(3, n_distinct(data$burn_in) - 1))
  gam(y ~ te(log_eir, m, bs = "cr", k = c(k_eir, 6)), data = data,
      method = "REML")
}
fit_prevalence <- function(data, column) {
  data$z <- qlogis(data[[column]])
  gam(z ~ s(log_eir, bs = "cr", k = min(10, max(3, nrow(data) - 1))),
      data = data, method = "REML")
}

# the fits on all the runs
emulator <- lapply(strata$stratum, function(s) {
  list(
    effect = fit_effect(filter(nets, stratum == s)),
    prevalence = lapply(prevalence_columns, function(column) {
      fit_prevalence(filter(burn_ins, stratum == s), column)
    }),
    log_eir_range = range(burn_ins$log_eir[burn_ins$stratum == s])
  )
})
saveRDS(emulator, file.path(results_dir(simulator), "emulator.rds"))

# cross-validation
folds <- 5
cv <- map_dfr(strata$stratum, function(s) {
  map_dfr(0:(folds - 1), function(f) {
    train <- filter(nets, stratum == s, burn_in_index %% folds != f)
    test <- filter(nets, stratum == s, burn_in_index %% folds == f)
    test$y_hat <- as.vector(predict(fit_effect(train), test))
    train_b <- filter(burn_ins, stratum == s, burn_in_index %% folds != f)
    test_b <- filter(burn_ins, stratum == s, burn_in_index %% folds == f)
    z_hat <- as.vector(predict(fit_prevalence(train_b, "pfpr_2_10_mean365"),
                               test_b))
    test %>%
      left_join(tibble(burn_in = test_b$burn_in, prevalence_z_hat = z_hat),
                by = "burn_in")
  })
}) %>%
  group_by(burn_in) %>%
  mutate(
    e_sim = (1 - exp(y)) / (1 - exp(y[branch == n_nets])),
    e_hat = (1 - exp(y_hat)) / (1 - exp(y_hat[branch == n_nets]))
  ) %>%
  ungroup()

rmse <- function(x) sqrt(mean(x^2))
validation <- cv %>%
  mutate(stratum = as.character(stratum)) %>%
  bind_rows(mutate(cv, stratum = "all")) %>%
  group_by(stratum) %>%
  summarise(
    burn_ins = n_distinct(burn_in),
    y_rmse = rmse(y_hat - y),
    y_max_abs = max(abs(y_hat - y)),
    e_rmse = rmse((e_hat - e_sim)[branch < n_nets]),
    e_q95_abs = quantile(abs(e_hat - e_sim)[branch < n_nets], 0.95),
    e_max_abs = max(abs(e_hat - e_sim)[branch < n_nets]),
    prevalence_logit_rmse = rmse(
      (prevalence_z_hat - qlogis(pfpr_2_10_mean365))[branch == 1]),
    .groups = "drop"
  )
write_csv(validation, file.path(results_dir(simulator),
                                "emulator_validation.csv"))
saveRDS(cv, file.path(results_dir(simulator), "emulator_cv.rds"))
cat("\nHeld-out error (5-fold CV by burn-in). y: log(cases with nets / without),",
    "no units; e: cases averted relative to the burn-in's branch 8, no units;",
    "prevalence: logit PfPR2-10:\n")
print(as.data.frame(validation), digits = 3, row.names = FALSE)

# the figure: held-out against simulated, y and e
blues <- c("#C6DBEF", "#08306B")
p_y <- ggplot(cv, aes(y, y_hat, colour = m)) +
  geom_abline(colour = grey(0.6), linewidth = 0.3) +
  geom_point(size = 0.5) +
  scale_colour_gradient(low = blues[1], high = blues[2],
                        name = "Hut\nmortality m") +
  labs(x = "Simulated log(cases with nets / without)",
       y = "Emulated (held out)",
       title = "Log cases ratio") +
  theme_minimal(base_size = 9)
p_e <- ggplot(filter(cv, branch < n_nets), aes(e_sim, e_hat, colour = m)) +
  geom_abline(colour = grey(0.6), linewidth = 0.3) +
  geom_point(size = 0.5) +
  scale_colour_gradient(low = blues[1], high = blues[2], guide = "none") +
  labs(x = "Simulated cases averted, relative to branch 8",
       y = "Emulated (held out)",
       title = "Relative effectiveness") +
  theme_minimal(base_size = 9)
p_s <- ggplot(cv, aes(log_eir, y_hat - y, colour = m)) +
  geom_hline(yintercept = 0, colour = grey(0.6), linewidth = 0.3) +
  geom_point(size = 0.4) +
  facet_wrap(~ stratum, nrow = 2,
             labeller = labeller(stratum = setNames(
               str_wrap(strata$label, 22), strata$stratum))) +
  scale_colour_gradient(low = blues[1], high = blues[2], guide = "none") +
  labs(x = "log EIR (infectious bites per person per year)",
       y = "Held-out error in log cases ratio",
       title = "Error by stratum") +
  theme_minimal(base_size = 8)
library(patchwork)
fig <- (p_y | p_e) / p_s +
  plot_annotation(title = sprintf(
    "Emulator validation, %s: 5-fold CV by burn-in, %d burn-ins",
    simulator, n_distinct(runs$burn_in)))
file <- file.path(mint_sim_dir, "figures",
                  if (simulator == "malariasimple") "emulator_validation.png"
                  else paste0("emulator_validation_", simulator, ".png"))
ggsave(file, fig, width = 9, height = 8, dpi = 200, bg = "white")
cat("wrote", file, "\n")
