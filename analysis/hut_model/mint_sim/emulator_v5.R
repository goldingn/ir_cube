# Fit and validate the emulator of the fifth malariasimulation design
# (design_v5.R; runs in results/malariasimulation_v5): nets described by the
# probability of successful feeding under a new net s = s_n0, the share of
# blocked attempts killed q = dn0 / (dn0 + rn0), and the decay. Per stratum:
#   effect      y = log(cases with nets / cases without), a tensor-product
#               smooth of (log EIR, s, q, log gamman):
#               te(log_eir, s_n0, q_kill, log_g), cubic regression splines,
#               basis k_effect (env K_EFFECT, e.g. "6,5,4,4"), REML
#   prevalence  logit PfPR2-10 (or PfPR2-10 on the day before, or PfPR0-5)
#               before distribution, a smooth of log EIR: s(log_eir), cubic
#               regression spline, 10 basis, REML (as emulator.R)
# Validation: 5-fold cross-validation by burn-in within each stratum (fold =
# Sobol index mod 5), every burn-in's branches predicted from the fit without
# it. Reported held-out errors: in y; in the share of cases averted,
# A = 1 - exp(y); and in logit prevalence.
# Writes results/malariasimulation_v2/emulator.rds, emulator_validation.csv,
# emulator_cv.rds and figures/emulator_validation_malariasimulation_v2.png.
# Usage: SIM=malariasimulation_v5 DESIGN=design_v5.csv Rscript emulator_v5.R
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
suppressMessages({
  library(tidyverse)
  library(mgcv)
  library(patchwork)
})
source(file.path(HUT, "mint_sim/common.R"))
source(file.path(HUT, "mint_sim", "load_runs.R"))
simulator <- Sys.getenv("SIM", "malariasimulation_v5")
k_effect <- as.integer(strsplit(Sys.getenv("K_EFFECT", "6,5,4,4"), ",")[[1]])

runs <- load_runs(simulator, file.path(mint_sim_dir, "results",
                                       Sys.getenv("DESIGN", "design_v5.csv")))
nets <- net_branches(runs) %>%
  mutate(log_g = log(gamman_days))
burn_ins <- filter(runs, branch == 0) %>%
  select(stratum, burn_in, burn_in_index, log_eir, all_of(prevalence_columns))
cat(simulator, ":", n_distinct(runs$burn_in), "complete burn-ins,",
    nrow(nets), "net branches\n")

fit_effect <- function(data) {
  k_eir <- min(k_effect[1], max(3, n_distinct(data$burn_in) - 1))
  gam(y ~ te(log_eir, s_n0, q_kill, log_g, bs = "cr", k = c(k_eir, k_effect[-1])),
      data = data, method = "REML")
}
fit_prevalence <- function(data, column) {
  data$z <- qlogis(data[[column]])
  gam(z ~ s(log_eir, bs = "cr", k = min(10, max(3, nrow(data) - 1))),
      data = data, method = "REML")
}

emulator <- lapply(strata$stratum, function(s) {
  list(
    effect = fit_effect(filter(nets, stratum == s)),
    prevalence = lapply(prevalence_columns, function(column) {
      fit_prevalence(filter(burn_ins, stratum == s), column)
    }),
    log_eir_range = range(burn_ins$log_eir[burn_ins$stratum == s]),
    s_range = c(0, 0.5), q_range = c(0, 0.8),
    log_g_range = log(year * half_life_range / log(2))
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
    left_join(test, tibble(burn_in = test_b$burn_in, prevalence_z_hat = z_hat),
              by = "burn_in")
  })
}) %>%
  mutate(a = 1 - exp(y), a_hat = 1 - exp(y_hat))

rmse <- function(x) sqrt(mean(x^2))
validation <- cv %>%
  mutate(stratum = as.character(stratum)) %>%
  bind_rows(mutate(cv, stratum = "all")) %>%
  group_by(stratum) %>%
  summarise(
    burn_ins = n_distinct(burn_in),
    y_rmse = rmse(y_hat - y),
    y_max_abs = max(abs(y_hat - y)),
    a_rmse = rmse(a_hat - a),
    a_q95_abs = quantile(abs(a_hat - a), 0.95),
    a_max_abs = max(abs(a_hat - a)),
    prevalence_logit_rmse = rmse(
      (prevalence_z_hat - qlogis(pfpr_2_10_mean365))[branch == 1]),
    .groups = "drop"
  )
write_csv(validation, file.path(results_dir(simulator),
                                "emulator_validation.csv"))
saveRDS(cv, file.path(results_dir(simulator), "emulator_cv.rds"))
cat("\nHeld-out error (5-fold CV by burn-in). y: log(cases with nets / without),",
    "no units; a: share of cases averted, 1 - exp(y), no units;",
    "prevalence: logit PfPR2-10:\n")
print(as.data.frame(validation), digits = 3, row.names = FALSE)

# the figure: held-out against simulated (y, a), and the error in y against
# log EIR and against the half-life
blues <- c("#C6DBEF", "#08306B")
colour_m <- scale_colour_gradient(low = blues[1], high = blues[2],
                                  name = "Feeding\nsuccess s")
p_y <- ggplot(cv, aes(y, y_hat, colour = s_n0)) +
  geom_abline(colour = grey(0.6), linewidth = 0.3) +
  geom_point(size = 0.4) + colour_m +
  labs(x = "Simulated log(cases with nets / without)",
       y = "Emulated (held out)", title = "Log cases ratio") +
  theme_minimal(base_size = 9)
p_a <- ggplot(cv, aes(a, a_hat, colour = s_n0)) +
  geom_abline(colour = grey(0.6), linewidth = 0.3) +
  geom_point(size = 0.4) + colour_m + guides(colour = "none") +
  labs(x = "Simulated share of cases averted", y = "Emulated (held out)",
       title = "Cases averted") +
  theme_minimal(base_size = 9)
p_e <- ggplot(cv, aes(log_eir, y_hat - y, colour = s_n0)) +
  geom_hline(yintercept = 0, colour = grey(0.6), linewidth = 0.3) +
  geom_point(size = 0.3) + colour_m + guides(colour = "none") +
  facet_wrap(~ stratum, nrow = 2) +
  labs(x = "log EIR", y = "Held-out error in log cases ratio",
       title = "Error by stratum") +
  theme_minimal(base_size = 8)
p_h <- ggplot(cv, aes(half_life_years, y_hat - y, colour = s_n0)) +
  geom_hline(yintercept = 0, colour = grey(0.6), linewidth = 0.3) +
  geom_point(size = 0.3) + colour_m + guides(colour = "none") +
  scale_x_log10() +
  labs(x = "Half-life of insecticidal decay (years)",
       y = "Held-out error in log cases ratio", title = "Error by half-life") +
  theme_minimal(base_size = 8)
fig <- (p_y | p_a) / p_e / p_h + plot_layout(heights = c(1, 1.1, 0.7))
file <- file.path(mint_sim_dir, "figures",
                  paste0("emulator_validation_", simulator, ".png"))
ggsave(file, fig, width = 9, height = 10, dpi = 200, bg = "white")
cat("wrote", file, "\n")
