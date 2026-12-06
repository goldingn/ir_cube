# The emulator of the simulations (design.R; runs in <HUT_OUT>/sim/runs), per stratum:
#   effect      y = log(cases with nets / cases without), a tensor-product smooth of log EIR, the new net's feeding
#               success s = s_n0, the share of blocked attempts killed q = dn0 / (dn0 + rn0), and log gamman:
#               te(log_eir, s_n0, q_kill, log_g), cubic regression splines, basis 6, 5, 4, 4, REML
#   prevalence  logit PfPR2-10 before distribution (prevalence_measure: the annual mean in the year before it), a
#               smooth of log EIR: s(log_eir), cubic regression spline, basis 10, REML
# Validation: 5-fold cross-validation by burn-in within each stratum (fold = Sobol index mod 5), every burn-in's
# branches predicted from the fit without it. Reported held-out errors: in y; in the share of cases averted,
# A = 1 - exp(y); and in logit prevalence.
# Writes <HUT_OUT>/sim/emulator.rds, emulator_validation.csv, emulator_cv.rds and emulator_validation.png.
#   Rscript analysis/hut_model/simulation/emulator.R
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "simulation/settings.R"))
suppressMessages({
  library(tidyverse)
  library(mgcv)
  library(patchwork)
})
k_effect <- c(6, 5, 4, 4)

# the runs, with each burn-in's prevalence: only burn-ins with every branch done
design <- read_csv(file.path(sim_dir, "design.csv"), show_col_types = FALSE)
files <- file.path(sim_dir, "runs", paste0(design$run, ".rds"))
runs <- map_dfr(files[file.exists(files)], readRDS) %>%
  select(all_of(names(design)), starts_with("cases"), branch_seconds)
burn_files <- file.path(sim_dir, "burn_ins", paste0(unique(runs$burn_in), ".rds"))
burn <- map_dfr(burn_files[file.exists(burn_files)], readRDS) %>%
  select(burn_in, starts_with("pfpr"), burn_seconds)
runs <- inner_join(runs, burn, by = "burn_in") %>%
  group_by(burn_in) %>%
  filter(n() == sum(design$burn_in == burn_in[1])) %>%
  ungroup()

# the net branches, with y = log(cases with nets / cases without), the burn-in's no-net branch. Cases are floored at
# one case in 3 years in 100,000 people (the simulated population), so that a branch that eliminates (no cases) keeps
# a finite y; reported when it happens
floor_cases <- 1 / (100000 * post_years)
if (any(runs$cases < floor_cases)) {
  message(sum(runs$cases < floor_cases), " runs with no cases: floored at ", signif(floor_cases, 3),
          " per person per year")
}
nets <- runs %>%
  group_by(burn_in) %>%
  mutate(cases_none = cases[branch == 0]) %>%
  ungroup() %>%
  filter(branch > 0) %>%
  mutate(y = log(pmax(cases, floor_cases) / cases_none),
         log_g = log(gamman_days))
burn_ins <- filter(runs, branch == 0) %>%
  select(stratum, burn_in, burn_in_index, log_eir, all_of(prevalence_measure))
cat(n_distinct(runs$burn_in), "complete burn-ins,", nrow(nets), "net branches\n")

fit_effect <- function(data) {
  k_eir <- min(k_effect[1], max(3, n_distinct(data$burn_in) - 1))
  gam(y ~ te(log_eir, s_n0, q_kill, log_g, bs = "cr", k = c(k_eir, k_effect[-1])),
      data = data, method = "REML")
}
fit_prevalence <- function(data) {
  data$z <- qlogis(data[[prevalence_measure]])
  gam(z ~ s(log_eir, bs = "cr", k = min(10, max(3, nrow(data) - 1))), data = data, method = "REML")
}

emulator <- lapply(strata$stratum, function(s) {
  list(
    effect = fit_effect(filter(nets, stratum == s)),
    prevalence = fit_prevalence(filter(burn_ins, stratum == s)),
    log_eir_range = range(burn_ins$log_eir[burn_ins$stratum == s]),
    s_range = c(0, s_max), q_range = c(0, q_max),
    log_g_range = log(year * half_life_range / log(2))
  )
})
saveRDS(emulator, file.path(sim_dir, "emulator.rds"))

# cross-validation
folds <- 5
cv <- map_dfr(strata$stratum, function(s) {
  map_dfr(0:(folds - 1), function(f) {
    train <- filter(nets, stratum == s, burn_in_index %% folds != f)
    test <- filter(nets, stratum == s, burn_in_index %% folds == f)
    test$y_hat <- as.vector(predict(fit_effect(train), test))
    train_b <- filter(burn_ins, stratum == s, burn_in_index %% folds != f)
    test_b <- filter(burn_ins, stratum == s, burn_in_index %% folds == f)
    z_hat <- as.vector(predict(fit_prevalence(train_b), test_b))
    left_join(test, tibble(burn_in = test_b$burn_in, prevalence_z_hat = z_hat), by = "burn_in")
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
    prevalence_logit_rmse = rmse((prevalence_z_hat - qlogis(.data[[prevalence_measure]]))[branch == 1]),
    .groups = "drop"
  )
write_csv(validation, file.path(sim_dir, "emulator_validation.csv"))
saveRDS(cv, file.path(sim_dir, "emulator_cv.rds"))
cat("\nHeld-out error (5-fold CV by burn-in). y: log(cases with nets / without), no units; a: share of cases averted,",
    "1 - exp(y), no units; prevalence: logit PfPR2-10:\n")
print(as.data.frame(validation), digits = 3, row.names = FALSE)

# the figure: held-out against simulated (y, a), and the error in y against log EIR and against the half-life
blues <- c("#C6DBEF", "#08306B")
colour_m <- scale_colour_gradient(low = blues[1], high = blues[2], name = "Feeding\nsuccess s")
p_y <- ggplot(cv, aes(y, y_hat, colour = s_n0)) +
  geom_abline(colour = grey(0.6), linewidth = 0.3) +
  geom_point(size = 0.4) + colour_m +
  labs(x = "Simulated log(cases with nets / without)", y = "Emulated (held out)", title = "Log cases ratio") +
  theme_minimal(base_size = 9)
p_a <- ggplot(cv, aes(a, a_hat, colour = s_n0)) +
  geom_abline(colour = grey(0.6), linewidth = 0.3) +
  geom_point(size = 0.4) + colour_m + guides(colour = "none") +
  labs(x = "Simulated share of cases averted", y = "Emulated (held out)", title = "Cases averted") +
  theme_minimal(base_size = 9)
p_e <- ggplot(cv, aes(log_eir, y_hat - y, colour = s_n0)) +
  geom_hline(yintercept = 0, colour = grey(0.6), linewidth = 0.3) +
  geom_point(size = 0.3) + colour_m + guides(colour = "none") +
  facet_wrap(~ stratum, nrow = 2) +
  labs(x = "log EIR", y = "Held-out error in log cases ratio", title = "Error by stratum") +
  theme_minimal(base_size = 8)
p_h <- ggplot(cv, aes(half_life_years, y_hat - y, colour = s_n0)) +
  geom_hline(yintercept = 0, colour = grey(0.6), linewidth = 0.3) +
  geom_point(size = 0.3) + colour_m + guides(colour = "none") +
  scale_x_log10() +
  labs(x = "Half-life of insecticidal decay (years)", y = "Held-out error in log cases ratio",
       title = "Error by half-life") +
  theme_minimal(base_size = 8)
fig <- (p_y | p_a) / p_e / p_h + plot_layout(heights = c(1, 1.1, 0.7))
file <- file.path(sim_dir, "emulator_validation.png")
ggsave(file, fig, width = 9, height = 10, dpi = 200, bg = "white")
cat("wrote", file, "\n")
