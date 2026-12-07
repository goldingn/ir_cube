# The emulator of the simulations (design.R; runs in <HUT_OUT>/sim/runs), per stratum. EIR is the no-intervention EIR
# throughout: malariasimulation's init_EIR, the EIR at equilibrium without vector control, which fixes the mosquito
# population for the whole run (the EIR during and after the history is lower, an output)
#   effect      y = log(cases with the switch's campaign / cases without it, branch 0 of the same burn-in), a
#               tensor-product smooth of log EIR, the bioassay mortality k (which sets the history's nets), the new
#               net's feeding success s = s_n0, the share of blocked attempts killed q = dn0 / (dn0 + rn0), log gamman
#               and rnm: te(log_eir, k, s_n0, q_kill, log_g, rnm), cubic regression splines, basis effect_basis,
#               fitted for speed by fast REML with discretised covariates (bam(), method fREML, discrete), or by
#               gam()'s REML where bam() does not converge
#   prevalence  logit PfPR2-10 without nets (no_nets.R: the annual mean in the last year), a smooth of log EIR fitted
#               to the stratum's no-net runs: s(log_eir), cubic regression spline, basis 10, REML.
#               It takes prevalence without vector control (a map cell's PfPR in 2000, or a prevalence level) to the
#               log EIR of the simulations
# Also printed: the range of the burn-ins' annual mean PfPR2-10 in the year before the switch, with the history's nets.
# Validation: 5-fold cross-validation by burn-in within each stratum (fold = Sobol index mod 5), every burn-in's
# branches predicted from the fit without it, and by no-net run within each stratum (fold = run number mod 5).
# Reported held-out errors: in y; in the share of cases averted, A = 1 - exp(y); and in logit prevalence without
# nets. The errors in A also by prevalence band: each burn-in's prevalence without nets at its EIR (the stratum's
# prevalence smooth), in the band of its nearest prevalence level (breaks at the levels' midpoints, as the map's
# cells), from 2.5% to 65% (half a band beyond the lowest and highest levels), the strata pooled.
# Writes <HUT_OUT>/sim/emulator.rds, outputs/epi_impact/emulator_validation.csv,
# outputs/epi_impact/emulator_validation_bands.csv and figures/epi_impact/emulator_validation.png.
#   Rscript analysis/hut_model/simulation/emulator.R
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "simulation/settings.R"))
suppressMessages({
  library(tidyverse)
  library(mgcv)
  library(patchwork)
})
# the runs, and the burn-ins' prevalence before the switch
design <- read_csv(file.path(sim_dir, "design.csv"), show_col_types = FALSE)
files <- file.path(sim_dir, "runs", paste0(design$run, ".rds"))
burn_files <- file.path(sim_dir, "burn_ins", paste0(unique(design$burn_in), ".rds"))
stopifnot(all(file.exists(c(files, burn_files))))
runs <- map_dfr(files, readRDS) %>%
  select(all_of(names(design)), starts_with("cases"))
burn <- map_dfr(burn_files, readRDS) %>%
  select(stratum, burn_in, log_eir, k, pfpr_2_10_mean365)
no_nets <- map_dfr(list.files(file.path(sim_dir, "no_nets"), "\\.rds$", full.names = TRUE), readRDS) %>%
  arrange(stratum, log_eir) %>%
  group_by(stratum) %>%
  mutate(fold = row_number() %% 5) %>%
  ungroup()
stopifnot(setequal(no_nets$stratum, strata$stratum))
if (any(no_nets$pfpr_2_10_last == 0)) {
  message(sum(no_nets$pfpr_2_10_last == 0), " runs without nets with no prevalence: left out of the no-net smooth")
  no_nets <- filter(no_nets, pfpr_2_10_last > 0)
}

# the net branches, with y = log(cases with the switch's campaign / cases without it), branch 0 of the same burn-in.
# Cases are floored at one case in 3 years in 100,000 people (the simulated population), so that a branch without
# cases keeps a finite y; reported when it happens
floor_cases <- 1 / (malsim_population * post_years)
if (any(runs$cases < floor_cases)) {
  message(sum(runs$cases < floor_cases), " runs with no cases: floored at ", signif(floor_cases, 3),
          " per person per year")
}
nets <- runs %>%
  group_by(burn_in) %>%
  mutate(cases_0 = cases[branch == 0]) %>%
  ungroup() %>%
  filter(branch > 0) %>%
  mutate(y = log(pmax(cases, floor_cases) / pmax(cases_0, floor_cases)),
         log_g = log(gamman_days))
cat(n_distinct(runs$burn_in), "burn-ins,", nrow(nets), "net branches\n")
cat("Annual mean PfPR2-10 (%) in the year before the switch, with the history's nets, by stratum: lowest and highest",
    "over the burn-ins, with their EIR (infectious bites per person per year) and bioassay mortality k:\n")
burn %>%
  group_by(stratum) %>%
  summarise(lowest = 100 * min(pfpr_2_10_mean365),
            eir_lowest = exp(log_eir[which.min(pfpr_2_10_mean365)]),
            k_lowest = k[which.min(pfpr_2_10_mean365)],
            highest = 100 * max(pfpr_2_10_mean365),
            eir_highest = exp(log_eir[which.max(pfpr_2_10_mean365)]),
            k_highest = k[which.max(pfpr_2_10_mean365)]) %>%
  as.data.frame() %>%
  print(digits = 3, row.names = FALSE)

# the bases of the effect's margins: log EIR, k, s_n0, q_kill, log gamman, rnm (1,728 coefficients)
effect_basis <- c(4, 3, 4, 3, 4, 3)
# bam()'s fREML iteration can fail to converge, with one smoothing parameter running off to infinity, and leave a
# poor fit: then the fit is redone by gam()'s REML, slower but reliable (reported)
fit_effect <- function(data) {
  form <- y ~ te(log_eir, k, s_n0, q_kill, log_g, rnm, bs = "cr", k = effect_basis)
  tryCatch(bam(form, data = data, method = "fREML", discrete = TRUE),
           warning = function(w) {
             message("bam() warned (", conditionMessage(w), "): refitted by gam()")
             gam(form, data = data, method = "REML")
           })
}
# the effect's fit without what prediction does not use, its penalty and covariance matrices (each 1,728 x 1,728),
# which would make the emulator about 2 GB
for_prediction <- function(fit) {
  fit$smooth <- lapply(fit$smooth, function(sm) {
    sm$S <- NULL
    sm
  })
  fit[c("R", "Vp", "Ve", "Vc")] <- NULL
  fit
}
fit_no_net <- function(data) {
  data$z <- qlogis(data$pfpr_2_10_last)
  gam(z ~ s(log_eir, bs = "cr", k = 10), data = data, method = "REML")
}

emulator <- lapply(strata$stratum, function(s) {
  list(
    effect = for_prediction(fit_effect(filter(nets, stratum == s))),
    prevalence = fit_no_net(filter(no_nets, stratum == s)),
    log_eir_range = range(nets$log_eir[nets$stratum == s]),
    s_range = c(0, s_max), q_range = c(0, q_max),
    log_g_range = log(year * half_life_range / log(2)), rnm_range = rnm_range
  )
})
saveRDS(emulator, file.path(sim_dir, "emulator.rds"))
cat(format(Sys.time(), "%H:%M"), "emulator fitted\n")
# the no-intervention EIR at no-net PfPR2-10 5%, 10% and 60%, against the burn-ins' range (curves.R stops if a
# prevalence level lies outside it)
eir_at <- function(s, p) {
  em <- emulator[[s]]
  grid <- seq(min(no_nets$log_eir), max(no_nets$log_eir), length.out = 2001)   # the no-net runs' range
  z <- as.vector(predict(em$prevalence, tibble(log_eir = grid)))
  if (qlogis(p) < min(z) || qlogis(p) > max(z)) return(NA_real_)
  exp(approx(z, grid, xout = qlogis(p), ties = mean)$y)
}
cat("No-intervention EIR (infectious bites per person per year) at no-net PfPR2-10 of 5%, 10% and 60%, and the",
    "burn-ins' range:\n")
print(as.data.frame(tibble(stratum = strata$stratum, seasonality = strata$seasonality,
                           eir_5 = map_dbl(stratum, eir_at, 0.05), eir_10 = map_dbl(stratum, eir_at, 0.1),
                           eir_60 = map_dbl(stratum, eir_at, 0.6),
                           burn_in_min = map_dbl(emulator, ~ exp(.x$log_eir_range[1])),
                           burn_in_max = map_dbl(emulator, ~ exp(.x$log_eir_range[2])))), digits = 3, row.names = FALSE)

# cross-validation
folds <- 5
cv <- map_dfr(strata$stratum, function(s) {
  held_out <- map_dfr(0:(folds - 1), function(f) {
    train <- filter(nets, stratum == s, burn_in_index %% folds != f)
    test <- filter(nets, stratum == s, burn_in_index %% folds == f)
    test$y_hat <- as.vector(predict(fit_effect(train), test, discrete = FALSE))
    test
  })
  cat(format(Sys.time(), "%H:%M"), "stratum", s, "cross-validated\n")
  held_out
}) %>%
  mutate(a = 1 - exp(y), a_hat = 1 - exp(y_hat))

no_net_cv <- map_dfr(strata$stratum, function(s) {
  map_dfr(0:(folds - 1), function(f) {
    test <- filter(no_nets, stratum == s, fold == f)
    mutate(test, z_hat = as.vector(predict(fit_no_net(filter(no_nets, stratum == s, fold != f)), test)))
  })
})

rmse <- function(x) sqrt(mean(x^2))
no_net_rmse <- no_net_cv %>%
  mutate(stratum = as.character(stratum)) %>%
  bind_rows(mutate(no_net_cv, stratum = "all")) %>%
  group_by(stratum) %>%
  summarise(no_net_prevalence_logit_rmse = rmse(z_hat - qlogis(pfpr_2_10_last)), .groups = "drop")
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
    .groups = "drop"
  ) %>%
  left_join(no_net_rmse, by = "stratum")
write_csv(validation, file.path(epi_dir("outputs"), "emulator_validation.csv"))
cat("\nHeld-out error (5-fold CV by burn-in). y: log(cases with the campaign / without), no units; a: share of cases",
    "averted, 1 - exp(y), no units; prevalence: logit PfPR2-10 without nets:\n")
print(as.data.frame(validation), digits = 3, row.names = FALSE)

# by prevalence band
mids <- (head(prevalence_levels, -1) + tail(prevalence_levels, -1)) / 2
edges <- c(0, 0.025, mids, 0.65, 1)
band_names <- c("below 2.5%", paste0(100 * prevalence_levels, "%"), "above 65%")
cv_bands <- cv %>%
  group_by(stratum) %>%
  mutate(prevalence = plogis(as.vector(predict(emulator[[stratum[1]]]$prevalence, tibble(log_eir = log_eir))))) %>%
  ungroup() %>%
  mutate(band = factor(band_names[findInterval(prevalence, edges, rightmost.closed = TRUE)], band_names)) %>%
  group_by(band, .drop = FALSE) %>%
  summarise(burn_ins = n_distinct(burn_in), a_rmse = rmse(a_hat - a), a_q95_abs = quantile(abs(a_hat - a), 0.95),
            a_max_abs = max(abs(a_hat - a)), .groups = "drop")
write_csv(cv_bands, file.path(epi_dir("outputs"), "emulator_validation_bands.csv"))
cat("\nHeld-out error in a by prevalence band (PfPR2-10 without nets at the burn-in's EIR; bands of the prevalence",
    "levels, as the map's cells), the strata pooled:\n")
print(as.data.frame(cv_bands), digits = 3, row.names = FALSE)

# the figure: held-out against simulated (y, a), and the error in y against log EIR and against the half-life
blues <- c("#C6DBEF", "#08306B")
colour_m <- scale_colour_gradient(low = blues[1], high = blues[2], name = "Feeding\nsuccess s")
p_y <- ggplot(cv, aes(y, y_hat, colour = s_n0)) +
  geom_abline(colour = grey(0.6), linewidth = 0.3) +
  geom_point(size = 0.4) + colour_m +
  labs(x = "Simulated log(cases with campaign / without)", y = "Emulated (held out)", title = "Log cases ratio") +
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
file <- file.path(epi_dir("figures"), "emulator_validation.png")
ggsave(file, fig, width = 9, height = 10, dpi = 200, bg = "white")
cat("wrote", file, "\n")
