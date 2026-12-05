# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# How much of e > 1 and of the band k* pattern is simulation noise or the
# linear interpolation. Denoised: no-net cases the mean of a setting's 6 runs
# (resistance can't affect them); net cases at 60% use from a quadratic in
# log cases over the 9 net use levels of each table. Noise: each run's cases
# times exp(sigma z), sigma from the setting's own run-to-run variation.
suppressPackageStartupMessages(library(tidyverse))
source("R/net_effectiveness.R")   # break_even, susceptibility_at
S <- "/home/nick/ir_cube_checks/2026-11-30_epi_impact/mint_noise"
t <- readRDS(file.path(S, "tables.rds"))
fits <- readRDS(file.path(S, "fits.rds")) %>% filter(degree == 2)
none <- t %>% filter(intervention == "none") %>%
  group_by(setting) %>%
  mutate(none_mean = mean(meanCases), sigma_none = sd(log(meanCases))) %>% ungroup() %>%
  select(setting, prevalence, susceptibility, none_raw = meanCases, none_mean, sigma_none)
sigma_nets <- fits %>% group_by(setting) %>% summarise(sigma_nets = median(resid_sd))
d <- none %>% left_join(select(fits, setting, susceptibility, nets_raw = raw_06, nets_fit = fitted_06),
                        by = c("setting", "susceptibility")) %>%
  left_join(sigma_nets, by = "setting") %>% arrange(setting, susceptibility)
cat("sigma (log cases) median: none", signif(median(unique(d$sigma_none)), 3),
    " nets", signif(median(sigma_nets$sigma_nets), 3), "\n")

effectiveness <- function(none, nets, susceptibility) {
  averted <- none - nets
  averted / averted[susceptibility == 1]
}
curves <- d %>% group_by(setting, prevalence) %>%
  mutate(e_raw = effectiveness(none_raw, nets_raw, susceptibility),
         e_dn = effectiveness(none_mean, nets_fit, susceptibility)) %>% ungroup()
cat("\ne > 1 (k < 1): raw", sum(curves$e_raw > 1 & curves$susceptibility < 1),
    " denoised", sum(curves$e_dn > 1 & curves$susceptibility < 1), "of 280\n")
cat("max e (k < 1): raw", round(max(curves$e_raw[curves$susceptibility < 1]), 3),
    " denoised", round(max(curves$e_dn[curves$susceptibility < 1]), 3), "\n")
cat("settings with e falling as mortality rises at some step: raw",
    sum(tapply(curves$e_raw, curves$setting, function(e) any(diff(e) < 0))),
    " denoised", sum(tapply(curves$e_dn, curves$setting, function(e) any(diff(e) < 0))), "of 56\n")

# band means and k*, linear or monotone cubic (Fritsch-Carlson) interpolation
band_k_star <- function(curves, e_col, method = "linear") {
  curves %>% group_by(prevalence, susceptibility) %>%
    summarise(e = mean(.data[[e_col]]), .groups = "drop_last") %>%
    summarise(k_star = {
      f <- if (method == "linear") approxfun(susceptibility, e) else
        splinefun(susceptibility, e, method = "monoH.FC")
      if (method != "linear" && is.unsorted(e)) f <- splinefun(susceptibility, e, method = "fmm")
      susceptibility_at(f, break_even)
    })
}
k <- band_k_star(curves, "e_raw") %>% rename(raw_linear = k_star) %>%
  left_join(band_k_star(curves, "e_raw", "spline") %>% rename(raw_spline = k_star), by = "prevalence") %>%
  left_join(band_k_star(curves, "e_dn") %>% rename(dn_linear = k_star), by = "prevalence") %>%
  left_join(band_k_star(curves, "e_dn", "spline") %>% rename(dn_spline = k_star), by = "prevalence")

# noise: simulate raw-like runs from the denoised values, 2000 times
set.seed(1)
sims <- map_dfr(1:2000, function(i) {
  sim <- d %>% mutate(none_sim = none_mean * exp(sigma_none * rnorm(n())),
                      nets_sim = nets_fit * exp(sigma_nets * rnorm(n()))) %>%
    group_by(setting, prevalence) %>%
    mutate(e_sim = effectiveness(none_sim, nets_sim, susceptibility)) %>% ungroup()
  band_k_star(sim, "e_sim") %>% mutate(sim = i)
})
noise <- sims %>% group_by(prevalence) %>%
  summarise(noise_sd = sd(k_star), noise_lo = quantile(k_star, 0.05), noise_hi = quantile(k_star, 0.95))
k <- left_join(k, noise, by = "prevalence")
cat("\nBand k* (bioassay mortality, %): raw/denoised, linear/monotone-spline interpolation;",
    "noise SD and 90% range of the raw linear k* from simulated noise\n")
print(as.data.frame(mutate(k, across(-prevalence, ~ round(100 * .x, 1)), prevalence = 100 * prevalence)))
# rank correlation of k* with prevalence, raw vs simulated
cat("\nSpearman cor(k*, prevalence): raw", round(cor(k$prevalence, k$raw_linear, method = "spearman"), 2),
    " denoised", round(cor(k$prevalence, k$dn_linear, method = "spearman"), 2), "\n")
# how big are the raw band differences relative to noise: SD of raw band k* across bands vs noise SD
cat("SD of raw band k* across bands:", round(100 * sd(k$raw_linear), 1),
    "; mean noise SD per band:", round(100 * mean(k$noise_sd), 1), "\n")
# the settings' e SD at each k from noise
e_noise <- map_dfr(1:500, function(i) {
  d %>% mutate(none_sim = none_mean * exp(sigma_none * rnorm(n())),
               nets_sim = nets_fit * exp(sigma_nets * rnorm(n()))) %>%
    group_by(setting) %>% mutate(e_sim = effectiveness(none_sim, nets_sim, susceptibility)) %>% ungroup()
}) %>% group_by(setting, prevalence, susceptibility) %>% summarise(sd = sd(e_sim), .groups = "drop")
cat("\nnoise SD of a setting's e at each k (median over settings):\n")
print(e_noise %>% group_by(susceptibility) %>% summarise(sd_median = round(median(sd), 3), sd_max = round(max(sd), 3)))
saveRDS(list(curves = curves, k = k, sims = sims), file.path(S, "propagate.rds"))
