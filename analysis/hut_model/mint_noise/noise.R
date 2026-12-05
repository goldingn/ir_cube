# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# Simulation noise in the MINT tables (no prior nets or IRS): the no-net runs
# across resistance levels, and the llin runs across net use, smoothed.
suppressPackageStartupMessages(library(tidyverse))
S <- "/home/nick/ir_cube_checks/2026-11-30_epi_impact/mint_noise"
t <- readRDS(file.path(S, "tables.rds"))
llin <- t %>% filter(intervention == "llin") %>% arrange(setting, susceptibility, netUse)
cat("min llin meanCases:", signif(min(llin$meanCases), 3), "; zeros:", sum(llin$meanCases <= 0), "\n")
# smooth each table's cases over net use: log cases, polynomial of degree 2 or 3
fits <- llin %>% group_by(setting, prevalence, susceptibility) %>%
  group_modify(function(d, key) {
    out <- map_dfr(2:3, function(deg) {
      m <- lm(log(meanCases) ~ poly(netUse, deg), data = d)
      tibble(degree = deg, resid_sd = summary(m)$sigma,
             fitted_06 = exp(predict(m, newdata = tibble(netUse = 0.6))),
             raw_06 = d$meanCases[near(d$netUse, 0.6)])
    })
    out
  }) %>% ungroup()
fits %>% group_by(degree) %>%
  summarise(resid_sd_median = median(resid_sd), resid_sd_q90 = quantile(resid_sd, 0.9),
            dev_06_median = median(abs(log(raw_06 / fitted_06)))) %>% print()
cat("\nby prevalence (degree 3): residual SD of log cases\n")
fits %>% filter(degree == 3) %>% group_by(prevalence) %>%
  summarise(resid_sd_median = median(resid_sd), resid_sd_max = max(resid_sd)) %>% print()
saveRDS(fits, file.path(S, "fits.rds"))
