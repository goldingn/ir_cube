# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# Denoised MINT effectiveness (draft): each setting's no-net cases the mean
# of its 6 runs; cases with nets at 60% use from a quadratic in log cases
# over the 9 net-use levels of each setting and resistance level. Needs
# mint_settings (R/net_effectiveness.R) and the tables of read_tables.R.
S <- "/home/nick/ir_cube_checks/2026-11-30_epi_impact/mint_noise"
tables <- readRDS(file.path(S, "tables.rds"))
keys <- c("currentPrevalence", "bitingPeople", "bitingIndoors",
          "seasonalityOfTransmission")
none_runs <- tables %>% filter(intervention == "none")
net_runs <- tables %>% filter(intervention == "llin")
net_fits <- net_runs %>%
  group_by(across(all_of(keys)), susceptibility) %>%
  group_modify(function(d, key) {
    fit <- lm(log(meanCases) ~ netUse + I(netUse^2), data = d)
    grid <- tibble(netUse = seq(0.2, 1, by = 0.01))
    tibble(nets_fit = exp(predict(fit, tibble(netUse = 0.6))),
           curve = list(mutate(grid, fit = exp(predict(fit, grid)))))
  }) %>% ungroup()
denoised <- none_runs %>%
  group_by(across(all_of(keys))) %>%
  summarise(none_mean = mean(meanCases), .groups = "drop") %>%
  right_join(select(net_fits, -curve), by = keys) %>%
  group_by(across(all_of(keys))) %>%
  mutate(effectiveness_denoised = (none_mean - nets_fit) /
           (none_mean - nets_fit[susceptibility == 1])) %>%
  ungroup()
