# High-k pyrethroid-only arms under each fit: posterior k, observed hut mortality, the fitted curve at typical exposure
# and the trial's fitted log exposure effect (site + trial), which is what lets the within-trial PIT look fine.
source("/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/joint_v5/common.R")
DATA <- data_dir(6)
S2 <- "/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/nearby_v2/stage2"
sdat <- stan_data_v5(modifyList(default_opts_v5, list(phi_region = 1, data = 6)))
arms <- read_csv(file.path(DATA, "arms.csv"), show_col_types = FALSE) %>% mutate(l = sdat$lat_a, t = sdat$trial_a)
ff <- c(baseline = file.path(V5, "fits", "v5_ell_dual0_phi_region_d6.rds"), fit1 = file.path(S2, "fits", "nb0.rds"),
        fit2 = file.path(S2, "fits", "nb25w3.rds"))
out <- imap_dfr(ff, function(f, nm) {
  d <- map(readRDS(f)$draws, ~ if (length(dim(.x)) == 1) as.vector(.x) else .x)
  LE <- as.vector(d$sigma_x) * d$z_rx[, sdat$site_t] + as.vector(d$sigma_epsx) * d$z_epsx   # draws x trials
  arms %>% filter(type == "pyrethroid", age_years == 0, l > 0) %>% rowwise() %>%
    mutate(fit = nm, k_mean = mean(d$k[, l]), logE = mean(LE[, t]), logE_lo = quantile(LE[, t], 0.025),
           logE_hi = quantile(LE[, t], 0.975),
           m_obs = coalesce(d24, d72) / n,
           curve = { H <- d$eta0 + d$eta1 * d$k[, l]; bg <- exp(d$alpha)
             mean(if (!is.na(d24)) 1 - exp(-bg) * (1 - H / (H + d$kappa) * -expm1(-H)) else 1 - exp(-(1 + d$delta0) * bg - H)) }) %>%
    ungroup()
})
w <- out %>% select(fit, arm_id, trial, n, m_obs, k_mean, curve, logE) %>%
  pivot_wider(names_from = fit, values_from = c(k_mean, curve, logE))
hi <- w %>% filter(k_mean_fit2 >= 0.9 | k_mean_baseline >= 0.9) %>% arrange(desc(k_mean_fit2))
print(hi %>% mutate(across(where(is.double), ~ round(., 2))), width = 250)
write_csv(w %>% mutate(across(where(is.double), ~ round(., 3))), file.path(S2, "results", "pyrethroid_arms_k_curve_exposure.csv"))
cat("mean fitted log exposure of trials with k >= 0.9 (fit2 k):",
    round(mean(hi$logE_fit2), 2), "; same trials, baseline:", round(mean(hi$logE_baseline), 2), "\n")
