# Fit 2 (nb25w3, linear k) against the same fit with joint_v5's pyr_form 3 (nb25w3_form3: pyrethroid hazard
# exp(a + b Phi^-1(k)) 2^(-A / T_pyr); PBO hazard phi eta1 (1 - k) as in the linear form; eta0 unused). Hut mortality of
# new nets at k = 0.5, 0.9, 0.99 at typical exposure and background; a, b; the high-k pyrethroid-only arms' fitted
# trial exposure (site + trial, log scale) and the curve at their k. Writes results/form3_*.csv.
source("/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/joint_v5/common.R")
DATA <- data_dir(6)
S2 <- "/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/nearby_v2/stage2"
sdat <- stan_data_v5(modifyList(default_opts_v5, list(phi_region = 1, data = 6)))
arms <- read_csv(file.path(DATA, "arms.csv"), show_col_types = FALSE) %>% mutate(l = sdat$lat_a, t = sdat$trial_a)
fits <- map(c(fit2 = "nb25w3", fit2_form3 = "nb25w3_form3"), function(n) {
  d <- map(readRDS(file.path(S2, "fits", paste0(n, ".rds")))$draws, ~ if (length(dim(.x)) == 1) as.vector(.x) else .x)
  for (v in c("phi_E", "ell_D", "a_probit", "b_probit", "sigma_x", "sigma_epsx")) if (!is.null(d[[v]])) d[[v]] <- as.vector(d[[v]])
  d
})
pyr_h <- function(d, k) if (is.null(d$a_probit)) d$eta0 + d$eta1 * k else exp(d$a_probit + d$b_probit * qnorm(k))
qsum <- function(x) c(mean = mean(x), lo = unname(quantile(x, 0.025)), hi = unname(quantile(x, 0.975)))
cur <- imap_dfr(fits, function(d, f) map_dfr(c(0.5, 0.9, 0.99), function(k) {
  bg <- exp(d$alpha); pyr <- pyr_h(d, k)
  H <- list(`Pyrethroid-only` = pyr, `PBO, West` = d$ell_B * pyr + d$phi * d$eta1 * (1 - k),
            `PBO, East` = d$ell_B * pyr + d$phi_E * d$eta1 * (1 - k), `Dual-AI` = d$ell_D * pyr + d$eta_chl)
  m24 <- map(H, ~ 1 - exp(-bg) * (1 - .x / (.x + d$kappa) * -expm1(-.x)))
  m72 <- map(H, ~ 1 - exp(-(1 + d$delta0) * bg - .x))
  m24$Difference <- m24$`Dual-AI` - m24$`Pyrethroid-only`; m72$Difference <- m72$`Dual-AI` - m72$`Pyrethroid-only`
  bind_rows(imap_dfr(m24, ~ as_tibble_row(c(net = .y, qsum(.x)))) %>% mutate(time = "24 h"),
            imap_dfr(m72, ~ as_tibble_row(c(net = .y, qsum(.x)))) %>% mutate(time = "72 h")) %>% mutate(k = k, fit = f)
})) %>% mutate(across(c(mean, lo, hi), as.numeric))
write_csv(cur %>% mutate(across(c(mean, lo, hi), ~ round(., 3))), file.path(S2, "results", "form3_hut_mortality_at_k.csv"))
print(cur %>% mutate(s = sprintf("%.2f (%.2f-%.2f)", mean, lo, hi)) %>% select(time, net, k, fit, s) %>%
        pivot_wider(names_from = fit, values_from = s) %>% arrange(time, net, k), n = 40, width = 200)
pars <- c("a_probit", "b_probit", "eta0", "eta1", "eta_chl", "phi", "phi_E", "ell_B", "kappa", "delta0", "sigma_c",
          "sigma_x", "sigma_epsx", "sigma_xi")
print(imap_dfr(fits, function(d, f) map_dfr(intersect(pars, names(d)), ~ tibble(par = .x, fit = f,
  s = sprintf("%.3f (%.3f-%.3f)", median(d[[.x]]), quantile(d[[.x]], 0.025), quantile(d[[.x]], 0.975))))) %>%
  pivot_wider(names_from = fit, values_from = s), n = 30)
ex <- imap_dfr(fits, function(d, f) {
  LE <- d$sigma_x * d$z_rx[, sdat$site_t] + d$sigma_epsx * d$z_epsx
  arms %>% filter(type == "pyrethroid", age_years == 0, l > 0) %>% rowwise() %>%
    mutate(fit = f, k_mean = mean(d$k[, l]), logE = mean(LE[, t]),
           m_obs = coalesce(d24, d72) / n,
           curve = { H <- pyr_h(d, d$k[, l]); bg <- exp(d$alpha)
             mean(if (!is.na(d24)) 1 - exp(-bg) * (1 - H / (H + d$kappa) * -expm1(-H)) else 1 - exp(-(1 + d$delta0) * bg - H)) }) %>%
    ungroup() %>% select(fit, arm_id, trial, n, m_obs, k_mean, curve, logE)
})
w <- ex %>% pivot_wider(names_from = fit, values_from = c(k_mean, curve, logE))
write_csv(w %>% mutate(across(where(is.double), ~ round(., 3))), file.path(S2, "results", "form3_pyrethroid_arms.csv"))
print(w %>% filter(k_mean_fit2 >= 0.9) %>% mutate(across(where(is.double), ~ round(., 2))), width = 200)
cat("SD of fitted log exposure over all new pyrethroid-only arms' trials: fit2", round(sd(w$logE_fit2), 2),
    "form3", round(sd(w$logE_fit2_form3), 2), "\n")
