# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# Checks of the data_v6 refit of the main model (2 Dec 2026), after residuals.R has run on it:
#   (a) parameters, data_v5 fit vs data_v6 fit: median and 95% interval
#   (c) the 13 unpublished Churcher compilation trials (sites churcher_*, no bioassays, 72 h only): within-trial PIT
#       of their arms, and their fitted k (median, 95% interval) against the prior k of a population with no bioassay
#       (same pyrethroid and year: 1 - logit^-1(mu_bar + m_i + beta (y - 2015)/10 + sigma_c z), z ~ N(0, 1), over the
#       posterior draws); prior_q = prior probability that k is below the fitted median; z_med = posterior median of
#       the population's standardised effect z_c (implied by its fitted k)
#   (d) PBO arms' within-trial PIT by 5 regions of site country
# Writes ppc/checks_d6_params.csv, ppc/checks_d6_churcher.csv, ppc/checks_d6_pbo_regions.csv.
source("/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/joint_v5/common.R")
args <- c(commandArgs(TRUE), "v5_ell_dual0_phi_region", "v5_ell_dual0_phi_region_d6")[1:2]
rd <- function(n) map(readRDS(file.path(V5, "fits", paste0(n, ".rds")))$draws,
                      ~ if (length(dim(.x)) == 1) as.vector(.x) else .x)
d5 <- rd(args[1]); d6 <- rd(args[2])
summ <- function(x) sprintf("%.2f (%.2f to %.2f)", median(x), quantile(x, 0.025), quantile(x, 0.975))
pars <- list(eta0 = "eta0", eta1 = "eta1", eta_chl = "eta_chl", phi = "phi", phi_E = "phi_E", kappa = "kappa",
             delta0 = "delta0", alpha = "alpha", sigma_c = "sigma_c", sigma_b = "sigma_b",
             `T_half pyrethroid` = c("T_half", 1), `T_half PBO` = c("T_half", 2),
             `T_half chlorfenapyr` = c("T_half", 3), rho_h = "rho_h")
get <- function(d, p) { x <- d[[p[1]]]; if (length(p) == 2) x[, as.integer(p[2])] else as.vector(x) }
units <- c(eta0 = "hazard (per exposure)", eta1 = "hazard (per exposure)", eta_chl = "hazard (per exposure)",
           phi = "proportion", phi_E = "proportion", kappa = "hazard", delta0 = "proportion (extra background)",
           alpha = "log hazard", sigma_c = "logit SD", sigma_b = "logit SD", `T_half pyrethroid` = "years",
           `T_half PBO` = "years", `T_half chlorfenapyr` = "years", rho_h = "proportion")
tab <- tibble(parameter = names(pars), unit = units[names(pars)],
              data_v5 = map_chr(pars, ~ summ(get(d5, .x))), data_v6 = map_chr(pars, ~ summ(get(d6, .x))))
# rho_h may be a vector (one per something); report each element if so
if (!is.null(dim(d6$rho_h))) message("rho_h has dim ", paste(dim(d6$rho_h), collapse = "x"))
print(tab, n = 30, width = 200)
write_csv(tab, file.path(V5, "ppc", "checks_d6_params.csv"))

# (c)
use_data_of_fit(args[2])
sdat <- stan_data_v5(modifyList(default_opts_v5, list(phi_region = 1, data = 6)))
arms <- read_csv(file.path(DATA, "arms.csv"), show_col_types = FALSE) %>% mutate(lat = sdat$lat_a)
trials <- read_csv(file.path(DATA, "trials.csv"), show_col_types = FALSE)
pit <- read_csv(file.path(V5, "ppc", paste0("pit_", args[2], ".csv")), show_col_types = FALSE)
ch_tr <- trials %>% filter(str_detect(site, "^churcher_"))
lat_ch <- arms %>% filter(trial %in% ch_tr$trial, lat > 0) %>% distinct(trial, pyrethroid, lat)
stopifnot(nrow(ch_tr) == 13, !any(lat_ch$lat %in% sdat$lat_b))
set.seed(2026)
ch <- lat_ch %>% rowwise() %>% mutate(
  yp = sdat$year_p[sdat$pop_l[lat]], i = sdat$pyr_l[lat],
  k_fit = list(d6$k[, lat]),
  u_mean = list(d6$mu_bar + d6$m[, i] + d6$beta_year * yp),
  k_prior = list(1 - plogis(u_mean + d6$sigma_c * rnorm(length(u_mean)))),
  z = median((qlogis(1 - k_fit) - u_mean) / d6$sigma_c),
  k_med = median(k_fit), k_lo = quantile(k_fit, 0.025), k_hi = quantile(k_fit, 0.975),
  prior_med = median(k_prior), prior_lo = quantile(k_prior, 0.025), prior_hi = quantile(k_prior, 0.975),
  prior_q = mean(k_prior < k_med)) %>% ungroup() %>%
  select(trial, pyrethroid, k_med, k_lo, k_hi, prior_med, prior_lo, prior_hi, prior_q, z)
pits_ch <- pit %>% filter(check == "Within trial") %>%
  left_join(select(arms, arm_id, trial, d72, n), by = "arm_id") %>% filter(trial %in% ch_tr$trial) %>%
  group_by(trial) %>% summarise(pit = paste(sprintf("%s %.2f", type, pit), collapse = "; "), .groups = "drop")
ch <- left_join(ch, pits_ch, by = "trial") %>% left_join(select(ch_tr, trial, site), by = "trial")
print(ch %>% mutate(across(where(is.numeric), ~ round(.x, 2))), n = 20, width = 250)
cat("within-trial PIT of Churcher compilation arms:\n")
print(pit %>% filter(check == "Within trial", arm_id %in% arms$arm_id[arms$trial %in% ch_tr$trial]) %>%
        group_by(type) %>% summarise(n = n(), mean_pit = round(mean(pit), 2), n_out_95 = sum(pit < 0.025 | pit > 0.975),
                                     .groups = "drop"))
write_csv(ch, file.path(V5, "ppc", "checks_d6_churcher.csv"))

# (d)
country <- str_extract(trials$site, "[^_]+$")
region5 <- c(Cotedivoire = "West of Ghana", BurkinaFaso = "West of Ghana", Benin = "East of Ghana",
             Togo = "East of Ghana", Nigeria = "East of Ghana", Cameroon = "Cameroon", Tanzania = "East Africa",
             Uganda = "East Africa", Kenya = "East Africa", Ethopia = "Ethiopia", Ethiopia = "Ethiopia")
pbo <- pit %>% filter(check == "Within trial", type == "pbo") %>%
  left_join(select(arms, arm_id, trial), by = "arm_id") %>%
  mutate(region5 = factor(region5[country[match(trial, trials$trial)]],
                          levels = c("West of Ghana", "East of Ghana", "Cameroon", "East Africa", "Ethiopia")))
stopifnot(!any(is.na(pbo$region5)))
reg <- pbo %>% group_by(region5, model_region = region) %>%
  summarise(n_arms = n(), n_trials = n_distinct(trial), n_new = sum(age == 0), mean_pit = round(mean(pit), 2),
            se = round(sd(pit) / sqrt(n()), 2), n_below_10 = sum(pit < 0.1), n_above_90 = sum(pit > 0.9),
            .groups = "drop")
print(reg, width = 200)
write_csv(reg, file.path(V5, "ppc", "checks_d6_pbo_regions.csv"))
