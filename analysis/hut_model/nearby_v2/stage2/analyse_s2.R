# Stage 2 analysis (box). Run as: Rscript analyse_s2.R _d6 [extra fits]   ("_d6" makes joint_v5/predict.R read data_v6)
# Compares the baseline joint_v5 main fit on data_v6 (joint_v5/fits/v5_ell_dual0_phi_region_d6.rds) with the stage-2
# fits (fits/nb0.rds: new latent structure, no nearby; fits/nb25w3.rds: + nearby 25 km +-3 y; e variants if present):
#  (a) k per (population, net pyrethroid) of the treated hut arms: median and 95% interval, width ratio to baseline
#  (c) hut mortality of new nets at k = 0.5, 0.9, 0.99, typical exposure and background (trial and site effects 0, as
#      plot_24_72.R's curves), 24 h and 72 h; dual-AI minus pyrethroid-only; main hut parameters
#  (d) within-trial randomised PITs (joint_v5/predict.R's predict_arms with k, background and exposure at their fitted
#      values; dual-AI arm effects new), at the last printed time point and at 24 h, by net type and time-point group
# Writes results/*.csv and figures/pit_*.png.
source("/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/joint_v5/predict.R")
stopifnot(basename(DATA) == "data_v6")
S2 <- "/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/nearby_v2/stage2"
fit_files <- c(baseline = file.path(V5, "fits", "v5_ell_dual0_phi_region_d6.rds"),
               fit1 = file.path(S2, "fits", "nb0.rds"), fit2 = file.path(S2, "fits", "nb25w3.rds"),
               fit1e = file.path(S2, "fits", "nb0e.rds"), fit2e = file.path(S2, "fits", "nb25w3e.rds"))
fit_files <- fit_files[file.exists(fit_files)]
fits <- map(fit_files, function(f) {
  d <- readRDS(f)$draws
  d <- map(d, ~ if (length(dim(.x)) == 1) as.vector(.x) else .x)
  d$phi_E <- as.vector(d$phi_E); d$ell_D <- as.vector(d$ell_D)
  # predict_arms() also draws new-population latents from the baseline structure; with k fixed they are unused, so
  # the stage-2 fits get placeholders (keeps the random stream identical across fits)
  if (is.null(d$mu_bar)) { d$mu_bar <- 0 * d$alpha; d$beta_year <- 0 * d$alpha; d$sigma_b <- 0 * d$alpha + 1e-9 }
  stopifnot(ncol(d$k) == sdat$L)
  d
})
qsum <- function(x) c(mean = mean(x), med = median(x), lo = unname(quantile(x, 0.025)), hi = unname(quantile(x, 0.975)))

# (a) k of (population, net pyrethroid) pairs of treated arms
nb_counts <- read_csv(file.path(OUT_NB <- "/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/nearby_v2", "results",
                                "nearby_counts.csv"), show_col_types = FALSE) %>% select(site, n_nearby = `25 km, ±3 y`)
pops <- trials %>% group_by(population) %>% summarise(site = first(site), year = mean(year), .groups = "drop")
lat_tbl <- tibble(l = seq_len(sdat$L), population = pops$population[sdat$pop_l], pyrethroid = pyrethroids[sdat$pyr_l]) %>%
  left_join(pops, by = "population") %>% left_join(nb_counts, by = "site") %>%
  mutate(n_nearby = coalesce(n_nearby, 0L), has_own = l %in% sdat$lat_b)
own_mort <- bio %>% group_by(population, pyrethroid = insecticide) %>% summarise(own_mort = sum(D) / sum(N), n_tests = n(), .groups = "drop")
arm_pairs <- arms %>% mutate(l = sdat$lat_a) %>% filter(l > 0) %>% group_by(l) %>%
  summarise(arms = n(), net_types = paste(sort(unique(type)), collapse = "/"), .groups = "drop")
ka <- imap_dfr(fits, function(d, f) tibble(fit = f, l = seq_len(sdat$L), k_med = apply(d$k, 2, median),
  k_lo = apply(d$k, 2, quantile, 0.025), k_hi = apply(d$k, 2, quantile, 0.975), k_mean = colMeans(d$k))) %>%
  mutate(width = k_hi - k_lo)
kw <- ka %>% select(fit, l, k_med, k_lo, k_hi, width) %>%
  pivot_wider(names_from = fit, values_from = c(k_med, k_lo, k_hi, width)) %>%
  inner_join(arm_pairs, by = "l") %>% left_join(lat_tbl, by = "l") %>% left_join(own_mort, by = c("population", "pyrethroid")) %>%
  mutate(across(starts_with("width_") & !matches("baseline"), ~ . / width_baseline, .names = "ratio_{.col}"),
         any_high = pmax(!!!syms(grep("^k_med_", names(.), value = TRUE))) >= 0.5) %>%
  arrange(desc(any_high), desc(k_med_baseline))
write_csv(kw %>% mutate(across(where(is.double), ~ round(., 3))), file.path(S2, "results", "k_pairs.csv"))
print(kw %>% filter(any_high) %>% select(population, site, year, pyrethroid, own_mort, n_nearby, starts_with("k_med"), starts_with("ratio")), width = 250, n = 40)
print(kw %>% summarise(across(starts_with("ratio_"), list(med = median, med_own = ~ median(.[has_own]), med_noown = ~ median(.[!has_own])))), width = 250)

# (c) hut mortality at fixed k, typical exposure/background, new nets
kv <- c(0.5, 0.9, 0.99)
cur <- imap_dfr(fits, function(d, f) {
  bg <- exp(d$alpha)
  map_dfr(kv, function(k) {
    pyr <- d$eta0 + d$eta1 * k
    H <- list(`Pyrethroid-only` = pyr, `PBO, West` = d$ell_B * pyr + d$phi * d$eta1 * (1 - k),
              `PBO, East` = d$ell_B * pyr + d$phi_E * d$eta1 * (1 - k), `Dual-AI` = d$ell_D * pyr + d$eta_chl)
    m24 <- map(H, ~ 1 - exp(-bg) * (1 - .x / (.x + d$kappa) * -expm1(-.x)))
    m72 <- map(H, ~ 1 - exp(-(1 + d$delta0) * bg - .x))
    m24$`Dual-AI minus pyrethroid-only` <- m24$`Dual-AI` - m24$`Pyrethroid-only`
    m72$`Dual-AI minus pyrethroid-only` <- m72$`Dual-AI` - m72$`Pyrethroid-only`
    bind_rows(imap_dfr(m24, ~ as_tibble_row(c(net = .y, qsum(.x)))) %>% mutate(time = "24 h"),
              imap_dfr(m72, ~ as_tibble_row(c(net = .y, qsum(.x)))) %>% mutate(time = "72 h")) %>% mutate(k = k)
  }) %>% mutate(fit = f)
}) %>% mutate(across(c(mean, med, lo, hi), as.numeric))
write_csv(cur %>% mutate(across(c(mean, med, lo, hi), ~ round(., 3))), file.path(S2, "results", "hut_mortality_at_k.csv"))
pars <- c("eta0", "eta1", "eta_chl", "phi", "phi_E", "ell_B", "kappa", "delta0", "sigma_c", "alpha", "rho_h")
par_tbl <- imap_dfr(fits, function(d, f) map_dfr(pars, ~ as_tibble_row(c(par = .x, qsum(d[[.x]])))) %>% mutate(fit = f)) %>%
  mutate(across(c(mean, med, lo, hi), as.numeric))
extra <- imap_dfr(fits[names(fits) != "baseline"], function(d, f) {
  v <- list(sigma_a = d$sigma_a, sigma_g = d$sigma_g, sigma_d = d$sigma_d, sigma_e = d$sigma_e)
  for (r in 1:5) v[[paste0("beta[", c("West of Ghana", "East of Ghana", "Cameroon", "East Africa", "Ethiopia")[r], "]")]] <- d$beta[, r]
  map_dfr(names(v)[!map_lgl(v, is.null)], ~ as_tibble_row(c(par = .x, qsum(v[[.x]])))) %>% mutate(fit = f)
}) %>% mutate(across(c(mean, med, lo, hi), as.numeric))
write_csv(bind_rows(par_tbl, extra) %>% mutate(across(c(mean, med, lo, hi), ~ round(., 3))), file.path(S2, "results", "parameters.csv"))
print(cur %>% mutate(s = sprintf("%.2f (%.2f-%.2f)", mean, lo, hi)) %>% select(time, net, k, fit, s) %>%
        pivot_wider(names_from = fit, values_from = s), n = 100, width = 250)
print(bind_rows(par_tbl, extra) %>% mutate(s = sprintf("%.3f (%.3f-%.3f)", med, lo, hi)) %>% select(par, fit, s) %>%
        pivot_wider(names_from = fit, values_from = s), n = 50, width = 250)

# (d) within-trial PITs
tp <- case_when(!is.na(arms$d24) & !is.na(arms$d72) ~ "Both", is.na(arms$d24) ~ "72 h only", TRUE ~ "24 h only")
pit_all <- imap_dfr(fits[intersect(c("baseline", "fit1", "fit2", "fit2e"), names(fits))], function(d, f) {
  set.seed(2026); X <- predict_arms(d, fixed = c("k", "bg", "ex"))
  set.seed(2026); X24 <- predict_arms(d, at24 = TRUE, fixed = c("k", "bg", "ex"))
  kmean <- colMeans(d$k)
  bind_rows(tibble(fit = f, at = "Last printed", arm_id = arms$arm_id, pit = pits(X, x_obs)),
            tibble(fit = f, at = "24 h", arm_id = arms$arm_id, pit = pits(X24, coalesce(as.numeric(x_obs24), -1))) %>%
              filter(!is.na(arms$d24))) %>%
    left_join(tibble(arm_id = arms$arm_id, type = arms$type, age = arms$age_years, panel = panel, timepoints = tp,
                     k_fit = if_else(sdat$lat_a > 0, kmean[pmax(sdat$lat_a, 1)], NA_real_),
                     has_own = sdat$lat_a %in% sdat$lat_b), by = "arm_id")
})
write_csv(pit_all, file.path(S2, "results", "pit_within_trial.csv"))
pit_sum <- function(...) pit_all %>% group_by(...) %>% summarise(n = n(), mean_pit = round(mean(pit), 2),
  out95 = round(mean(pit < 0.025 | pit > 0.975), 2), ks_p = signif(ks.test(pit, "punif")$p.value, 2), .groups = "drop")
print(pit_sum(at, panel, fit) %>% pivot_wider(names_from = fit, values_from = c(n, mean_pit, out95, ks_p)), n = 50, width = 250)
print(pit_sum(at, timepoints, type = type != "untreated", fit) %>% filter(at == "Last printed") %>%
        pivot_wider(names_from = fit, values_from = c(n, mean_pit, out95, ks_p)), n = 50, width = 250)
print(pit_sum(at, khigh = cut(k_fit, c(0, 0.25, 0.5, 1)), fit) %>% filter(at == "Last printed") %>%
        pivot_wider(names_from = fit, values_from = c(n, mean_pit, out95, ks_p)), n = 50, width = 250)
theme_fig <- theme_classic(base_size = 9) + theme(strip.background = element_blank(), strip.text = element_text(face = "bold", size = 9))
pf <- pit_all %>% filter(at == "Last printed", fit %in% c("baseline", "fit2")) %>%
  mutate(fit = recode(fit, baseline = "Baseline", fit2 = "Nearby 25 km"))
n_per <- pf %>% count(fit, panel)
h1 <- ggplot(pf, aes(pit)) + geom_histogram(breaks = seq(0, 1, by = 0.1), fill = grey(0.6), colour = "white", linewidth = 0.3) +
  geom_hline(data = n_per, aes(yintercept = n / 10), linetype = "22", colour = grey(0.3)) +
  facet_grid(fit ~ panel, scales = "free_y") + scale_x_continuous(breaks = c(0, 0.5, 1), name = "PIT, within trial") +
  ylab("Hut arms") + theme_fig
ggsave(file.path(S2, "figures", "pit_hist_net_type.png"), h1, width = 8.5, height = 3.6, dpi = 300, bg = "white")
pt <- pf %>% filter(type != "untreated") %>% mutate(timepoints = factor(timepoints, c("Both", "72 h only", "24 h only")))
n_tp <- pt %>% count(fit, timepoints)
h2 <- ggplot(pt, aes(pit)) + geom_histogram(breaks = seq(0, 1, by = 0.1), fill = grey(0.6), colour = "white", linewidth = 0.3) +
  geom_hline(data = n_tp, aes(yintercept = n / 10), linetype = "22", colour = grey(0.3)) +
  facet_grid(fit ~ timepoints, scales = "free_y") + scale_x_continuous(breaks = c(0, 0.5, 1), name = "PIT, within trial") +
  ylab("Treated hut arms") + theme_fig
ggsave(file.path(S2, "figures", "pit_hist_timepoints.png"), h2, width = 6, height = 3.6, dpi = 300, bg = "white")
h3 <- ggplot(filter(pf, type != "untreated"), aes(k_fit, pit, shape = has_own)) +
  geom_hline(yintercept = c(0.025, 0.975), linetype = "22", colour = grey(0.7)) + geom_hline(yintercept = 0.5, colour = grey(0.7)) +
  geom_point(size = 1.1, colour = grey(0.35)) +
  facet_grid(fit ~ factor(c(pyrethroid = "Pyrethroid-only", pbo = "PBO", dual = "Dual-AI")[type], c("Pyrethroid-only", "PBO", "Dual-AI"))) +
  scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1), labels = c("No own bioassay", "Own bioassay"), name = NULL) +
  scale_x_continuous(labels = scales::percent, limits = c(0, 1), name = "Bioassay mortality k (posterior mean)") +
  ylab("PIT, within trial") + theme_fig + theme(legend.position = "bottom")
ggsave(file.path(S2, "figures", "pit_vs_k.png"), h3, width = 7.2, height = 4.6, dpi = 300, bg = "white")
