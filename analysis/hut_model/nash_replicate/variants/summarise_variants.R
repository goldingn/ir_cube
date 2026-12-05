# Tables and the 2x2 figure for the four variants fitted by fit_variants.R.
# Writes to variants/: parameters.csv, fitted_eht_mortality.csv, convergence.csv,
# latent_bioassay.csv, latent_summary.csv, fig_variants_churcher51.png
suppressMessages({library(rstan); library(posterior); library(tidyverse)})
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
V <- file.path(HUT_CHECKS, "nash_replicate/variants")
fits <- map(c("v1", "v2", "v3", "v4"), ~readRDS(file.path(V, "fits", paste0(.x, ".rds"))))

# hut mortality h at bioassay mortality m (proportions); the Stan functions restated in mortality:
# logistic h = 1 / (1 + exp(-(m - a) b)); log-logistic h = 1 / (1 + (m / b)^-a), 0 at m = 0
hut_mortality <- function(m, a, b, form) {
  if (form == "logistic") plogis((m - a) * b) else plogis(a * (log(m) - log(b)))
}
param_label <- function(param, form) {
  case_when(
    param == "a" & form == "logistic" ~ "a: bioassay mortality at 50% EHT mortality (proportion)",
    param == "b" & form == "logistic" ~ "b: slope (logit EHT mortality per unit bioassay mortality)",
    param == "a" & form == "loglogistic" ~ "a: shape (unitless)",
    param == "b" & form == "loglogistic" ~ "b: scale = bioassay mortality at 50% EHT mortality (proportion)",
    param == "sigma" ~ "sigma: residual SD about the curve (logit EHT survival)",
    param == "sigma_b" ~ "sigma_b: SD of site effects (logit bioassay survival)",
    param == "sigma_h" ~ "sigma_h: SD of site effects (logit EHT survival)")
}
ci <- function(x) tibble(median = median(x), lower_95 = quantile(x, 0.025), upper_95 = quantile(x, 0.975))
labels <- function(f) tibble(variant = f$variant$id, form = f$variant$form, bioassay = f$variant$bioassay)

parameters <- map_dfr(fits, function(f) {
  p <- rstan::extract(f$fit, c("a", "b", "sigma", "sigma_b", "sigma_h"))
  map_dfr(names(p), ~ci(p[[.x]]) %>% mutate(parameter = .x, quantity = param_label(.x, f$variant$form))) %>%
    bind_cols(labels(f), .)
}) %>% mutate(across(c(median, lower_95, upper_95), ~signif(.x, 3)))
write_csv(parameters, file.path(V, "parameters.csv"))

m_table <- c(0, 0.05, 0.1, 0.2, 0.4, 0.6, 0.8, 1)
fitted <- map_dfr(fits, function(f) {
  p <- rstan::extract(f$fit, c("a", "b"))
  map_dfr(m_table, ~ci(100 * hut_mortality(.x, p$a, p$b, f$variant$form)) %>%
            mutate(bioassay_mortality_pct = 100 * .x)) %>%
    bind_cols(labels(f), .)
}) %>% mutate(across(c(median, lower_95, upper_95), ~round(.x, 1))) %>%
  rename(eht_mortality_pct_median = median, eht_mortality_pct_lower_95 = lower_95,
         eht_mortality_pct_upper_95 = upper_95)
write_csv(fitted, file.path(V, "fitted_eht_mortality.csv"))

convergence <- map_dfr(fits, function(f) {
  s <- summarise_draws(as_draws_array(as.array(f$fit)), rhat, ess_bulk, ess_tail)
  s <- s[s$variable != "lp__", ]
  bind_cols(labels(f), tibble(
    stan_file = f$variant$file, seed = f$seed, adapt_delta = f$adapt_delta, max_treedepth = 20, draws = 4000,
    n_quantities = nrow(s), max_rhat = max(s$rhat, na.rm = TRUE),
    min_ess_bulk = min(s$ess_bulk, na.rm = TRUE), min_ess_tail = min(s$ess_tail, na.rm = TRUE),
    divergences = get_num_divergent(f$fit), treedepth_hits = get_num_max_treedepth(f$fit),
    min_bfmi = min(get_bfmi(f$fit))))
}) %>% mutate(across(c(max_rhat, min_bfmi), ~round(.x, 4)), across(c(min_ess_bulk, min_ess_tail), round))
write_csv(convergence, file.path(V, "convergence.csv"))

# latent bioassay mortality per row = 1 - theta_b (theta_b: latent survival before the site effect)
latent <- map_dfr(fits, function(f) {
  ml <- 1 - rstan::extract(f$fit, "theta_b")$theta_b
  mt <- f$mt
  bind_cols(labels(f), tibble(row = seq_len(ncol(ml)), Trial_code = mt$Trial_code, Site = mt$Site,
                              bioassay_mortality = mt$Bioassay_N_dead / mt$Bioassay_N_tested,
                              eht_mortality = mt$N_dead / mt$N_total, rho = f$rho_b,
                              latent_mean = colMeans(ml), latent_sd = apply(ml, 2, sd)))
})
write_csv(mutate(latent, across(c(bioassay_mortality, eht_mortality, latent_mean, latent_sd), ~round(.x, 4))),
          file.path(V, "latent_bioassay.csv"))
latent_summary <- latent %>%
  mutate(band = cut(bioassay_mortality, c(-Inf, 0.2, 0.95, Inf),
                    labels = c("observed < 20%", "20-95%", "> 95%"))) %>%
  group_by(variant, form, bioassay, band) %>%
  summarise(n = n(), mean_observed_pct = 100 * mean(bioassay_mortality),
            mean_latent_pct = 100 * mean(latent_mean),
            median_abs_shift_pct = 100 * median(abs(latent_mean - bioassay_mortality)),
            median_latent_sd_pct = 100 * median(latent_sd), .groups = "drop") %>%
  mutate(across(where(is.double), ~round(.x, 1)))
write_csv(latent_summary, file.path(V, "latent_summary.csv"))

print(as.data.frame(parameters)); print(as.data.frame(fitted)); print(as.data.frame(convergence))
print(as.data.frame(latent_summary))

# figure -----------------------------------------------------------------

grid_m <- seq(0, 1, by = 0.005)

# Pointwise 95% band (coordinator's revised spec): at each bioassay level the 2.5% and 97.5%
# quantiles of the draws' curve values, and the pointwise median as the line. Built from the
# draws' actual curve values, so the log-logistic band closes at (0, 0) as every curve does.
pointwise_band <- function(h) {
  list(median = apply(h, 2, median), lower = apply(h, 2, quantile, 0.025),
       upper = apply(h, 2, quantile, 0.975))
}

curves <- map_dfr(fits, function(f) {
  p <- rstan::extract(f$fit, c("a", "b"))
  h <- sapply(grid_m, function(m) hut_mortality(m, p$a, p$b, f$variant$form))
  band <- pointwise_band(h)
  bind_cols(labels(f), tibble(m = grid_m, median = band$median, lower = band$lower,
                              upper = band$upper))
})

form_labels <- c(logistic = "Logistic", loglogistic = "Log-logistic")
model_labels <- c(binomial = "Binomial bioassay", betabinomial = "Beta-binomial bioassay (fixed rho)")
curve_colour <- "#1f4e79"
label_panels <- function(d) mutate(d, form = factor(form_labels[form], form_labels),
                                   bioassay = factor(model_labels[bioassay], model_labels))
cv <- label_panels(curves)
lt <- label_panels(latent)
# Churcher 2024's fitted curve as in their Fig S1A: their saved fit's medians (shape 0.54,
# scale 0.70); the printed 0.27 and 0.86 match neither their fit nor their figure
ref <- tibble(m = grid_m, h = hut_mortality(grid_m, a = 0.54, b = 0.70, "loglogistic"))

g <- ggplot(mapping = aes(x = 100 * m)) +
  geom_ribbon(data = cv, aes(ymin = 100 * lower, ymax = 100 * upper),
              fill = curve_colour, alpha = 0.18) +
  geom_line(data = cv, aes(y = 100 * median, linetype = "Fitted (pointwise median and 95% band)"),
            colour = curve_colour, linewidth = 0.8) +
  geom_line(data = ref, aes(y = 100 * h, linetype = "Churcher 2024 fit (shape 0.54, scale 0.70)"),
            colour = grey(0.15), linewidth = 0.6) +
  geom_segment(data = lt, aes(x = 100 * (latent_mean - latent_sd), xend = 100 * (latent_mean + latent_sd),
                              y = 100 * eht_mortality, yend = 100 * eht_mortality),
               colour = curve_colour, alpha = 0.5, linewidth = 0.4) +
  geom_point(data = lt, aes(x = 100 * bioassay_mortality, y = 100 * eht_mortality, shape = "Observed"),
             colour = grey(0.5), fill = NA, size = 1.8, stroke = 0.5) +
  geom_point(data = lt, aes(x = 100 * latent_mean, y = 100 * eht_mortality,
                            shape = "Latent bioassay (posterior mean ± SD)"),
             colour = curve_colour, fill = curve_colour, size = 1.4) +
  facet_grid(form ~ bioassay) +
  scale_linetype_manual(NULL, values = c("Fitted (pointwise median and 95% band)" = 1,
                                         "Churcher 2024 fit (shape 0.54, scale 0.70)" = 2)) +
  scale_shape_manual(NULL, values = c("Observed" = 21, "Latent bioassay (posterior mean ± SD)" = 16)) +
  coord_cartesian(xlim = c(0, 100), ylim = c(0, 100), expand = FALSE) +
  scale_x_continuous(breaks = seq(0, 100, 20)) +
  scale_y_continuous(breaks = seq(0, 100, 20)) +
  labs(x = "Bioassay mortality (%)", y = "EHT mortality (%)",
       title = "Churcher et al. 2024 model and 51 rows: four variants") +
  theme_minimal(base_size = 10) +
  theme(plot.background = element_rect(fill = "white", colour = NA),
        panel.spacing = unit(1, "lines"),
        legend.position = "bottom", legend.box = "vertical",
        legend.margin = margin(0, 0, 0, 0))
ggsave(file.path(V, "fig_variants_churcher51.png"), g, width = 8, height = 8, dpi = 300, bg = "white")
