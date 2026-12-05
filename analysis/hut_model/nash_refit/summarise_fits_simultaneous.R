# Tables and figures from the fits in fits/ (made by fit_models.R).
#
#   cd <this folder>; Rscript summarise_fits.R
#
# Writes to outputs/:
# - fit_summary.csv: parameters and fitted EHT mortality, median and 95% CrI
# - convergence.csv: sampler and convergence diagnostics per fit
# - latent_bioassay.csv: per row, observed and latent bioassay mortality
# - latent_summary.csv: how far the latent values move, per fit
# - fig_<data set>.png: data, latent values and fitted curves

source("prepare_data.R")
library(posterior)

ds <- data_sets()

fits <- list.files("fits", pattern = "__.*\\.rds$", full.names = TRUE) %>%
  map(readRDS)
specs <- map_dfr(fits, "spec")

# hut mortality h at bioassay mortality m (proportions), Nash eqs 6-7 in
# mortality: logistic h = 1 / (1 + exp(-(m - a) b)); log-logistic
# h = 1 / (1 + (m / b)^-a), which is 0 at m = 0
hut_mortality <- function(m, a, b, form) {
  if (form == "logistic") {
    plogis((m - a) * b)
  } else {
    plogis(a * (log(m) - log(b)))
  }
}

# Churcher et al. 2024 (MINT): log-logistic, shape 0.27, scale 0.86
churcher2024 <- function(m) hut_mortality(m, a = 0.27, b = 0.86, "loglogistic")

param_draws <- function(fit) {
  vars <- intersect(c("a", "b", "sigma", "sigma_b", "sigma_h"), variables(fit$draws))
  as_draws_df(subset_draws(fit$draws, variable = vars)) %>%
    as_tibble() %>%
    select(all_of(vars))
}

ci <- function(x) {
  tibble(median = median(x), lower_95 = quantile(x, 0.025),
         upper_95 = quantile(x, 0.975))
}

# parameter names as in Nash's code, with their meaning per form
param_label <- function(param, form) {
  case_when(
    param == "a" & form == "logistic" ~ "a: bioassay mortality at 50% hut mortality",
    param == "b" & form == "logistic" ~ "b: slope (logit hut mortality per unit bioassay mortality)",
    param == "a" & form == "loglogistic" ~ "a: shape",
    param == "b" & form == "loglogistic" ~ "b: scale (bioassay mortality, proportion)",
    param == "sigma" ~ "sigma: residual SD, logit hut survival about the curve",
    param == "sigma_b" ~ "sigma_b: SD of location effects, logit bioassay survival",
    param == "sigma_h" ~ "sigma_h: SD of location effects, logit hut survival"
  )
}

m_table <- c(0, 0.05, 0.1, 0.2, 0.4, 0.6, 0.8, 1)

fit_summary <- map_dfr(fits, function(fit) {
  spec <- fit$spec
  p <- param_draws(fit)
  params <- map_dfr(names(p), function(v) {
    ci(p[[v]]) %>%
      mutate(quantity = param_label(v, spec$form), unit = "as stated")
  })
  fitted <- map_dfr(m_table, function(m) {
    ci(100 * hut_mortality(m, p$a, p$b, spec$form)) %>%
      mutate(quantity = sprintf("EHT mortality at bioassay mortality %g%%", 100 * m),
             unit = "%")
  })
  bind_cols(spec %>% select(name, data_set, form, bioassay_model, latent_prior, bioassay_location),
            bind_rows(params, fitted))
})
write_csv(fit_summary, "outputs/fit_summary.csv")

convergence <- map_dfr(fits, "diagnostics")
write_csv(convergence, "outputs/convergence.csv")

# latent bioassay mortality (proportion) per population: posterior mean, SD
latent <- map_dfr(fits, function(fit) {
  spec <- fit$spec
  ml <- as_draws_matrix(subset_draws(fit$draws, variable = "mort_latent"))
  tibble(pop = seq_len(ncol(ml)), latent_mean = colMeans(ml),
         latent_sd = apply(ml, 2, sd)) %>%
    bind_cols(spec %>% select(name, data_set, form, bioassay_model, latent_prior, bioassay_location))
})

# observed values per population: rows (Nash's handling) or pooled bioassays
observed <- bind_rows(
  map_dfr(c("churcher51", "nash77"), function(n) {
    ds[[n]]$rows %>%
      transmute(data_set = n, pop = row, bioassay_mortality, eht_mortality,
                Trial_code, Net, Site, Bioassay_insecticide,
                Bioassay_N_tested, Bioassay_N_dead, rho)
  }),
  ds$churcher51_clean$bioassays %>%
    group_by(pop) %>%
    summarise(bioassay_mortality = sum(Bioassay_N_dead) / sum(Bioassay_N_tested),
              Trial_code = first(Trial_code), Site = first(Site)) %>%
    mutate(data_set = "churcher51_clean")
)
latent <- latent %>% left_join(observed, by = c("data_set", "pop"))
write_csv(latent, "outputs/latent_bioassay.csv")

# how far the latent values move from the observed, and how much the data
# narrow them relative to the prior; contraction is
# 1 - posterior variance / prior variance, on the mortality scale
prior_variance <- function(latent_prior) {
  # U(0, 1): 1 / 12. N(0, 3) on the logit: mean 0.5, so E[p^2] - 0.25
  normal3 <- integrate(function(x) plogis(x)^2 * dnorm(x, 0, 3), -Inf, Inf)$value - 0.25
  if_else(latent_prior == "uniform", 1 / 12, normal3)
}
latent_summary <- latent %>%
  mutate(
    shift = latent_mean - bioassay_mortality,
    contraction = 1 - latent_sd^2 / prior_variance(latent_prior),
    band = cut(bioassay_mortality, c(-Inf, 0.2, 0.95, Inf),
               labels = c("observed < 20%", "20-95%", "> 95%"))
  ) %>%
  group_by(data_set, form, bioassay_model, latent_prior, bioassay_location, band) %>%
  summarise(
    n = n(),
    mean_observed_pct = 100 * mean(bioassay_mortality),
    mean_latent_pct = 100 * mean(latent_mean),
    median_abs_shift_pct = 100 * median(abs(shift)),
    median_latent_sd_pct = 100 * median(latent_sd),
    median_contraction = median(contraction),
    .groups = "drop"
  )
write_csv(latent_summary, "outputs/latent_summary.csv")

# figures ---------------------------------------------------------------

grid_m <- seq(0, 1, by = 0.005)

# A simultaneous 95% band of the curves (draws x points): on the logit scale,
# each draw's largest distance from the pointwise median, in pointwise SDs;
# the band is the median +- the 95th percentile of those distances times the
# SD, so 95% of the draws' curves lie wholly inside it. Points where every
# draw is the same (e.g. the log-logistic's 0 at m = 0) are left out of the
# distances and get the common value
simultaneous_band <- function(h, level = 0.95) {
  lh <- qlogis(pmin(pmax(h, 1e-12), 1 - 1e-12))
  mid <- apply(lh, 2, median)
  s <- apply(lh, 2, sd)
  varies <- s > 1e-8
  dev <- apply(abs(sweep(sweep(lh[, varies, drop = FALSE], 2, mid[varies]), 2,
                         s[varies], "/")), 1, max)
  k <- quantile(dev, level)
  list(median = plogis(mid), lower = plogis(mid - k * s),
       upper = plogis(mid + k * s), multiplier = k)
}

curves <- map_dfr(fits, function(fit) {
  spec <- fit$spec
  p <- param_draws(fit)
  h <- sapply(grid_m, function(m) hut_mortality(m, p$a, p$b, spec$form))
  band <- simultaneous_band(h)
  tibble(m = grid_m,
         median = band$median,
         lower = band$lower,
         upper = band$upper) %>%
    bind_cols(spec %>% select(data_set, form, bioassay_model, latent_prior, bioassay_location))
})

form_labels <- c(logistic = "Logistic", loglogistic = "Log-logistic")
model_labels <- c(binomial = "Binomial bioassay",
                  betabinomial = "Beta-binomial bioassay (fixed rho)")
curve_colour <- "#1f4e79"

plot_data_set <- function(data_set_name, title, prior = "uniform", location = TRUE) {
  label_panels <- function(d) {
    d %>%
      mutate(form = factor(form_labels[form], form_labels),
             bioassay_model = factor(model_labels[bioassay_model], model_labels))
  }
  cv <- curves %>%
    filter(data_set == data_set_name, latent_prior == prior,
           bioassay_location == location) %>%
    label_panels()
  lt <- latent %>%
    filter(data_set == data_set_name, latent_prior == prior,
           bioassay_location == location) %>%
    label_panels()
  # Churcher 2024's fitted curve, as in their Fig S1A: their saved fit's
  # median shape and scale (the printed 0.27 and 0.86 match neither)
  ref <- tibble(m = grid_m, h = hut_mortality(grid_m, a = 0.54, b = 0.70, "loglogistic"))

  ggplot(mapping = aes(x = 100 * m)) +
    geom_ribbon(data = cv, aes(ymin = 100 * lower, ymax = 100 * upper),
                fill = curve_colour, alpha = 0.18) +
    geom_line(data = cv, aes(y = 100 * median, linetype = "Fitted (median, simultaneous 95% band)"),
              colour = curve_colour, linewidth = 0.8) +
    geom_line(data = ref, aes(y = 100 * h, linetype = "Churcher 2024 fit (shape 0.54, scale 0.70)"),
              colour = grey(0.15), linewidth = 0.6) +
    geom_segment(data = lt,
                 aes(x = 100 * (latent_mean - latent_sd),
                     xend = 100 * (latent_mean + latent_sd),
                     y = 100 * eht_mortality, yend = 100 * eht_mortality),
                 colour = curve_colour, alpha = 0.5, linewidth = 0.4) +
    geom_point(data = lt,
               aes(x = 100 * bioassay_mortality, y = 100 * eht_mortality,
                   shape = "Observed"),
               colour = grey(0.5), fill = NA, size = 1.8, stroke = 0.5) +
    geom_point(data = lt,
               aes(x = 100 * latent_mean, y = 100 * eht_mortality,
                   shape = "Latent bioassay (posterior mean ± SD)"),
               colour = curve_colour, fill = curve_colour, size = 1.4) +
    facet_grid(form ~ bioassay_model) +
    scale_linetype_manual(NULL, values = c("Fitted (median, simultaneous 95% band)" = 1,
                                           "Churcher 2024 fit (shape 0.54, scale 0.70)" = 2)) +
    scale_shape_manual(NULL, values = c("Observed" = 21,
                                        "Latent bioassay (posterior mean ± SD)" = 16)) +
    coord_cartesian(xlim = c(0, 100), ylim = c(0, 100), expand = FALSE) +
    scale_x_continuous(breaks = seq(0, 100, 20)) +
    scale_y_continuous(breaks = seq(0, 100, 20)) +
    labs(x = "Bioassay mortality (%)", y = "EHT mortality (%)", title = title) +
    theme_minimal(base_size = 10) +
    theme(plot.background = element_rect(fill = "white", colour = NA),
          panel.spacing = unit(1, "lines"),
          legend.position = "bottom", legend.box = "vertical",
          legend.margin = margin(0, 0, 0, 0))
}

ggsave("outputs/fig_churcher51_simultaneous.png",
       plot_data_set("churcher51", "Churcher et al. 2024 fit subset (51 rows)"),
       width = 8, height = 8, dpi = 300, bg = "white")
