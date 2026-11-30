# The smoothing of the MINT simulations behind the effectiveness of
# pyrethroid-only nets (R/net_effectiveness.R), for the supplement, each on a
# landscape A4 page:
#   figures/mint_smoothing_fits.png  cases against net use in each setting
#     and k, with the quadratic fits; the simulations without nets at net use
#     0, their mean as a cross
#   figures/mint_smoothing_effectiveness.png  each setting's effectiveness,
#     unsmoothed and smoothed, with the 95% interval of the smoothing's
#     uncertainty (mint_smoothing_draws())

source("R/packages.R")
source("R/net_effectiveness.R")

# the settings as panels: prevalence in rows, biting and seasonality in
# columns
setting_panels <- function(data) {
  data %>%
    mutate(
      prevalence = factor(
        paste(currentPrevalence, "prevalence"),
        levels = paste0(c(5, 10, 20, 30, 40, 50, 60), "% prevalence")
      ),
      biting = paste0("people ", bitingPeople, ", indoors ", bitingIndoors,
                      "\n", seasonalityOfTransmission)
    )
}

# bioassay mortality in a single-hue ramp
mortality_cols <- setNames(RColorBrewer::brewer.pal(9, "Blues")[4:9],
                           sprintf("%.0f%%", seq(0, 100, by = 20)))
mortality_level <- function(susceptibility) {
  factor(sprintf("%.0f%%", 100 * susceptibility),
         levels = names(mortality_cols))
}

theme_settings <- theme_minimal(base_size = 8) +
  theme(
    legend.position = "bottom",
    strip.text = element_text(size = 6.5),
    panel.grid.minor = element_blank()
  )

# landscape A4, inside the margins
save_landscape <- function(filename, plot) {
  ggsave(
    filename = filename,
    plot = plot,
    bg = "white",
    width = 10.5,
    height = 7.3,
    dpi = 300
  )
}

# each setting and k's quadratic fit over net use
use_fits <- mint_runs %>%
  group_by(across(all_of(mint_keys)), susceptibility) %>%
  reframe({
    fit <- mint_use_fit(pick(everything()))
    tibble(netUse = seq(0.2, 1, by = 0.01)) %>%
      mutate(cases = exp(predict(fit, tibble(netUse = netUse))))
  })

fits_plot <- ggplot(
  mapping = aes(colour = mortality_level(susceptibility))
) +
  geom_vline(
    xintercept = 0.6,
    colour = grey(0.7),
    linewidth = 0.3,
    linetype = 2
  ) +
  geom_line(
    data = setting_panels(use_fits),
    aes(x = netUse, y = cases),
    linewidth = 0.4
  ) +
  geom_point(
    data = setting_panels(filter(mint_runs, intervention == "llin")),
    aes(x = netUse, y = meanCases),
    size = 0.9
  ) +
  geom_point(
    data = setting_panels(filter(mint_runs, intervention == "none")),
    aes(x = 0, y = meanCases),
    size = 0.9,
    position = position_jitter(width = 0.03, height = 0, seed = 1)
  ) +
  geom_point(
    data = setting_panels(distinct(mint_settings, across(all_of(mint_keys)),
                                   none_cases_smoothed)),
    aes(x = 0, y = none_cases_smoothed),
    colour = "black",
    shape = 4,
    size = 1.8
  ) +
  facet_grid(prevalence ~ biting, scales = "free_y") +
  scale_x_continuous(
    breaks = c(0, 0.2, 0.6, 1),
    name = "Net use"
  ) +
  scale_y_log10(
    name = "Clinical cases per person per year (log scale)"
  ) +
  scale_colour_manual(
    values = mortality_cols,
    name = "Bioassay mortality"
  ) +
  guides(colour = guide_legend(nrow = 1)) +
  theme_settings

save_landscape("figures/mint_smoothing_fits.png", fits_plot)

# each setting's effectiveness, unsmoothed and smoothed, and the smoothed
# one's 95% interval
smoothing_draws <- mint_smoothing_draws()
smoothing_interval <- smoothing_draws$settings %>%
  select(all_of(mint_keys), susceptibility) %>%
  mutate(lower = apply(smoothing_draws$effectiveness, 1, quantile, 0.025),
         upper = apply(smoothing_draws$effectiveness, 1, quantile, 0.975))
effectiveness <- mint_settings %>%
  select(all_of(mint_keys), susceptibility,
         Unsmoothed = effectiveness_unsmoothed,
         Smoothed = effectiveness_cases) %>%
  pivot_longer(c(Unsmoothed, Smoothed), names_to = "version",
               values_to = "effectiveness") %>%
  mutate(version = factor(version, levels = c("Unsmoothed", "Smoothed")))

effectiveness_plot <- ggplot(
  setting_panels(effectiveness),
  aes(x = susceptibility, y = effectiveness, colour = version)
) +
  geom_ribbon(
    data = setting_panels(smoothing_interval),
    aes(x = susceptibility, ymin = lower, ymax = upper),
    inherit.aes = FALSE,
    fill = grey(0.8),
    alpha = 0.7
  ) +
  geom_hline(
    yintercept = 1,
    colour = grey(0.7),
    linewidth = 0.3
  ) +
  geom_hline(
    yintercept = break_even,
    colour = grey(0.7),
    linewidth = 0.3,
    linetype = 2
  ) +
  geom_line(linewidth = 0.5) +
  # the simulations as points, the smoothed curve as a line
  geom_point(
    data = setting_panels(filter(effectiveness, version == "Unsmoothed")),
    size = 1.1
  ) +
  facet_grid(prevalence ~ biting) +
  scale_x_continuous(
    labels = scales::percent,
    breaks = c(0, 0.4, 0.8),
    name = "Bioassay mortality"
  ) +
  scale_y_continuous(
    labels = scales::percent,
    breaks = c(0, 0.5, 1),
    name = "Pyrethroid-only LLIN effectiveness"
  ) +
  scale_colour_manual(
    values = c(Unsmoothed = grey(0.6), Smoothed = "black"),
    name = NULL
  ) +
  theme_settings

save_landscape("figures/mint_smoothing_effectiveness.png", effectiveness_plot)
