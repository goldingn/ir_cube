# The relative effectiveness of a pyrethroid-only net against bioassay
# mortality in the epi impact figure (R/fig_ento_epi_impact.R): Churcher et
# al. 2024's MINT simulations on clinical cases, the mean of the settings of
# each prevalence, as the figure's panels A and B average them. With the
# break-even effectiveness at the mean delivery cost, and where each curve
# crosses it (its break-even susceptibility k*), marked and labelled. The
# error bars are 95% intervals of the smoothing's uncertainty (the MINT
# simulations' noise left in the smoothed cases): the curves' at each
# simulated k, and k*'s. For the supplement, alongside figures/epi_impact.png

source("R/packages.R")
source("R/net_effectiveness.R")

# The smoothing's uncertainty (R/net_effectiveness.R): draws of each
# setting's smoothed cases on the log scale, normal around them with their
# standard errors. With nets, that of the quadratic's fitted value at 60%
# use, from the residual SD pooled over the setting's six fits (the same
# design, the nine uses, in each); without nets, that of the mean of the
# setting's six simulations. Each draw is carried through to the settings'
# effectiveness, their means by prevalence, and the means' k*
n_draws <- 2000
use_levels <- sort(unique(mint_runs$netUse[mint_runs$intervention == "llin"]))
design <- cbind(1, use_levels, use_levels^2)
at_06 <- c(1, 0.6, 0.6^2)
fit_se_factor <- sqrt(drop(at_06 %*% solve(crossprod(design), at_06)))
smoothing_se <- mint_runs %>%
  group_by(across(all_of(mint_keys)), susceptibility) %>%
  summarise(
    residual_var = summary(mint_use_fit(pick(everything())))$sigma^2,
    none_log = log(meanCases[intervention == "none"]),
    .groups = "drop_last"
  ) %>%
  summarise(
    nets_se = sqrt(mean(residual_var)) * fit_se_factor,
    none_se = sd(none_log) / sqrt(n()),
    .groups = "drop"
  )
settings <- mint_settings %>%
  left_join(smoothing_se, by = mint_keys) %>%
  arrange(setting, susceptibility)
set.seed(2026)
none_draws <- exp(log(settings$none_cases_smoothed) +
                    settings$none_se *
                    matrix(rnorm(56 * n_draws), 56)[settings$setting, ])
nets_draws <- exp(log(settings$nets_cases_smoothed) +
                    settings$nets_se *
                    matrix(rnorm(nrow(settings) * n_draws), nrow(settings)))
effect_draws <- none_draws - nets_draws
at_k1 <- which(settings$susceptibility == 1)[settings$setting]
effectiveness_draws <- effect_draws / effect_draws[at_k1, ]
# the means by prevalence (8 settings each), rows by prevalence then k,
# draws in columns
band_keys <- settings %>%
  distinct(prevalence = parse_number(currentPrevalence) / 100,
           susceptibility) %>%
  arrange(prevalence, susceptibility)
band <- match(paste(parse_number(settings$currentPrevalence) / 100,
                    settings$susceptibility),
              paste(band_keys$prevalence, band_keys$susceptibility))
band_draws <- rowsum(effectiveness_draws, band) / 8

# the mean of the settings of each prevalence (in children under 5), with
# its 95% interval at each k; and where it crosses the break-even
# (R/net_effectiveness.R), with its 95% interval
prevalence_curves <- mint_prevalence_curves %>%
  left_join(
    band_keys %>%
      mutate(lower = apply(band_draws, 1, quantile, 0.025),
             upper = apply(band_draws, 1, quantile, 0.975)),
    by = c("prevalence", "susceptibility")
  )
k_star_draws <- band_keys %>%
  mutate(row = row_number()) %>%
  group_by(prevalence) %>%
  summarise(k_star = list(apply(band_draws[row, ], 2, function(e) {
    susceptibility_at(approxfun(susceptibility, e), break_even)
  })))
prevalence_k_star <- prevalence_break_even %>%
  left_join(
    k_star_draws %>%
      mutate(lower = map_dbl(k_star, quantile, 0.025),
             upper = map_dbl(k_star, quantile, 0.975)) %>%
      select(-k_star),
    by = "prevalence"
  ) %>%
  # each marked by a line down from the break-even, to its interval and a
  # label at its foot, to its right: the highest k* highest, so no line
  # crosses another's label
  arrange(desc(k_star)) %>%
  mutate(label = sprintf("%.0f%% prevalence: %.1f%% (%.1f\u2013%.1f)",
                         100 * prevalence, 100 * k_star, 100 * lower,
                         100 * upper),
         label_y = seq(0.45, by = -0.06, length.out = n()))
cat("Break-even susceptibility by prevalence (%; 95% interval of the",
    "smoothing's uncertainty):\n")
cat(prevalence_k_star$label, sep = "\n")

# the prevalences in a single-hue ramp, not the net type colours of the epi
# impact figure
prevalence_cols <- setNames(RColorBrewer::brewer.pal(9, "OrRd")[3:9],
                            unique(prevalence_curves$prevalence))

# the spread of the break-even susceptibility on clinical cases across the
# MINT settings: each setting's k*, from its own curve, 10th to 90th
# percentiles (the settings are not draws from a distribution)
setting_k_star <- mint_settings %>%
  arrange(setting, susceptibility) %>%
  group_by(setting) %>%
  summarise(k_star = susceptibility_at(
    approxfun(susceptibility, effectiveness_cases), break_even
  ))
k_star_spread <- quantile(setting_k_star$k_star, c(0.1, 0.9))

effectiveness_curves <- ggplot(
  mapping = aes(
    x = susceptibility,
    y = effectiveness,
    colour = factor(prevalence)
  )
) +
  geom_hline(
    yintercept = break_even,
    colour = grey(0.4),
    linetype = 2
  ) +
  annotate(
    "text",
    x = 0,
    y = break_even,
    label = "Break-even",
    hjust = 0,
    vjust = -0.6,
    size = 3,
    colour = grey(0.4)
  ) +
  # each prevalence's break-even susceptibility, labelled at the foot of its
  # line
  geom_segment(
    data = prevalence_k_star,
    aes(x = k_star, xend = k_star, y = label_y, yend = break_even),
    linetype = 3,
    linewidth = 0.6
  ) +
  geom_errorbar(
    data = prevalence_k_star,
    aes(y = label_y, xmin = lower, xmax = upper,
        colour = factor(prevalence)),
    width = 0.025,
    linewidth = 0.4,
    orientation = "y",
    inherit.aes = FALSE
  ) +
  geom_text(
    data = prevalence_k_star,
    aes(x = upper + 0.012, y = label_y, label = label),
    hjust = 0,
    size = 2.6,
    colour = grey(0.25)
  ) +
  geom_line(
    data = prevalence_curves,
    linewidth = 0.9
  ) +
  # the simulated levels of resistance, with their intervals beside them
  geom_point(
    data = prevalence_curves,
    size = 1.2
  ) +
  geom_errorbar(
    data = prevalence_curves,
    aes(ymin = lower, ymax = upper, group = factor(prevalence)),
    width = 0,
    linewidth = 0.4,
    position = position_dodge(width = 0.035)
  ) +
  # the settings' spread of the break-even susceptibility on clinical cases
  annotate(
    "errorbar",
    y = break_even,
    xmin = k_star_spread[[1]],
    xmax = k_star_spread[[2]],
    width = 0.04,
    orientation = "y"
  ) +
  geom_point(
    data = prevalence_k_star,
    aes(x = k_star, y = break_even),
    shape = 21,
    fill = "white",
    size = 2,
    stroke = 0.8,
    show.legend = FALSE
  ) +
  scale_x_continuous(
    labels = scales::percent,
    name = "Bioassay mortality"
  ) +
  scale_y_continuous(
    labels = scales::percent,
    breaks = seq(0, 1, by = 0.25),
    expand = expansion(mult = 0.02),
    name = "Pyrethroid-only LLIN effectiveness"
  ) +
  coord_cartesian(
    ylim = c(0, 1)
  ) +
  scale_colour_manual(
    values = prevalence_cols,
    labels = function(prevalence) {
      sprintf("%.0f%%", 100 * as.numeric(prevalence))
    },
    name = "Prevalence"
  ) +
  theme_minimal() +
  # the legend below, clear of the curves and the break-even marks
  theme(
    legend.position = "bottom",
    legend.key.width = unit(0.5, "cm")
  ) +
  guides(
    colour = guide_legend(nrow = 1, title.position = "top")
  )

# drawn at three quarters of the size, as the epi impact figure
ggsave(
  filename = "figures/effectiveness_curves.png",
  plot = effectiveness_curves,
  bg = "white",
  width = 7,
  height = 6,
  scale = 0.75,
  dpi = 400
)
