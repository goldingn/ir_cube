# The relative effectiveness of a pyrethroid-only net against bioassay
# mortality in the epi impact figure (R/fig_ento_epi_impact.R): Churcher et
# al. 2024's MINT simulations on clinical cases, the mean of the settings of
# each prevalence, as the figure's panels A and B average them; and for
# comparison, the settings' medians on the log-odds of prevalence, under
# Churcher et al. and Symons et al. With the break-even effectiveness at the
# mean delivery cost, and where each curve crosses it (its break-even
# susceptibility k*). For the supplement, alongside figures/epi_impact.png

source("R/packages.R")
source("R/net_effectiveness.R")

# the settings' means by prevalence in a single-hue ramp, not the net type
# colours of the epi impact figure; the comparisons in grey (Symons et al.'s
# dashed)
model_labels <- c(churcher = "Churcher et al., log-odds of prevalence",
                  symons = "Symons et al., log-odds of prevalence")
model_cols <- c(churcher = grey(0.45),
                symons = grey(0.45))
model_lines <- c(churcher = 1, symons = 2)

# the mean of the settings of each prevalence (in children under 5), and
# where it crosses the break-even
prevalence_curves <- mint_settings %>%
  mutate(prevalence = parse_number(currentPrevalence) / 100) %>%
  group_by(prevalence, susceptibility) %>%
  summarise(effectiveness = mean(effectiveness_cases), .groups = "drop")
prevalence_k_star <- prevalence_curves %>%
  group_by(prevalence) %>%
  summarise(k_star = susceptibility_at(
    approxfun(susceptibility, effectiveness), break_even
  ))
prevalence_cols <- setNames(RColorBrewer::brewer.pal(9, "OrRd")[3:9],
                            unique(prevalence_curves$prevalence))

comparisons <- c("churcher", "symons")
curves <- bind_rows(effectiveness_points[comparisons], .id = "model")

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
    y = effectiveness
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
  geom_line(
    data = curves,
    aes(linetype = model),
    colour = model_cols[curves$model],
    linewidth = 0.6
  ) +
  # where the comparisons cross the break-even
  annotate(
    "point",
    x = break_even_susceptibility[comparisons],
    y = break_even,
    shape = 21,
    colour = model_cols[comparisons],
    fill = "white",
    size = 2,
    stroke = 0.8
  ) +
  geom_line(
    data = prevalence_curves,
    aes(colour = factor(prevalence)),
    linewidth = 0.9
  ) +
  # the simulated levels of resistance
  geom_point(
    data = prevalence_curves,
    aes(colour = factor(prevalence)),
    size = 1.2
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
  # where each prevalence's mean crosses the break-even
  geom_point(
    data = prevalence_k_star,
    aes(x = k_star, y = break_even, colour = factor(prevalence)),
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
    name = "LLIN effectiveness"
  ) +
  # capped at 100%: the mean at 60% prevalence, above it at 80% mortality,
  # is clipped
  coord_cartesian(
    ylim = c(0, 1)
  ) +
  scale_colour_manual(
    values = prevalence_cols,
    labels = function(prevalence) sprintf("%.0f%%", 100 * as.numeric(prevalence)),
    name = "Churcher et al., clinical cases, the settings' mean at prevalence"
  ) +
  scale_linetype_manual(
    values = model_lines,
    labels = model_labels,
    breaks = names(model_labels),
    name = NULL
  ) +
  theme_minimal() +
  # the legends below, one above the other, clear of the curves and the
  # break-even marks
  theme(
    legend.position = "bottom",
    legend.box = "vertical",
    legend.box.just = "left",
    legend.key.width = unit(1, "cm"),
    legend.spacing.y = unit(0.1, "cm")
  ) +
  guides(
    colour = guide_legend(nrow = 1, order = 1, title.position = "top",
                          keywidth = unit(0.5, "cm")),
    linetype = guide_legend(
      ncol = 1,
      order = 2,
      override.aes = list(colour = model_cols[names(model_labels)])
    )
  )

# drawn at three quarters of the size, as the epi impact figure
ggsave(
  filename = "figures/effectiveness_curves.png",
  plot = effectiveness_curves,
  bg = "white",
  width = 7,
  height = 6.5,
  scale = 0.75,
  dpi = 400
)
