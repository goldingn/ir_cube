# The relative effectiveness of a pyrethroid-only net against bioassay
# mortality under the three models of the epi impact figures
# (R/fig_ento_epi_impact.R): Churcher et al. 2024's MINT simulations on
# clinical cases (the main figure), each setting and the median over them,
# and on the log-odds of prevalence; and Symons et al. on the log-odds of
# prevalence. With the break-even effectiveness at the mean delivery cost, and
# each model's break-even susceptibility k*. For the supplement, alongside
# figures/epi_impact.png

source("R/packages.R")
source("R/net_effectiveness.R")

# the main figure's model in black, the others in grey (Symons et al.'s
# dashed), not the net type colours of the epi impact figure; the settings in
# light grey
model_labels <- c(churcher_cases = "Churcher et al., clinical cases",
                  setting = "Churcher et al., clinical cases, settings",
                  churcher = "Churcher et al., log-odds of prevalence",
                  symons = "Symons et al., log-odds of prevalence")
model_cols <- c(churcher_cases = "black",
                setting = grey(0.85),
                churcher = grey(0.45),
                symons = grey(0.45))
model_lines <- c(churcher_cases = 1, setting = 1, churcher = 1, symons = 2)

curves <- bind_rows(effectiveness_points, .id = "model")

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
    colour = model,
    linetype = model
  )
) +
  geom_line(
    data = mutate(mint_settings, model = "setting",
                  effectiveness = effectiveness_cases),
    aes(group = setting),
    linewidth = 0.3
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
    linewidth = 0.9
  ) +
  # the simulated levels of resistance
  geom_point(
    data = filter(curves, model != "symons"),
    size = 1.5
  ) +
  # the settings' spread of the break-even susceptibility on clinical cases
  annotate(
    "errorbar",
    y = break_even,
    xmin = k_star_spread[[1]],
    xmax = k_star_spread[[2]],
    width = 0.04,
    orientation = "y",
    colour = model_cols[["churcher_cases"]]
  ) +
  # each model's break-even susceptibility, marked down to the axis
  annotate(
    "segment",
    x = break_even_susceptibility,
    xend = break_even_susceptibility,
    y = 0,
    yend = break_even,
    linetype = 3,
    colour = model_cols[names(break_even_susceptibility)]
  ) +
  annotate(
    "point",
    x = break_even_susceptibility,
    y = break_even,
    shape = 21,
    fill = "white",
    size = 2
  ) +
  annotate(
    "text",
    x = break_even_susceptibility,
    y = 0,
    label = sprintf("%.1f%%", 100 * break_even_susceptibility),
    hjust = if_else(names(break_even_susceptibility) == "symons", -0.1, 1.1),
    vjust = 0,
    size = 3,
    colour = model_cols[names(break_even_susceptibility)]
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
  # capped at 100%: the few settings simulated above it are clipped
  coord_cartesian(
    ylim = c(0, 1)
  ) +
  scale_colour_manual(
    values = model_cols,
    labels = model_labels,
    breaks = names(model_labels),
    name = NULL
  ) +
  scale_linetype_manual(
    values = model_lines,
    labels = model_labels,
    breaks = names(model_labels),
    name = NULL
  ) +
  theme_minimal() +
  # the legend below, in one column, clear of the curves and the break-even
  # marks
  theme(
    legend.position = "bottom",
    legend.key.width = unit(1, "cm")
  ) +
  guides(
    colour = guide_legend(ncol = 1),
    linetype = guide_legend(ncol = 1)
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
