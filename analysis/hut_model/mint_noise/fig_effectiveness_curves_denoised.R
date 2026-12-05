# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# The relative effectiveness of a pyrethroid-only net against bioassay
# mortality in the epi impact figure (R/fig_ento_epi_impact.R): Churcher et
# al. 2024's MINT simulations on clinical cases, the mean of the settings of
# each prevalence, as the figure's panels A and B average them. With the
# break-even effectiveness at the mean delivery cost, and where each curve
# crosses it (its break-even susceptibility k*), marked and labelled. For the
# supplement, alongside figures/epi_impact.png

source("R/packages.R")
source("R/net_effectiveness.R")
# DRAFT: the denoised curves in place of the raw ones
source("/home/nick/ir_cube_checks/2026-11-30_epi_impact/mint_noise/denoise.R")
mint_settings <- mint_settings %>%
  select(-effectiveness_cases) %>%
  left_join(select(denoised, all_of(keys), susceptibility,
                   effectiveness_cases = effectiveness_denoised),
            by = c(keys, "susceptibility"))
mint_prevalence_curves <- mint_settings %>%
  mutate(prevalence = parse_number(currentPrevalence) / 100) %>%
  group_by(prevalence, susceptibility) %>%
  summarise(effectiveness = mean(effectiveness_cases), .groups = "drop")
prevalence_break_even <- mint_prevalence_curves %>%
  group_by(prevalence) %>%
  summarise(k_star = susceptibility_at(
    approxfun(susceptibility, effectiveness), break_even
  ))

# the mean of the settings of each prevalence (in children under 5), and
# where it crosses the break-even (R/net_effectiveness.R)
prevalence_curves <- mint_prevalence_curves
prevalence_k_star <- prevalence_break_even %>%
  # each marked by a line down from the break-even, to a label at its foot,
  # to its right: the highest k* highest, so no line crosses another's label
  arrange(desc(k_star)) %>%
  mutate(label = sprintf("%.0f%% prevalence: %.1f%%", 100 * prevalence,
                         100 * k_star),
         label_y = seq(0.45, by = -0.06, length.out = n()))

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
  geom_text(
    data = prevalence_k_star,
    aes(x = k_star + 0.008, y = label_y, label = label),
    hjust = 0,
    size = 2.6,
    colour = grey(0.25)
  ) +
  geom_line(
    data = prevalence_curves,
    linewidth = 0.9
  ) +
  # the simulated levels of resistance
  geom_point(
    data = prevalence_curves,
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
    name = "LLIN effectiveness"
  ) +
  # capped at 100%: the mean at 60% prevalence, above it at 80% mortality,
  # is clipped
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
  filename = "/home/nick/ir_cube_checks/2026-11-30_epi_impact/mint_noise/effectiveness_curves_denoised.png",
  plot = effectiveness_curves,
  bg = "white",
  width = 7,
  height = 6,
  scale = 0.75,
  dpi = 400
)
