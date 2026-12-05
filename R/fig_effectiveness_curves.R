# The relative effectiveness of a pyrethroid-only net against bioassay
# mortality in the epi impact figure (R/fig_ento_epi_impact.R): Churcher et
# al. 2024's MINT simulations on clinical cases, the mean of the settings of
# each prevalence, as the figure's panels A and B average them. With the
# break-even effectiveness at the mean delivery cost, e*(D) times the dual-AI
# net's relative effectiveness, varying with bioassay mortality, and where
# each curve crosses its break-even (its break-even susceptibility k*), marked
# and labelled, with k*'s 95% interval of the smoothing's uncertainty (the
# MINT simulations' noise left in the smoothed cases). For the supplement,
# alongside the epi impact figure under these curves
# (figures/epi_impact_churcher_cases_prevalence.png)

source("R/packages.R")
source("R/net_effectiveness.R")

# draws of the settings' effectiveness from the smoothing's uncertainty
# (R/net_effectiveness.R), carried through to their means by prevalence, and
# the means' k*
smoothing_draws <- mint_effectiveness_draws()
settings <- smoothing_draws$settings
# the means by prevalence: rows by prevalence then k (band_keys), draws in
# columns
band_row <- settings %>%
  group_by(prevalence, susceptibility) %>%
  mutate(row = cur_group_id()) %>%
  pull(row)
band_mean <- function(draws) {
  rowsum(draws, band_row) / tabulate(band_row)
}
band_keys <- settings %>%
  distinct(prevalence, susceptibility) %>%
  arrange(prevalence, susceptibility)
difference_draws <- band_mean(smoothing_draws$effectiveness) -
  break_even * band_mean(smoothing_draws$effectiveness_dual)

# the mean of the settings of each prevalence (in children under 5), its
# break-even, and where they cross (R/net_effectiveness.R), with its 95%
# interval: k* 1 where dual-AI nets are the better buy at any bioassay
# mortality, so none
prevalence_curves <- mint_prevalence_curves
k_star_draws <- band_keys %>%
  mutate(row = row_number()) %>%
  group_by(prevalence) %>%
  summarise(k_star = list(apply(difference_draws[row, ], 2, function(d) {
    break_even_susceptibility(susceptibility, d)
  })))
prevalence_k_star <- prevalence_break_even %>%
  left_join(
    k_star_draws %>%
      mutate(lower = map_dbl(k_star, quantile, 0.025),
             upper = map_dbl(k_star, quantile, 0.975),
             p_none = map_dbl(k_star, function(k) mean(k == 1))) %>%
      select(-k_star),
    by = "prevalence"
  ) %>%
  mutate(label = if_else(
    k_star < 1,
    sprintf("%.0f%% PfPR: %.1f%% (%.1f\u2013%.1f)", 100 * prevalence,
            100 * k_star, 100 * lower, 100 * upper),
    sprintf("%.0f%% PfPR: none (%.0f%% of draws)", 100 * prevalence,
            100 * p_none)
  ))
cat("Break-even susceptibility by PfPR (%; 95% interval of the",
    "smoothing's uncertainty; none where dual-AI nets are the better buy at",
    "any bioassay mortality):\n")
cat(prevalence_k_star$label, sep = "\n")
# the crossings, each marked by a line down from it to its interval and a
# label at its foot, to its left: the highest k* lowest, so no line crosses
# another's label
crossings <- prevalence_k_star %>%
  filter(k_star < 1) %>%
  arrange(k_star) %>%
  mutate(label_y = seq(0.26, by = -0.06, length.out = n()),
         threshold = map2_dbl(prevalence, k_star, function(level, k) {
           curve <- filter(prevalence_curves, prevalence == level)
           approx(curve$susceptibility, curve$threshold, xout = k)$y
         }))
no_crossing <- filter(prevalence_k_star, k_star == 1)$prevalence

# the prevalences in a single-hue ramp, not the net type colours of the epi
# impact figure
prevalence_cols <- setNames(RColorBrewer::brewer.pal(9, "OrRd")[3:9],
                            unique(prevalence_curves$prevalence))

effectiveness_curves <- ggplot(
  mapping = aes(
    x = susceptibility,
    colour = factor(prevalence)
  )
) +
  # each prevalence's break-even, dashed: above it, pyrethroid-only nets are
  # the better buy
  geom_line(
    data = prevalence_curves,
    aes(y = threshold, linetype = "Break-even"),
    linewidth = 0.5
  ) +
  geom_line(
    data = prevalence_curves,
    aes(y = effectiveness, linetype = "Effectiveness"),
    linewidth = 0.9
  ) +
  # the simulated levels of resistance
  geom_point(
    data = prevalence_curves,
    aes(y = effectiveness),
    size = 1.2
  ) +
  # each crossing's break-even susceptibility, labelled at the foot of its
  # line
  geom_segment(
    data = crossings,
    aes(xend = k_star, x = k_star, y = label_y, yend = threshold),
    linetype = 3,
    linewidth = 0.6
  ) +
  geom_errorbar(
    data = crossings,
    aes(y = label_y, xmin = lower, xmax = upper,
        colour = factor(prevalence)),
    width = 0.025,
    linewidth = 0.4,
    orientation = "y",
    inherit.aes = FALSE
  ) +
  geom_text(
    data = crossings,
    aes(x = lower - 0.012, y = label_y, label = label),
    hjust = 1,
    size = 2.6,
    colour = grey(0.25)
  ) +
  geom_point(
    data = crossings,
    aes(x = k_star, y = threshold),
    shape = 21,
    fill = "white",
    size = 2,
    stroke = 0.8,
    show.legend = FALSE
  ) +
  # the prevalences without a crossing
  annotate(
    "text",
    x = 1,
    y = 0.03,
    label = sprintf(paste0("%.0f\u2013%.0f%% PfPR: dual-AI more",
                           " cost-effective at any bioassay mortality"),
                    100 * min(no_crossing), 100 * max(no_crossing)),
    hjust = 1,
    size = 2.6,
    colour = grey(0.25)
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
    ylim = c(0, max(prevalence_curves$threshold))
  ) +
  scale_colour_manual(
    values = prevalence_cols,
    labels = function(prevalence) {
      sprintf("%.0f%%", 100 * as.numeric(prevalence))
    },
    name = "PfPR"
  ) +
  scale_linetype_manual(
    values = c(Effectiveness = 1, "Break-even" = 2),
    breaks = c("Effectiveness", "Break-even"),
    name = NULL
  ) +
  theme_minimal() +
  # the legends below, clear of the curves and the break-even marks
  theme(
    legend.position = "bottom",
    legend.box = "vertical",
    legend.key.width = unit(0.5, "cm")
  ) +
  guides(
    colour = guide_legend(nrow = 1, title.position = "left", order = 1),
    linetype = guide_legend(override.aes = list(colour = grey(0.3)),
                            order = 2)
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
