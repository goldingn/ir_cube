# Fig. 5's panels' axes and its ratio panel (B), shared by
# R/fig_ento_epi_impact.R and
# analysis/hut_model/simulation/plot_ratio_churcher.R. Needs the tidyverse and
# break_even (R/net_effectiveness.R).

# the panels' axes: no grid, thin grey axis lines and ticks
axis_theme <- theme_minimal() +
  theme(
    panel.grid = element_blank(),
    axis.line = element_line(colour = grey(0.3), linewidth = 0.3),
    axis.ticks = element_line(colour = grey(0.3), linewidth = 0.3)
  )


# The ratio of the effective coverage of dual-AI to pyrethroid-only nets,
# e_d(k) / e(k), against bioassay mortality k, at the mean PfPR2-10 in 2000
# over the population at risk in 2025 (about 50%); the spread over the
# hut-model draws (strata averaged, the regions mixed) as a 95% band; the
# break-even 1 / e*(D), above which dual-AI nets are more cost-effective
# (analysis/hut_model/simulation/ratio_panel.R: ratio_quantiles.csv, k, lo95,
# hi95, mean, prevalence; ratio_crossings.csv, quantity and value of
# threshold, prevalence, cross_mean, cross_lo95, cross_hi95). Styled as
# panel C: the posterior mean of the ratio as a solid line, the break-even
# solid, and the drops where the mean (dashed, as panel C's break-even) and
# the 95% band's edges (dotted) cross it, with one label at the mean's: its k
# with the edges' in brackets. fig5_dir: the folder of those files. churcher:
# optional, the ratio with Churcher et al. (2024)'s nets (k, ratio; one curve,
# decreasing in k), drawn dashed; cut at the top of the panel, which is set by
# the band alone
ratio_panel <- function(fig5_dir, churcher = NULL) {
  drop_columns <- c("mean", "lo95", "hi95")
  quantiles <- read_csv(file.path(fig5_dir, "ratio_quantiles.csv"),
                        show_col_types = FALSE)
  crossings <- read_csv(file.path(fig5_dir, "ratio_crossings.csv"),
                        show_col_types = FALSE)
  threshold <- crossings$value[crossings$quantity == "threshold"]
  stopifnot(isTRUE(all.equal(threshold, 1 / break_even, tolerance = 1e-6)))
  stopifnot(all(paste0("cross_", drop_columns) %in% crossings$quantity))
  drops <- crossings %>%
    filter(quantity %in% paste0("cross_", drop_columns), !is.na(value)) %>%
    transmute(k = value, mean = quantity == "cross_mean")
  cross_at <- function(x) crossings$value[crossings$quantity == x]
  stopifnot(sum(drops$mean) == 1)
  labels <- tibble(k = cross_at("cross_mean"),
                   label = sprintf("%.0f%% (%.0f–%.0f%%)",
                                   100 * k, 100 * cross_at("cross_lo95"),
                                   100 * cross_at("cross_hi95")))
  p <- ggplot(quantiles, aes(x = k)) +
    geom_ribbon(
      aes(ymin = lo95, ymax = hi95),
      fill = "#B7CDB0",
      alpha = 0.6
    ) +
    # the posterior mean, solid, as panel C's
    geom_line(aes(y = mean), colour = grey(0.2)) +
    geom_hline(yintercept = threshold, colour = grey(0.4)) +
    geom_segment(
      data = filter(drops, mean),
      aes(x = k, xend = k, y = threshold, yend = -Inf),
      colour = grey(0.4),
      linetype = 2
    ) +
    geom_segment(
      data = filter(drops, !mean),
      aes(x = k, xend = k, y = threshold, yend = -Inf),
      colour = grey(0.4),
      linetype = 3,
      linewidth = 0.3
    ) +
    # on white, so the band-edge drop it crosses passes behind it
    geom_label(
      data = labels,
      aes(x = k, y = -Inf, label = label),
      vjust = -0.15,
      hjust = -0.05,
      size = 2.6,
      colour = grey(0.3),
      fill = "white",
      border.colour = NA,
      label.padding = unit(0.05, "lines")
    ) +
    scale_x_continuous(
      labels = scales::percent,
      breaks = c(0, 0.5, 1),
      expand = expansion(mult = c(0, 0.05)),
      name = "Bioassay mortality"
    ) +
    scale_y_continuous(
      name = "Dual-AI /\npyrethroid-only"
    ) +
    coord_cartesian(
      xlim = c(0, 1),
      ylim = c(min(0.9, min(quantiles$lo95)), max(quantiles$hi95)),
      clip = "off"
    ) +
    axis_theme
  if (is.null(churcher)) {
    return(p)
  }
  # the curve from where it enters the panel at its top
  top <- max(quantiles$hi95)
  stopifnot(!is.unsorted(rev(churcher$ratio)))
  above <- churcher$ratio > top
  if (any(above)) {
    j <- max(which(above))
    edge <- churcher$k[j] + (top - churcher$ratio[j]) *
      (churcher$k[j + 1] - churcher$k[j]) /
      (churcher$ratio[j + 1] - churcher$ratio[j])
    churcher <- bind_rows(tibble(k = edge, ratio = top),
                          churcher[-seq_len(j), c("k", "ratio")])
  }
  p +
    geom_line(data = churcher, aes(y = ratio), colour = grey(0.2),
              linetype = 2)
}
