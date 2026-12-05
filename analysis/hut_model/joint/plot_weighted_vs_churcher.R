# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# The model average across both Nash forms (draws_bma_both_forms.csv) against
# bioassay mortality: pyrethroid-only and dual-AI hut mortality and their
# ratio (median, pointwise 95%), with Churcher et al.'s medians (the curves
# MINT used) dashed
suppressMessages({library(rstan); library(tidyverse); library(patchwork)})
J <- "/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/joint"
N <- "/home/nick/ir_cube_checks/2026-11-30_epi_impact/nash_replicate"
d <- read_csv(file.path(J, "draws_bma_both_forms.csv"), show_col_types = FALSE) %>%
  mutate(ratio = m_dual / m_pyr)
summ <- d %>% group_by(k) %>%
  summarise(across(c(m_pyr, m_dual, ratio), list(med = median, lo = ~ quantile(.x, 0.025),
                                                  hi = ~ quantile(.x, 0.975))), .groups = "drop")
ll <- rstan::extract(readRDS(file.path(N, "Mosq-Net-Efficacy/stan model outputs/log_logistic_fit.RDS")))
g2 <- rstan::extract(readRDS(file.path(N, "Mosq-Net-Efficacy/stan model outputs/ento_g2_benefit_Apr2022data.RDS")))
ref <- tibble(k = summ$k) %>%
  mutate(m_pyr = 1 / (1 + (k / median(ll$b))^(-median(ll$a))),
         m_dual = plogis(median(g2$alpha1) + median(g2$alpha2) * m_pyr),
         ratio = m_dual / m_pyr)
green <- "#1B7837"
panel <- function(v, ylab, log_y = FALSE) {
  p <- ggplot(summ, aes(k)) +
    geom_ribbon(aes(ymin = .data[[paste0(v, "_lo")]], ymax = .data[[paste0(v, "_hi")]]),
                fill = green, alpha = 0.3) +
    geom_line(aes(y = .data[[paste0(v, "_med")]]), colour = green, linewidth = 0.9) +
    geom_line(data = ref, aes(y = .data[[v]]), linetype = 2, colour = grey(0.25), linewidth = 0.6) +
    scale_x_continuous(labels = function(x) 100 * x, name = "Bioassay mortality (%)") +
    theme_classic(base_size = 11)
  if (log_y) {
    p + geom_hline(yintercept = 1, colour = grey(0.5)) +
      scale_y_log10(breaks = c(1, 1.5, 2, 3, 5, 10, 20), name = ylab) +
      coord_cartesian(ylim = c(0.9, 25))
  } else {
    p + scale_y_continuous(labels = function(x) 100 * x, limits = c(0, 1), name = ylab)
  }
}
fig <- panel("m_pyr", "Pyrethroid-only hut mortality (%)") |
  panel("m_dual", "Dual-AI hut mortality (%)") |
  panel("ratio", "Dual-AI / pyrethroid-only", TRUE)
ggsave(file.path(J, "weighted_vs_churcher.png"), fig, width = 12, height = 4.2, dpi = 250, bg = "white")
