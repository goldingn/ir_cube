# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# Their Fig. 1A redrawn from the recovered data: the trials sized by
# mosquitoes in the dual-AI hut; the paper's fit, its mean curve (median,
# shaded 95% CrI) and the 95% interval for an individual trial (dashed,
# beta-binomial); the 1:1 line dotted
suppressMessages({library(rstan); library(tidyverse)})
D <- Sys.getenv("D")
repo <- "/home/nick/ir_cube_checks/2026-11-30_epi_impact/nash_replicate/Mosq-Net-Efficacy"
data <- read_csv(file.path(D, "churcher2024_dual_ai_data.csv"), show_col_types = FALSE)
s <- rstan::extract(readRDS(file.path(repo, "stan model outputs/ento_g2_beta_binomial_benefit_inv_link_LancetGH2024.RDS")))
grid <- seq(0, 1, by = 0.005)
mean_curves <- plogis(outer(s$alpha_1, rep(1, length(grid))) + outer(s$alpha_2, grid))
set.seed(1)
individual <- matrix(rbeta(length(mean_curves), as.vector(s$k) * mean_curves,
                           as.vector(s$k) * (1 - mean_curves)), nrow(mean_curves))
curve <- tibble(x = grid,
                median = apply(mean_curves, 2, median),
                lower = apply(mean_curves, 2, quantile, 0.025),
                upper = apply(mean_curves, 2, quantile, 0.975),
                ind_lower = apply(individual, 2, quantile, 0.025),
                ind_upper = apply(individual, 2, quantile, 0.975))
green <- "#1B7837"
p <- ggplot(curve, aes(x)) +
  geom_abline(slope = 1, intercept = 0, linetype = 3) +
  geom_ribbon(aes(ymin = lower, ymax = upper), fill = green, alpha = 0.4) +
  geom_line(aes(y = median), colour = green, linewidth = 0.9) +
  geom_line(aes(y = ind_lower), colour = green, linetype = 2) +
  geom_line(aes(y = ind_upper), colour = green, linetype = 2) +
  geom_point(data = data, aes(x, y, size = n), colour = green, alpha = 0.6) +
  scale_size_area(max_size = 10, name = "Mosquitoes") +
  scale_x_continuous(labels = function(v) 100 * v, breaks = seq(0, 1, 0.2),
                     limits = c(0, 1), expand = c(0, 0),
                     name = "Mosquito mortality pyrethroid-only LLIN (%)") +
  scale_y_continuous(labels = function(v) 100 * v, breaks = seq(0, 1, 0.2),
                     limits = c(0, 1), expand = c(0, 0),
                     name = "Mosquito mortality pyrethroid-pyrrole ITN (%)") +
  coord_equal(clip = "off") +
  theme_classic(base_size = 11)
ggsave(file.path(D, "churcher2024_fig1a_redrawn.png"), p, width = 6.5,
       height = 5.5, dpi = 300, bg = "white")
