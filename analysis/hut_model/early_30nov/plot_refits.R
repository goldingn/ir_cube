# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# Their Fig. 1A under three fits, side by side: as published (their saved
# fit, binomial and beta-binomial likelihoods of the same counts); the
# beta-binomial alone; and the beta-binomial with logit pyrethroid-only
# mortality as the predictor. Each: mean curve (median, shaded pointwise 95%
# CrI), dashed pointwise 95% for a single trial's mortality, 1:1 dotted
suppressMessages({library(rstan); library(tidyverse)})
D <- Sys.getenv("D")
repo <- "/home/nick/ir_cube_checks/2026-11-30_epi_impact/nash_replicate/Mosq-Net-Efficacy"
data <- read_csv(file.path(D, "churcher2024_dual_ai_data.csv"), show_col_types = FALSE)
grid <- c(0.0005, seq(0.005, 0.995, by = 0.005), 0.9995)
curves <- function(s, logit_x, label) {
  predictor <- if (logit_x) qlogis(grid) else grid
  mean_curves <- plogis(outer(as.vector(s$alpha_1), rep(1, length(grid))) +
                          outer(as.vector(s$alpha_2), predictor))
  k <- as.vector(s$k)
  set.seed(1)
  individual <- matrix(rbeta(length(mean_curves), k * mean_curves,
                             k * (1 - mean_curves)), nrow(mean_curves))
  tibble(model = label, x = grid,
         median = apply(mean_curves, 2, median),
         lower = apply(mean_curves, 2, quantile, 0.025),
         upper = apply(mean_curves, 2, quantile, 0.975),
         ind_lower = apply(individual, 2, quantile, 0.025),
         ind_upper = apply(individual, 2, quantile, 0.975))
}
labels <- c("As published (binomial + beta-binomial)",
            "Beta-binomial", "Beta-binomial, logit pyrethroid-only mortality")
fits <- bind_rows(
  curves(rstan::extract(readRDS(file.path(repo, "stan model outputs/ento_g2_beta_binomial_benefit_inv_link_LancetGH2024.RDS"))),
         FALSE, labels[1]),
  curves(rstan::extract(readRDS(file.path(D, "fits/beta_binomial.rds"))), FALSE, labels[2]),
  curves(rstan::extract(readRDS(file.path(D, "fits/beta_binomial_logit_x.rds"))), TRUE, labels[3])
) %>%
  mutate(model = factor(model, levels = labels))
green <- "#1B7837"
p <- ggplot(fits, aes(x)) +
  geom_abline(slope = 1, intercept = 0, linetype = 3) +
  geom_ribbon(aes(ymin = lower, ymax = upper), fill = green, alpha = 0.4) +
  geom_line(aes(y = median), colour = green, linewidth = 0.9) +
  geom_line(aes(y = ind_lower), colour = green, linetype = 2) +
  geom_line(aes(y = ind_upper), colour = green, linetype = 2) +
  geom_point(data = data, aes(x, y, size = n), colour = green, alpha = 0.6) +
  facet_wrap(~ model, nrow = 1, labeller = label_wrap_gen(28)) +
  scale_size_area(max_size = 8, name = "Mosquitoes") +
  scale_x_continuous(labels = function(v) 100 * v, breaks = seq(0, 1, 0.2),
                     limits = c(0, 1), expand = c(0, 0),
                     name = "Mosquito mortality pyrethroid-only LLIN (%)") +
  scale_y_continuous(labels = function(v) 100 * v, breaks = seq(0, 1, 0.2),
                     limits = c(0, 1), expand = c(0, 0),
                     name = "Mosquito mortality pyrethroid-pyrrole ITN (%)") +
  coord_equal(clip = "off") +
  theme_classic(base_size = 11) +
  theme(strip.background = element_blank(), panel.spacing = unit(1.2, "lines"))
ggsave(file.path(D, "churcher2024_fig1a_refits.png"), p, width = 13, height = 5.2,
       dpi = 300, bg = "white")
# the mean curve where MINT reads it: pyrethroid-only hut mortality at
# bioassay mortality 0, 20, ..., 100% (their log-logistic fit's medians)
at <- c(0.0005, 0.339, 0.426, 0.480, 0.519, 0.548)
fits %>%
  filter(map_lgl(x, function(v) any(abs(v - at) < 0.0026))) %>%
  transmute(model, x = round(x, 3),
            mean = sprintf("%.2f (%.2f-%.2f)", median, lower, upper)) %>%
  print(n = 30)
