# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# Churcher et al. 2024's dual-AI (pyrethroid-pyrrole) hut data and fits:
# x (pyrethroid-only 72 h hut mortality) exact for all 26 comparisons from the
# saved fit; dual-AI counts from the public files where given (7), otherwise
# the circle centres and sizes of their Fig. 1A (vector paths; n from the
# radius, cex = sqrt(n) / 4 in their script, calibrated on the known trials)
suppressMessages({library(rstan); library(tidyverse)})
D <- Sys.getenv("D")
repo <- "/home/nick/ir_cube_checks/2026-11-30_epi_impact/nash_replicate/Mosq-Net-Efficacy"
rows <- read_csv(file.path(D, "churcher2024_dual_ai_rows.csv"), show_col_types = FALSE)
circ <- read_csv(file.path(D, "fig1a_circles_merged.csv"), show_col_types = FALSE)
# circle for each unpublished row (by x; rows with the same x share a group)
pick <- tribble(~row, ~circle_x, ~circle_y,
  22, 0.0495, 0.686,  20, 0.0583, 0.542,  13, 0.104, 0.310,  12, 0.134, 0.197,
  10, 0.176, 0.219,   21, 0.176, 0.390,   14, 0.184, 0.633,  17, 0.182, 0.895,
  23, 0.182, 0.900,   24, 0.182, 0.341,   11, 0.208, 0.491,   8, 0.230, 0.860,
   9, 0.230, 0.753,   18, 0.323, 0.467,    7, 0.345, 0.712,  15, 0.356, 0.503,
  16, 0.540, 0.888,   26, 0.570, 0.854,   25, 0.747, 0.984)
digitised <- pick %>%
  rowwise() %>%
  mutate(i = which.min(abs(circ$x - circle_x) + abs(circ$y - circle_y)),
         y = circ$y[i], n = round(circ$n_est[i])) %>%
  ungroup() %>%
  select(row, y, n)
public_2022 <- tibble(row = c(5, 6), n = c(106, 103), d = c(81, 55))
data <- rows %>%
  select(row, x, author, n, d) %>%
  rows_update(public_2022, by = "row") %>%
  mutate(y = d / n, source = if_else(is.na(d), "From their Fig. 1A", "Public counts")) %>%
  rows_update(digitised %>% mutate(source = "From their Fig. 1A"), by = "row",
              unmatched = "ignore") %>%
  mutate(d = if_else(is.na(d), round(y * n), d))
stopifnot(!anyNA(data$y), nrow(data) == 26)
write_csv(data, file.path(D, "churcher2024_dual_ai_data.csv"))

# pointwise 95% bands of each fit's mean curve, from its joint draws
grid <- seq(0, 1, by = 0.005)
band <- function(b1, b2, label) {
  curves <- plogis(outer(b1, rep(1, length(grid))) + outer(b2, grid))
  tibble(x = grid, median = apply(curves, 2, median),
         lower = apply(curves, 2, quantile, 0.025),
         upper = apply(curves, 2, quantile, 0.975), fit = label)
}
paper <- rstan::extract(readRDS(file.path(repo, "stan model outputs/ento_g2_beta_binomial_benefit_inv_link_LancetGH2024.RDS")))
mint <- rstan::extract(readRDS(file.path(repo, "stan model outputs/ento_g2_benefit_Apr2022data.RDS")))
bands <- bind_rows(band(paper$alpha_1, paper$alpha_2, "Paper (beta-binomial, 26 trials)"),
                   band(mint$alpha1, mint$alpha2, "MINT-era (binomial, April 2022 data)"))
# where MINT reads the curve: pyrethroid-only hut mortality at bioassay
# mortality 0, 20, ..., 100% (their saved log-logistic fit, posterior medians)
ll <- rstan::extract(readRDS(file.path(repo, "stan model outputs/log_logistic_fit.RDS")))
k <- seq(0, 1, by = 0.2)
mint_x <- tibble(k = k, x = 1 / (1 + (k / median(ll$b))^(-median(ll$a))))

fit_cols <- c("Paper (beta-binomial, 26 trials)" = "#1B7837",
              "MINT-era (binomial, April 2022 data)" = "#762A83")
p <- ggplot() +
  geom_abline(slope = 1, intercept = 0, linetype = 3, colour = grey(0.4)) +
  geom_vline(data = mint_x, aes(xintercept = x), colour = grey(0.8),
             linewidth = 0.4) +
  geom_text(data = mint_x, aes(x = x, y = 0.02, label = sprintf("%.0f%%", 100 * k)),
            size = 2.3, colour = grey(0.45), hjust = -0.1, angle = 90, vjust = 1.3) +
  geom_ribbon(data = bands, aes(x, ymin = lower, ymax = upper, fill = fit),
              alpha = 0.25) +
  geom_line(data = bands, aes(x, median, colour = fit), linewidth = 0.7) +
  geom_point(data = data, aes(x, y, size = n, shape = source),
             colour = grey(0.15), fill = grey(0.15), alpha = 0.55, stroke = 0.6) +
  scale_shape_manual(values = c("Public counts" = 16, "From their Fig. 1A" = 1),
                     name = NULL) +
  scale_size_area(max_size = 9, name = "Mosquitoes\n(dual-AI hut)") +
  scale_colour_manual(values = fit_cols, name = "Mean curve (median,\npointwise 95%)") +
  scale_fill_manual(values = fit_cols, name = "Mean curve (median,\npointwise 95%)") +
  scale_x_continuous(labels = scales::percent, limits = c(0, 1),
                     name = "Pyrethroid-only hut mortality (72 h)") +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1),
                     name = "Dual-AI hut mortality (72 h)") +
  coord_equal() +
  theme_minimal(base_size = 10) +
  theme(panel.grid.minor = element_blank())
ggsave(file.path(D, "churcher2024_dual_ai.png"), p, width = 8, height = 6,
       dpi = 300, bg = "white")
cat("MINT reads the curve at pyrethroid-only hut mortality (bioassay mortality k):\n")
print(mint_x)
print(data %>% arrange(x) %>% mutate(across(c(x, y), ~ round(.x, 3))), n = 30)
