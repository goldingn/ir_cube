# Effectiveness curves and break-even susceptibility of one region's nets, from the emulator (emulator.R) at the
# hut-model draws of each net type's new-net feeding success s = s_n0, killed share of blocked attempts
# q = dn0 / (dn0 + rn0) and insecticidal decay gamman against bioassay mortality k (net_draws.R; types pyr, pbo_east,
# pbo_west, dual). The draws are clamped to the design's ranges (s <= 0.5, q <= 0.8, half-life in half_life_range),
# as the emulator is not extrapolated; the shares clamped are reported. At each prevalence level, read as the annual
# mean PfPR2-10 in the year before distribution, each stratum's log EIR giving it (the inverse of its prevalence
# smooth), and there the share of cases averted A(s, q, g) = 1 - exp(y(s, q, log g)), relative to pyrethroid-only nets
# against susceptible mosquitoes:
#   e(k)          = A(pyr(k)) / A(pyr(1))         pyrethroid-only nets
#   e_d(k)        = A(dual(k)) / A(pyr(1))        dual-AI nets
#   e_pbo_east(k) = A(pbo_east(k)) / A(pyr(1))    pyrethroid-PBO nets, East
#   e_pbo_west(k) = A(pbo_west(k)) / A(pyr(1))    pyrethroid-PBO nets, West and Central
# on k = 0, 0.01, ..., 1; then, with the 8 strata averaged with equal weight as in Fig. 5, the break-even k* of each
# draw, where e(k) = e* e_d(k) (break_even and break_even_susceptibility() of R/net_effectiveness.R: 1 = none,
# dual-AI nets more cost-effective at every k).
# Writes <HUT_OUT>/fig5/curves_<region>.rds (stratum_curves: every stratum, prevalence, draw and k; levels: each
# stratum's log EIR at each prevalence level; break_even), k_star_<region>.csv and curves_<region>.png.
#   Rscript analysis/hut_model/simulation/curves.R <east | west>
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "simulation/settings.R"))
suppressMessages({
  library(tidyverse)
  library(mgcv)
})
source(file.path(HUT, "simulation/emulator_curves.R"))
source("R/net_effectiveness.R")
region <- commandArgs(trailingOnly = TRUE)[1]
stopifnot(region %in% c("east", "west"))
emulator <- readRDS(file.path(sim_dir, "emulator.rds"))

# the draws, clamped to the design
types <- c("pyr", "pbo_east", "pbo_west", "dual")
draw_file <- file.path(fig5_dir, paste0("net_draws_", region, ".csv"))
hut <- read_csv(draw_file, show_col_types = FALSE)
stopifnot(all(c("draw", "k", paste0(c("s_", "q_", "gamman_"), rep(types, each = 3))) %in% names(hut)),
          all(near(sort(unique(hut$k)), k_grid)))
s_range <- emulator[[1]]$s_range
q_range <- emulator[[1]]$q_range
log_g_range <- emulator[[1]]$log_g_range
hut_long <- net_draws_long(hut, types)
clamped <- hut_long %>%
  group_by(type) %>%
  summarise(s_above = mean(s_n0 > s_range[2]),
            q_above = mean(q_kill > q_range[2]),
            half_life_below = mean(log_g < log_g_range[1]),
            half_life_above = mean(log_g > log_g_range[2]), .groups = "drop")
hut_long <- clamp_to_design(hut_long, emulator)
n_draws_used <- n_distinct(hut_long$draw)

# each stratum's log EIR at each prevalence level
levels <- expand_grid(stratum = strata$stratum, prevalence = prevalence_levels) %>%
  mutate(log_eir = map2_dbl(stratum, prevalence, function(s, p) {
    inverse_prevalence(emulator[[s]]$prevalence, emulator[[s]]$log_eir_range, p)
  }))
stopifnot(!anyNA(levels$log_eir))

# A at every draw, k and type, per stratum and level; relative to the draw's pyrethroid-only net at k = 1
stratum_curves <- levels %>%
  pmap_dfr(function(stratum, prevalence, log_eir) {
    relative_averted(hut_long, emulated_y(emulator, stratum, hut_long, log_eir)) %>%
      transmute(stratum = stratum, prevalence = prevalence, draw, k, e = pyr, e_d = dual,
                e_pbo_east = pbo_east, e_pbo_west = pbo_west)
  })

curves <- stratum_curves %>%
  group_by(draw, prevalence, k) %>%
  summarise(across(c(e, e_d, e_pbo_east, e_pbo_west), mean), .groups = "drop") %>%
  mutate(threshold = break_even * e_d)
k_star <- curves %>%
  group_by(draw, prevalence) %>%
  summarise(k_star = break_even_susceptibility(k, e - threshold), .groups = "drop")

saveRDS(list(region = region, levels = levels, stratum_curves = stratum_curves, break_even = break_even),
        file.path(fig5_dir, paste0("curves_", region, ".rds")))

pct <- function(x) if_else(x >= 1, "none", sprintf("%.1f", 100 * x))
k_table <- k_star %>%
  group_by(prevalence) %>%
  summarise(median = median(k_star),
            lower = quantile(k_star, 0.025, type = 1),
            upper = quantile(k_star, 0.975, type = 1),
            p_none = mean(k_star >= 1), .groups = "drop") %>%
  mutate(text = sprintf("%2.0f%%: %s [%s, %s], P(none) %.2f", 100 * prevalence, pct(median), pct(lower),
                        pct(upper), p_none))
write_csv(select(k_table, -text), file.path(fig5_dir, paste0("k_star_", region, ".csv")))
cat(sprintf("\nregion %s, draws %s: e* = %.4f; %d draws\n", region, draw_file, break_even, n_draws_used))
cat("Shares of draw values clamped to the design (s above", s_range[2], "; q above", q_range[2],
    "; half-life below or above", paste(half_life_range, collapse = "-"), "years):\n")
print(as.data.frame(clamped), digits = 3, row.names = FALSE)
cat("\nBreak-even k* (bioassay mortality, %) by PfPR: posterior median [95% interval],",
    "P(none = dual-AI more cost-effective at every k):\n")
cat(k_table$text, sep = "\n")
cat("\nEffectiveness at k = 0, 0.5, 1 by PfPR (posterior median, strata averaged; relative to pyrethroid-only nets",
    "at k = 1):\n")
curves %>%
  filter(round(k, 2) %in% c(0, 0.5, 1)) %>%
  group_by(prevalence, k) %>%
  summarise(across(c(e, e_d, e_pbo_east, e_pbo_west), median), .groups = "drop") %>%
  as.data.frame() %>%
  print(digits = 3, row.names = FALSE)

# the figure: e(k), the break-even e* e_d(k) and the PBO nets' curves by prevalence, posterior median and pointwise
# 95% band
curve_labels <- c(e = "Pyrethroid-only", threshold = "Break-even",
                  e_pbo_east = "PBO, East", e_pbo_west = "PBO, West/Central")
curve_cols <- c(e = "#2B7BC4", threshold = "#AE017E",
                e_pbo_east = "#8279BE", e_pbo_west = "#B5AEDC")
bands <- curves %>%
  pivot_longer(c(e, threshold, e_pbo_east, e_pbo_west), names_to = "curve") %>%
  group_by(prevalence, k, curve) %>%
  summarise(median = median(value), lower = quantile(value, 0.025),
            upper = quantile(value, 0.975), .groups = "drop") %>%
  mutate(curve = factor(curve, names(curve_labels)))
facet_labels <- setNames(
  sprintf("PfPR %.0f%%\nk* %s", 100 * k_table$prevalence,
          if_else(k_table$median >= 1, "none",
                  sprintf("%.0f%% [%s, %s]", 100 * k_table$median,
                          pct(k_table$lower), pct(k_table$upper)))),
  k_table$prevalence)
fig <- ggplot(bands, aes(k, colour = curve, fill = curve)) +
  geom_ribbon(data = filter(bands, curve %in% c("e", "threshold")),
              aes(ymin = lower, ymax = upper), colour = NA, alpha = 0.25) +
  geom_line(aes(y = median), linewidth = 0.5) +
  facet_wrap(~ prevalence, nrow = 2,
             labeller = labeller(prevalence = facet_labels)) +
  scale_colour_manual(values = curve_cols, labels = curve_labels, name = NULL) +
  scale_fill_manual(values = curve_cols, labels = curve_labels, name = NULL) +
  scale_x_continuous(labels = scales::percent, breaks = c(0, 0.5, 1)) +
  scale_y_continuous(labels = scales::percent) +
  labs(x = "Bioassay mortality",
       y = "Cases averted, relative to pyrethroid-only nets at 100%",
       title = "Effectiveness curves") +
  theme_minimal(base_size = 9) +
  theme(legend.position = "bottom", panel.grid.minor = element_blank())
file <- file.path(fig5_dir, paste0("curves_", region, ".png"))
ggsave(file, fig, width = 9, height = 6, dpi = 200, bg = "white")
cat("wrote", file, "\n")
