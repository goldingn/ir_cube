# The decay with age of each net type's killing, repelling and feeding: the hut model against its approximation for
# malariasimulation (net_draws.R: one exponential per net, gamman and rnm fitted together to killing and repelling),
# East African settings. Columns: pyrethroid-only, PBO with the East's PBO share and resistance scalings, PBO with West
# and Central's, dual-AI; rows: bioassay mortality k = 20, 50 and 80%. Lines: posterior means over the 200 draws of
# the hut model (solid) and of each draw's approximation (dashed); bands: the hut model's pointwise 95% intervals.
# Colours: the net-composition figures' (checks/plot_net_composition.R; fed in full red).
# Also writes the misfit of the approximation, per net type, k and outcome: rms_median and rms_q975, the median and
# 97.5% quantile over the draws of net_draws.R's weighted RMS over age of approximation minus hut model
# (net_draws_east_check.csv: t = 0, 0.01, ..., 3 years, trapezoid weights times the share of nets still held); at_3y,
# approximation minus hut model at 3 years, the mean over the draws. All in probability per feeding attempt.
#   Rscript analysis/hut_model/simulation/plot_net_decay.R   (after net_draws.R east)
#   writes figures/epi_impact/net_decay.png and outputs/epi_impact/net_decay_misfit.csv
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "simulation/settings.R"))
suppressMessages(library(tidyverse))
hut_curves <- read_csv(file.path(fig5_dir, "net_decay_curves_east.csv"), show_col_types = FALSE)
# the approximation: dn0 exp(-t / gamman), (rn0 - rnm) exp(-t / gamman) + rnm, s = 1 - r - d
approx_curves <- hut_curves %>%
  mutate(e = exp(-t * year / gamman), dn = dn0 * e, rn = (rn0 - rnm) * e + rnm, s = 1 - rn - dn)
models <- c("Hazard model", "Approximation for malariasimulation")
long_parts <- function(x, model) x %>% select(draw, k, type, t, Killed = dn, Repelled = rn, Fed = s) %>%
  pivot_longer(Killed:Fed, names_to = "part") %>% mutate(model = model)
curve_summary <- bind_rows(long_parts(hut_curves, models[1]), long_parts(approx_curves, models[2])) %>%
  group_by(model, k, type, t, part) %>%
  summarise(mean = mean(value), lo = quantile(value, 0.025), hi = quantile(value, 0.975), .groups = "drop")
nets <- c(pyr = "Pyrethroid-only", pbo_east = "PBO, East", pbo_west = "PBO, West and Central", dual = "Dual-AI")
parts <- c("Repelled", "Killed", "Fed")
part_cols <- setNames(c("#E0A85E", "#6A93BA", "#E41A1C"), parts)
curve_summary <- curve_summary %>%
  mutate(net = factor(nets[type], nets), part = factor(part, parts), model = factor(model, models),
         kl = factor(paste0("Bioassay mortality ", 100 * k, "%")))
part_labels <- curve_summary %>% filter(model == models[1], t == 3, type == "pyr", k == 0.2)
fig <- ggplot(curve_summary, aes(t)) +
  geom_ribbon(data = filter(curve_summary, model == models[1]), aes(ymin = lo, ymax = hi, fill = part),
              alpha = 0.25) +
  geom_line(aes(y = mean, colour = part, linetype = model), linewidth = 0.6) +
  geom_text(data = part_labels, aes(x = 2.95, y = mean, label = part), colour = "grey10", hjust = 1, vjust = -0.6,
            size = 2.8) +
  facet_grid(kl ~ net) +
  scale_colour_manual(values = part_cols, guide = "none") + scale_fill_manual(values = part_cols, guide = "none") +
  scale_linetype_manual(values = setNames(c("solid", "22"), models), name = NULL) +
  scale_x_continuous(breaks = 0:3, expand = c(0, 0), name = "Net age (years)") +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1), expand = c(0, 0), name = "Outcome of feeding attempt") +
  theme_classic(base_size = 9) +
  theme(strip.background = element_blank(), strip.text = element_text(face = "bold", size = 9),
        strip.placement = "outside", panel.spacing.x = unit(1.2, "lines"), panel.spacing.y = unit(0.8, "lines"),
        legend.position = "bottom", legend.key.width = unit(2, "lines"), plot.margin = margin(5.5, 14, 5.5, 5.5))
out <- file.path(epi_dir("figures"), "net_decay.png")
ggsave(out, fig, width = 8, height = 6.4, dpi = 300, bg = "white"); cat("wrote", out, "\n")

# the misfit table: net_draws.R's weighted RMS of each draw, and the difference at 3 years from the curves
at_3y <- bind_rows(long_parts(hut_curves, "hut_model"), long_parts(approx_curves, "approximation")) %>%
  filter(near(t, 3)) %>%
  pivot_wider(names_from = model, values_from = value) %>%
  group_by(type, k, outcome = part) %>% summarise(at_3y = mean(approximation - hut_model), .groups = "drop")
rms <- read_csv(file.path(fig5_dir, "net_draws_east_check.csv"), show_col_types = FALSE) %>%
  mutate(k = round(k, 2)) %>% filter(type %in% names(nets), k %in% unique(hut_curves$k)) %>%
  pivot_longer(c(rms_dn, rms_rn, rms_s), names_to = "outcome", values_to = "rms") %>%
  mutate(outcome = c(rms_dn = "Killed", rms_rn = "Repelled", rms_s = "Fed")[outcome]) %>%
  group_by(type, k, outcome) %>% summarise(rms_median = median(rms), rms_q975 = quantile(rms, 0.975), .groups = "drop") %>%
  left_join(at_3y, by = c("type", "k", "outcome")) %>%
  mutate(type = factor(type, names(nets)), outcome = factor(outcome, parts)) %>% arrange(type, k, outcome)
stopifnot(nrow(rms) == length(nets) * 3 * length(parts), !anyNA(rms))
out <- file.path(epi_dir("outputs"), "net_decay_misfit.csv")
write_csv(rms, out); cat("wrote", out, "\n")
print(rms %>% mutate(across(c(rms_median, rms_q975, at_3y), ~ signif(.x, 2))) %>%
        pivot_wider(names_from = outcome, values_from = c(rms_median, rms_q975, at_3y)), width = 250)
