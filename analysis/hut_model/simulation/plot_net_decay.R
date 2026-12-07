# The decay of each net type's killing, repelling and feeding with age: the hut model against malariasimulation's
# approximation (DRAFT, the current approximation: gamman fitted to killing alone, repelling decaying to the untreated
# net's rnm). Lines: posterior means over the 200 draws of net_draws.R; band: the hut model's 95% interval; grey
# area: the share of nets still held, the weight of the fit.
#   Rscript analysis/hut_model/simulation/plot_net_decay.R <east | west>
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "simulation/settings.R"))
suppressMessages(library(tidyverse))
region <- commandArgs(trailingOnly = TRUE)[1]
cv <- read_csv(file.path(fig5_dir, paste0("net_decay_curves_", region, ".csv")), show_col_types = FALSE) %>%
  filter(type != "dual_product")
# malariasimulation: dn0 exp(-t / gamman), (rn0 - rnm) exp(-t / gamman) + rnm, s = 1 - r - d
ms <- cv %>% mutate(e = exp(-t * year / gamman), dn = dn0 * e, rn = (rn0 - rnm) * e + rnm, s = 1 - rn - dn)
long <- function(x, model) x %>% select(draw, k, type, t, Killed = dn, Repelled = rn, Fed = s) %>%
  pivot_longer(Killed:Fed, names_to = "part") %>% mutate(model = model)
sm <- bind_rows(long(cv, "Hut model"), long(ms, "malariasimulation")) %>%
  group_by(model, k, type, t, part) %>%
  summarise(mean = mean(value), lo = quantile(value, 0.025), hi = quantile(value, 0.975), .groups = "drop")
nets <- c(pyr = "Pyrethroid-only", pbo_east = "PBO, East", pbo_west = "PBO, West and Central", dual = "Dual-AI")
parts <- c("Repelled", "Killed", "Fed")
part_cols <- setNames(c("#E0A85E", "#6A93BA", "#C0625A"), parts)
sm <- sm %>% mutate(net = factor(nets[type], nets), part = factor(part, parts),
                    kl = factor(paste0("Bioassay mortality ", 100 * k, "%")))
# retention: malariasimulation's logistic retention (settings.R), scaled to the panel
ret_h <- net_retention_half_life_days / year; l_ret <- ret_h / sqrt(log(2) / (net_retention_k + log(2)))
S_ret <- function(t) { u <- pmin(t / l_ret, 1); ifelse(u >= 1, 0, exp(net_retention_k * (1 - 1 / (1 - u^2)))) }
ret <- tibble(t = seq(0, 3, by = 0.01), S = S_ret(t))
labs <- sm %>% filter(model == "Hut model", t == 3, type == "pyr", k == 0.2)
fig <- ggplot(sm, aes(t)) +
  geom_area(data = ret, aes(t, S), fill = "grey93", colour = NA, inherit.aes = FALSE) +
  geom_ribbon(data = filter(sm, model == "Hut model"), aes(ymin = lo, ymax = hi, fill = part), alpha = 0.25) +
  geom_line(aes(y = mean, colour = part, linetype = model), linewidth = 0.6) +
  geom_text(data = labs, aes(x = 2.95, y = mean, label = part, colour = part), hjust = 1, vjust = -0.6, size = 2.8) +
  facet_grid(kl ~ net, switch = "y") +
  scale_colour_manual(values = part_cols, guide = "none") + scale_fill_manual(values = part_cols, guide = "none") +
  scale_linetype_manual(values = c("Hut model" = "solid", malariasimulation = "22"), name = NULL) +
  scale_x_continuous(breaks = 0:3, expand = c(0, 0), name = "Net age (years)") +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1), expand = c(0, 0), name = NULL) +
  theme_classic(base_size = 9) +
  theme(strip.background = element_blank(), strip.text = element_text(face = "bold", size = 9),
        strip.placement = "outside", panel.spacing.x = unit(1.2, "lines"), panel.spacing.y = unit(0.8, "lines"),
        legend.position = "bottom", plot.margin = margin(5.5, 14, 5.5, 5.5))
out <- file.path(fig5_dir, paste0("net_decay_", region, ".png"))
ggsave(out, fig, width = 8, height = 6.4, dpi = 300, bg = "white"); cat("wrote", out, "\n")
# the retention-weighted RMS misfit of each outcome, per draw, then the posterior mean
w <- S_ret(sort(unique(cv$t))); w <- w / sum(w)
rms <- bind_rows(long(cv, "hut"), long(ms, "ms")) %>% pivot_wider(names_from = model, values_from = value) %>%
  group_by(k, type, part, draw) %>% arrange(t, .by_group = TRUE) %>%
  summarise(rms = sqrt(sum(w * (ms - hut)^2)), at3 = last(ms - hut), .groups = "drop") %>%
  group_by(k, type, part) %>% summarise(rms = mean(rms), at_3y = mean(at3), .groups = "drop")
print(rms %>% mutate(across(c(rms, at_3y), ~ round(.x, 3))) %>% pivot_wider(names_from = part, values_from = c(rms, at_3y)), width = 200)
