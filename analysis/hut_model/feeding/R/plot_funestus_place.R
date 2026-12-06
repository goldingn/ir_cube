# Where the mortality bias at An. funestus-dominated sites sits in the model (#75, Nick 6 Dec 2026), two figures:
#   funestus_cmp_<fit>.png: mortality z (check panel, new-trial predictive) of unused nets for each funestus trial
#     across six comparisons: each net type against its experiment's untreated arm, and the three between-net log
#     ratios; bottom row the mean z over all other sites (diamond). Low pyrethroid-only against control with high ratios
#     over pyrethroid-only and dual-AI / PBO near 0 points to the pyrethroid killing hazard; high PBO and dual-AI
#     against control with pyrethroid-only near 0 points to their own effects.
#   funestus_kstar_<fit>.png: for each funestus trial and pair over pyrethroid-only, the bioassay mortality k* at which
#     the model's ratio curve (pair_curves.R, the trial's region and timepoint) would match the trial's observed ratio
#     (k* solves curve(k*) = curve(k) + mean over the trial's pairs of observed minus predicted median), against the
#     posterior 95% interval of the population's k; an arrow at 0 when no k in (0, 1) reaches it.
#   Rscript analysis/hut_model/feeding/R/plot_funestus_place.R <fit>
suppressMessages(library(tidyverse))
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R")); source(file.path(HUT, "share_v1", "fit_data.R"))
source(file.path(HUT, "feeding/R/pair_curves.R"))
fit <- commandArgs(TRUE)[1]; tag <- str_remove(fit, "f3a_splPDENL_v7_")
pc <- pair_curves(fit); sd <- pc$sd; D <- pc$D
trials <- read_csv(file.path(fit_data(fit)$dir, "trials.csv"), show_col_types = FALSE) %>% select(trial, site, year)
u <- read_csv(file.path(FEED_OUT, "results", paste0("check_panel_units_", fit, ".csv")), show_col_types = FALSE) %>%
  filter(family %in% c("Against control", "Between nets"), outcome == "Mortality", age == "New") %>%
  left_join(trials, by = "trial") %>%
  mutate(z = qnorm(pmin(pmax(pit, 5e-4), 1 - 5e-4)), cmp = if_else(family == "Against control", paste(type, "vs control"), type),
         fun = species == "funestus_group", lab = paste0(str_replace(site, "_", ", "), " ", year, " (", trial, ")"))
cmps <- c("Pyrethroid-only vs control", "PBO vs control", "Dual-AI vs control", "PBO / Pyrethroid-only", "Dual-AI / Pyrethroid-only", "Dual-AI / PBO")
f <- u %>% filter(fun) %>% mutate(lab = factor(lab, c(unique(lab[order(-year)]), "Other sites: mean z")))
oth <- u %>% filter(!fun) %>% group_by(cmp) %>% summarise(z = mean(z), n = n(), .groups = "drop") %>% mutate(lab = factor("Other sites: mean z", levels(f$lab)))
g1 <- ggplot(mutate(f, cmp = factor(cmp, cmps)), aes(z, lab)) + geom_vline(xintercept = 0, colour = grey(0.5), linewidth = 0.4) +
  geom_vline(xintercept = c(-1.96, 1.96), colour = grey(0.6), linewidth = 0.3, linetype = "dashed") +
  geom_point(size = 1.8, colour = grey(0.15), alpha = 0.8) +
  geom_point(data = mutate(oth, cmp = factor(cmp, cmps)), shape = 18, size = 3.5, colour = "#3E6E9E") +
  facet_wrap(~ cmp, nrow = 1, drop = FALSE) + scale_y_discrete(drop = FALSE) + coord_cartesian(xlim = c(-3.4, 3.4)) +
  labs(x = "Mortality z against the new-trial predictive distribution (positive: more killing, or larger advantage, than predicted)", y = NULL,
       title = sprintf("%s: unused nets at An. funestus-dominated sites", tag)) +
  theme_minimal(base_size = 8) + theme(panel.grid.minor = element_blank())
ggsave(file.path(FEED_OUT, "figures", paste0("funestus_cmp_", tag, ".png")), g1, width = 13, height = 3.6, dpi = 200, bg = "white")
cat("mean z by comparison, funestus vs other sites:\n")
print(u %>% group_by(cmp, fun) %>% summarise(units = n(), mean_z = round(mean(z), 2), .groups = "drop") %>%
        pivot_wider(names_from = fun, values_from = c(units, mean_z)) %>% as.data.frame())

# k* per funestus trial and pair over pyrethroid-only
kq <- function(l) quantile(D$k[pc$i, l], c(0.025, 0.5, 0.975))
cv <- pc$curves
kstar_of <- function(rg, pr, tm, k0, delta) {
  cc <- cv[cv$region == rg & cv$pair == pr & cv$time == tm, ]; target <- approx(cc$k, cc$m, k0)$y + delta
  if (target > max(cc$m)) NA_real_ else if (target < min(cc$m)) 1 else approx(cc$m, cc$k, target, ties = mean)$y
}
ks <- f %>% filter(family == "Between nets", type != "Dual-AI / PBO") %>% mutate(time = paste(tp, "h"), l = sd$lat_a[a2]) %>%
  group_by(lab, trial, type, region, time, l) %>% summarise(delta = mean(y - pred), pairs = n(), .groups = "drop") %>%
  mutate(k_lo = map_dbl(l, ~ kq(.x)[1]), k_med = map_dbl(l, ~ kq(.x)[2]), k_hi = map_dbl(l, ~ kq(.x)[3]),
         kstar = pmap_dbl(list(region, type, time, k_med, delta), kstar_of), reach = !is.na(kstar))
g2 <- ggplot(ks, aes(y = lab)) + geom_linerange(aes(xmin = k_lo * 100, xmax = k_hi * 100), colour = "#5B8DB8", linewidth = 2, alpha = 0.5) +
  geom_point(aes(x = k_med * 100), colour = "#3E6E9E", size = 2) +
  geom_point(data = filter(ks, reach), aes(x = kstar * 100), shape = 4, size = 3, stroke = 1, colour = "#C03A2B") +
  geom_segment(data = filter(ks, !reach), aes(x = 6, xend = 0, y = lab, yend = lab), colour = "#C03A2B", linewidth = 0.6,
               arrow = arrow(length = unit(0.12, "cm"))) +
  facet_wrap(~ type, nrow = 1) + coord_cartesian(xlim = c(0, 100)) +
  labs(x = "Bioassay mortality k (%): fitted 95% interval and median (blue); k at which the model would match the trial (red cross; arrow: below 0)",
       y = NULL, title = sprintf("%s: An. funestus-dominated trials, mortality ratios over pyrethroid-only nets", tag)) +
  theme_minimal(base_size = 8) + theme(panel.grid.minor = element_blank())
ggsave(file.path(FEED_OUT, "figures", paste0("funestus_kstar_", tag, ".png")), g2, width = 10, height = 3.2, dpi = 200, bg = "white")
print(ks %>% transmute(trial, type, time, pairs, delta = round(delta, 2), k_med = round(k_med, 2), k_lo = round(k_lo, 2), k_hi = round(k_hi, 2), kstar = round(kstar, 2)) %>% as.data.frame())
