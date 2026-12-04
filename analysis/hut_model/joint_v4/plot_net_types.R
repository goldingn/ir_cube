# Supplementary figures of the fitted model across the three net types (2 Dec 2026), for each fit with PBO arms (free,
# advantage only, reversion only). Hazards at the typical exposure (site, trial and arm effects zero): pyrethroid
# 2^(-t / tau_P) (psi0 + psi1 k); each second ingredient 2^(-t / tau_j) (theta_j + lambda_j psi1 (1 - k)); k bioassay
# mortality, t net age (years).
# - Fit to data (fit_<fit>.png): 72 h hut mortality, background (1 + delta0) e^alpha included, posterior mean and 95%
#   interval, against k for new nets (with the new-net arms) and against t at the median bioassay mortality of the
#   arms in trials that tested aged nets (with those trials' arms, pooled by trial, product and age, joined by trial
#   and product).
# - Model behaviour (resistance_<fit>.png against k for new nets; age_<fit>.png against t at k = 50%): no data and no
#   background. Top rows: proportion killed by the net, 1 - exp(-hazard), posterior mean and 95% interval. Bottom rows:
#   posterior means of the killing hazards, stacked, with the proportion killed on the right-hand axis.
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
source(file.path(HUT, "joint_v4/common.R"))
suppressMessages(library(patchwork))
fits <- c(free = "pbo_free_dual_free_psi0_free", advantage_only = "pbo_free_dual_superiority-only_psi0_free",
          reversion_only = "pbo_free_dual_reversion-only_psi0_free")
nets <- c(pyrethroid = "Pyrethroid-only", pbo = "PBO", dual = "Dual-AI")
net_cols <- c(`Pyrethroid-only` = "#56B1F7", PBO = "#8279BE", `Dual-AI` = "#AE017E")
part_cols <- c(Pyrethroid = "#56B1F7", PBO = "#8279BE", Chlorfenapyr = "#AE017E")
k_grid <- seq(0, 1, by = 0.01); t_grid <- seq(0, 3, by = 0.05)
k_behaviour <- 0.5
hazard_max <- 1.6

# data: 72 h arms; bioassay mortality pooled over the population's bioassays for the net's pyrethroid (else all)
arms <- read_csv(file.path(DATA, "arms.csv"), show_col_types = FALSE)
trials <- read_csv(file.path(DATA, "trials.csv"), show_col_types = FALSE)
bio <- read_csv(file.path(DATA, "bioassays.csv"), show_col_types = FALSE) %>%
  mutate(population = trials$population[match(trial, trials$trial)])
k_same <- bio %>% group_by(population, insecticide) %>% summarise(k = sum(D) / sum(N), .groups = "drop")
k_any <- bio %>% group_by(population) %>% summarise(k_any = sum(D) / sum(N), .groups = "drop")
obs <- arms %>% filter(!is.na(d72), type != "untreated") %>%
  mutate(population = trials$population[match(trial, trials$trial)], m = d72 / n,
         net = factor(nets[type], levels = nets)) %>%
  left_join(k_same, by = c("population", "pyrethroid" = "insecticide")) %>% left_join(k_any, by = "population") %>%
  mutate(k = coalesce(k, k_any))
new_arms <- obs %>% filter(age_years == 0, !is.na(k)) %>% mutate(x = k)
aged_trials <- obs %>% filter(age_years > 0) %>% pull(trial) %>% unique()
age_arms <- obs %>% filter(trial %in% aged_trials)
k_age <- median(age_arms$k, na.rm = TRUE)
# arms of the same trial, product and age pooled for display
age_points <- age_arms %>% group_by(trial, product, net, x = age_years) %>%
  summarise(m = sum(d72) / sum(n), n = sum(n), .groups = "drop")

# hazards, and the proportion killed with (hut_*) and without (net_*) background mortality
hazards <- function(p, k, t) {
  crossing(p, k = k, t = t) %>%
    mutate(Pyrethroid = 2^(-t / tau_P) * (psi0 + psi1 * k),
           PBO = 2^(-t / tau_B) * (theta_B + lambda_B * psi1 * (1 - k)),
           Chlorfenapyr = 2^(-t / tau_D) * (theta_D + lambda_D * psi1 * (1 - k)),
           net_pyrethroid = 1 - exp(-Pyrethroid), net_pbo = 1 - exp(-Pyrethroid - PBO),
           net_dual = 1 - exp(-Pyrethroid - Chlorfenapyr),
           hut_pyrethroid = 1 - exp(-Background - Pyrethroid), hut_pbo = 1 - exp(-Background - Pyrethroid - PBO),
           hut_dual = 1 - exp(-Background - Pyrethroid - Chlorfenapyr))
}
mortality <- function(h, x, which) {
  h %>% select({{ x }}, starts_with(paste0(which, "_"))) %>%
    pivot_longer(starts_with(paste0(which, "_")), names_to = "net", names_prefix = paste0(which, "_"),
                 values_to = "m") %>%
    group_by(net, x = {{ x }}) %>%
    summarise(mean = mean(m), lo = quantile(m, 0.025), hi = quantile(m, 0.975), .groups = "drop") %>%
    mutate(net = factor(nets[net], levels = nets))
}
stack <- function(h, x) {
  h %>% group_by(x = {{ x }}) %>%
    summarise(across(c(Pyrethroid, PBO, Chlorfenapyr), mean), .groups = "drop") %>%
    crossing(net = factor(nets, levels = nets)) %>%
    pivot_longer(c(Pyrethroid, PBO, Chlorfenapyr), names_to = "part", values_to = "hazard") %>%
    filter(part == "Pyrethroid" | (part == "PBO" & net == "PBO") | (part == "Chlorfenapyr" & net == "Dual-AI")) %>%
    mutate(part = factor(part, levels = rev(names(part_cols))))
}

theme_fig <- theme_classic(base_size = 9) +
  theme(strip.background = element_blank(), strip.text = element_text(face = "bold", size = 9),
        panel.spacing.x = unit(2, "lines"), legend.position = "bottom", legend.key.size = unit(0.35, "cm"),
        plot.tag = element_text(face = "bold"))
no_strips <- theme(strip.text = element_blank())
y_pct <- function(lab) scale_y_continuous(labels = scales::percent, limits = c(0, 1), expand = c(0, 0), name = lab)
x_pct <- scale_x_continuous(labels = scales::percent, expand = c(0, 0), name = "Bioassay mortality")
x_age <- scale_x_continuous(breaks = 0:3, expand = c(0, 0), name = "Net age (years)")
curve_layers <- function() {
  list(geom_ribbon(aes(ymin = lo, ymax = hi, fill = net), alpha = 0.25),
       geom_line(aes(y = mean, colour = net), linewidth = 0.7), facet_wrap(~ net),
       scale_colour_manual(values = net_cols, guide = "none"), scale_fill_manual(values = net_cols, guide = "none"))
}
# fit to data: curves with the arms; points of the same trial and product joined when `join` (the aged-net trials)
fit_row <- function(s, points, x_scale, join = FALSE) {
  ggplot(s, aes(x)) +
    (if (join) geom_line(data = points, aes(y = m, group = paste(trial, product)), colour = grey(0.82),
                         linewidth = 0.3)) +
    geom_point(data = points, aes(y = m, size = n), colour = grey(0.72), stroke = 0) +
    curve_layers() + x_scale + y_pct("Hut mortality, 72 h") +
    scale_size_area(max_size = 2.5, guide = "none") + theme_fig
}
killed_row <- function(s, x_scale) {
  ggplot(s, aes(x)) + curve_layers() + x_scale + y_pct("Killed by the net, 72 h") + theme_fig +
    theme(axis.title.x = element_blank())
}
hazard_row <- function(s, x_scale) {
  ggplot(s, aes(x, hazard, fill = part)) + geom_area(colour = NA) +
    facet_wrap(~ net) + x_scale +
    scale_fill_manual(values = part_cols, name = NULL, breaks = names(part_cols)) +
    scale_y_continuous(limits = c(0, hazard_max), expand = c(0, 0), name = "Killing hazard",
                       sec.axis = sec_axis(~ 1 - exp(-.x), name = "Killed by the net, 72 h",
                                           breaks = c(0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8),
                                           labels = scales::percent)) +
    theme_fig + no_strips
}
total_hazard <- function(s) s %>% group_by(net, x) %>% summarise(H = sum(hazard), .groups = "drop") %>% pull(H)
save_fig <- function(plot, name) {
  ggsave(file.path(V4, "figures", "net_types", name), plot + plot_annotation(tag_levels = "A"),
         width = 7.2, height = 5.2, dpi = 300, bg = "white")
}

for (fit in names(fits)) {
  d <- readRDS(file.path(V4, "fits", paste0(fits[[fit]], ".rds")))$draws
  i <- round(seq(1, length(d$alpha), length.out = 1000))
  p <- tibble(draw = seq_along(i), Background = ((1 + d$delta0) * exp(d$alpha))[i], psi0 = d$psi0[i],
              psi1 = d$psi1[i], theta_B = d$theta[i, 1], lambda_B = d$lambda[i, 1], theta_D = d$theta[i, 2],
              lambda_D = d$lambda[i, 2], tau_P = d$tau[i, 1], tau_B = d$tau[i, 2], tau_D = d$tau[i, 3])
  rm(d); invisible(gc())
  h_k <- hazards(p, k_grid, 0); h_age <- hazards(p, k_age, t_grid); h_t <- hazards(p, k_behaviour, t_grid)
  stopifnot(max(total_hazard(stack(h_k, k)), total_hazard(stack(h_t, t))) < hazard_max)

  save_fig(fit_row(mortality(h_k, k, "hut"), new_arms, x_pct) /
             (fit_row(mortality(h_age, t, "hut"), age_points, x_age, join = TRUE) + no_strips),
           paste0("fit_", fit, ".png"))
  save_fig(killed_row(mortality(h_k, k, "net"), x_pct) / hazard_row(stack(h_k, k), x_pct),
           paste0("resistance_", fit, ".png"))
  save_fig(killed_row(mortality(h_t, t, "net"), x_age) / hazard_row(stack(h_t, t), x_age),
           paste0("age_", fit, ".png"))
  cat(fit, ": half-lives (y) pyrethroid", sprintf("%.1f", median(p$tau_P)), "PBO", sprintf("%.1f", median(p$tau_B)),
      "chlorfenapyr", sprintf("%.1f", median(p$tau_D)), "\n")
}
cat("bioassay mortality for the fit-to-data age row:", scales::percent(k_age, 0.1), "(", nrow(age_arms), "arms in",
    length(aged_trials), "trials,", sum(is.na(age_arms$k)), "without bioassays )\n")
