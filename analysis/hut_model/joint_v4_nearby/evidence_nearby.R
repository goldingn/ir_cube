# Evidence for the dual-AI scenarios with and without nearby bioassays (2 Dec 2026), from the stepping-stone runs
# (stepping_stone.R, target `treated`, K = 20, powers (k/K)^3, 500 warmup / 600 draws, theta_D prior scale 1.5,
# without PBO arms). Baseline (no nearby data): joint_v4/ml (seeds 3000 and 4000); each nearby option: ml/ here.
# As joint_v4/evidence.R: runs of one scenario with different seeds are averaged, and the SE combines each run's own
# (delta method) with the spread between seeds. Log Bayes factors against the free model of the same option (the
# conditioning data differ between options, so marginal likelihoods compare only within an option), and of
# reversion-only against superiority-only. Writes ml/evidence_nearby.csv and figures/evidence_nearby.png.
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
source(file.path(HUT, "joint_v4_nearby/common.R"))
suppressMessages(library(patchwork))
read_runs <- function(dir) map_dfr(Sys.glob(file.path(dir, "ml", "ss_*.csv")), ~ read_csv(.x, show_col_types = FALSE))
opt_of <- function(run) {
  num <- function(key, default) as.numeric(coalesce(str_match(run, paste0(key, "([0-9.]+)"))[, 2], default))
  tibble(nearby_km = num("nearby_km", "0"), nearby_window = num("nearby_window", "0"),
         loc_slope = num("loc_slope", "0"))
}
runs <- bind_rows(read_runs(V4) %>% filter(str_detect(run, "drop_pbo1$")),   # baseline: no other options
                  read_runs(NB)) %>%
  filter(target == "treated", str_detect(run, "drop_pbo1"), !str_detect(run, "theta_scale|concave")) %>%
  bind_cols(opt_of(.$run)) %>%
  mutate(option = pmap_chr(list(nearby_km, nearby_window, loc_slope),
                           ~ option_label(list(nearby_km = ..1, nearby_window = ..2, loc_slope = ..3))))
scen <- runs %>% group_by(option, nearby_km, nearby_window, loc_slope, dual) %>%
  summarise(seeds = n(), log_ml_mean = mean(log_ml),
            se = sqrt(mean(se^2) / n() + if (n() > 1) var(log_ml) / n() else 0),
            seed_spread = if (n() > 1) diff(range(log_ml)) else NA_real_, min_ess = min(min_ess),
            divergent = sum(divergent), max_rhat_ll = max(max_rhat_ll), .groups = "drop")
ev <- scen %>% group_by(option) %>% filter(any(dual == "free")) %>%
  mutate(log_bf = log_ml_mean - log_ml_mean[dual == "free"],
         se_bf = sqrt(se^2 + se[dual == "free"]^2) * (dual != "free")) %>% ungroup()
rs <- scen %>% filter(dual %in% c("reversion-only", "superiority-only")) %>% group_by(option) %>%
  filter(n() == 2) %>%
  summarise(log_bf_rev_vs_sup = log_ml_mean[dual == "reversion-only"] - log_ml_mean[dual == "superiority-only"],
            se = sqrt(sum(se^2)), .groups = "drop")
options(width = 200)
print(ev %>% mutate(across(where(is.double), ~ round(.x, 3))) %>% arrange(option, dual), n = 50)
print(rs %>% mutate(across(where(is.double), ~ round(.x, 2))))
dir.create(file.path(NB, "ml"), showWarnings = FALSE)
write_csv(ev %>% left_join(rs, by = "option"), file.path(NB, "ml", "evidence_nearby.csv"))
labels <- c(free = "Both (free)", `reversion-only` = "No advantage when susceptible",
            `superiority-only` = "Advantage irrespective of resistance", churcher = "Churcher et al.'s chain")
cols <- setNames(c("#08519C", "#6BAED6", "#E6550D", grey(0.45)), labels)
opt_levels <- ev %>% distinct(option, nearby_km, nearby_window, loc_slope) %>%
  arrange(desc(nearby_km == 0), nearby_window == 0, nearby_km, loc_slope) %>% pull(option)
fig_data <- ev %>% mutate(scenario = factor(labels[dual], levels = labels),
                          option = factor(option, levels = rev(opt_levels)))
pd <- position_dodge(width = 0.7)
bf <- ggplot(fig_data, aes(log_bf, option, colour = scenario)) +
  geom_vline(xintercept = 0, colour = grey(0.6), linewidth = 0.4) +
  geom_vline(xintercept = c(-log(10), log(10)), colour = grey(0.8), linetype = "22", linewidth = 0.4) +
  geom_errorbar(aes(xmin = log_bf - 2 * se_bf, xmax = log_bf + 2 * se_bf), orientation = "y", width = 0.25,
                position = pd) +
  geom_point(size = 2.2, position = pd) +
  scale_colour_manual(values = cols, name = NULL, breaks = labels) +
  labs(x = "Log Bayes factor against the free model", y = NULL) +
  theme_classic(base_size = 11) + theme(legend.position = "bottom") + guides(colour = guide_legend(nrow = 2))
rs_data <- rs %>% mutate(option = factor(option, levels = rev(opt_levels)))
rvs <- ggplot(rs_data, aes(log_bf_rev_vs_sup, option)) +
  geom_vline(xintercept = 0, colour = grey(0.6), linewidth = 0.4) +
  geom_vline(xintercept = c(-log(10), log(10)), colour = grey(0.8), linetype = "22", linewidth = 0.4) +
  geom_errorbar(aes(xmin = log_bf_rev_vs_sup - 2 * se, xmax = log_bf_rev_vs_sup + 2 * se), orientation = "y",
                width = 0.2, colour = "#08519C") +
  geom_point(size = 2.4, colour = "#08519C") +
  labs(x = "Log Bayes factor, reversion-only against superiority-only", y = NULL) +
  theme_classic(base_size = 11) + theme(axis.text.y = element_blank())
dir.create(file.path(NB, "figures"), showWarnings = FALSE)
ggsave(file.path(NB, "figures", "evidence_nearby.png"), bf + rvs + plot_layout(widths = c(1.6, 1)),
       width = 11, height = 4.6, dpi = 220, bg = "white")
