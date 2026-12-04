# Evidence for the dual-AI scenarios (2 Dec 2026), from the stepping-stone runs in ml/ (stepping_stone.R, target
# `treated`: the marginal likelihood of all pyrethroid-only, PBO and dual-AI arms given the untreated arms and the
# bioassays, so every scenario, Churcher's fixed chain included, is scored on the same data). Scenarios: reversion
# only (theta_D = 0), superiority only (lambda_D = 0), free (both), and Churcher's chain (fixed values). Runs of one
# scenario with different seeds are averaged; the standard error combines each run's own (delta method) with the
# spread between seeds. Log Bayes factors are against the free model; posterior probabilities over the three
# mechanistic scenarios with equal prior odds (Churcher's scenario is a test, not averaged: its values were fitted to
# largely the same trials), for each prior scale of theta_D. Writes ml/evidence.csv and figures/evidence.png.
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
source(file.path(HUT, "joint_v4/common.R"))
suppressMessages(library(patchwork))
runs <- map_dfr(Sys.glob(file.path(V4, "ml", "ss_*.csv")), ~ read_csv(.x, show_col_types = FALSE)) %>%
  filter(!is.na(run), target == "treated")
scen <- runs %>%
  mutate(data = if_else(str_detect(run, "drop_pbo1"), "Without PBO arms", "With PBO arms"),
         theta_scale = as.numeric(coalesce(str_match(run, "theta_scale_dual([0-9.]+)")[, 2], "1.5")),
         concave = str_detect(run, "concave1")) %>%
  group_by(data, dual, theta_scale, concave) %>%
  summarise(seeds = n(), log_ml_mean = mean(log_ml),
            se = sqrt(mean(se^2) / n() + if (n() > 1) var(log_ml) / n() else 0),
            seed_spread = if (n() > 1) diff(range(log_ml)) else NA_real_, min_ess = min(min_ess),
            divergent = sum(divergent), max_rhat_ll = max(max_rhat_ll), .groups = "drop")
# reversion-only does not involve theta_D, so it serves every prior scale of theta_D
reversion <- filter(scen, dual == "reversion-only", !concave)
scen <- bind_rows(filter(scen, dual != "reversion-only" | concave),
                  map_dfr(unique(scen$theta_scale), ~ mutate(reversion, theta_scale = .x)))
ev <- scen %>% filter(!concave) %>% group_by(data, theta_scale) %>%
  filter(any(dual == "free")) %>%
  mutate(log_bf = log_ml_mean - log_ml_mean[dual == "free"],
         se_bf = sqrt(se^2 + se[dual == "free"]^2) * (dual != "free")) %>%
  group_by(data, theta_scale) %>%
  mutate(prob = if_else(dual == "churcher", NA_real_,
                        exp(log_ml_mean - max(log_ml_mean[dual != "churcher"])) /
                          sum(exp(log_ml_mean[dual != "churcher"] - max(log_ml_mean[dual != "churcher"]))))) %>%
  ungroup() %>% arrange(data, theta_scale, desc(log_ml_mean))
conc <- scen %>% filter(concave) %>%
  left_join(scen %>% filter(!concave, dual == "free", theta_scale == 1.5) %>% select(data, free = log_ml_mean, se_free = se),
            by = "data") %>%
  transmute(data, comparison = "power gamma <= 1 vs linear (free)", log_bf = log_ml_mean - free,
            se_bf = sqrt(se^2 + se_free^2))
options(width = 200)
print(ev %>% mutate(across(where(is.double), ~ round(.x, 3))), n = 50)
print(conc)
write_csv(bind_rows(ev, conc), file.path(V4, "ml", "evidence.csv"))
labels <- c(free = "Both (free)", `reversion-only` = "No advantage when susceptible",
            `superiority-only` = "Advantage irrespective of resistance", churcher = "Churcher et al.'s chain")
cols <- c("#08519C", "#6BAED6", "#E6550D")
fig_data <- ev %>% filter(theta_scale == 1.5) %>% mutate(scenario = factor(labels[dual], levels = rev(labels)))
bf <- ggplot(fig_data, aes(log_bf, scenario)) +
  geom_vline(xintercept = 0, colour = grey(0.6), linewidth = 0.4) +
  geom_vline(xintercept = c(-log(10), log(10)), colour = grey(0.8), linetype = "22", linewidth = 0.4) +
  geom_errorbar(aes(xmin = log_bf - 2 * se_bf, xmax = log_bf + 2 * se_bf), orientation = "y", width = 0.2,
                colour = "#08519C") +
  geom_point(size = 2.6, colour = "#08519C") +
  facet_wrap(~ data) +
  labs(x = "Log Bayes factor against the free model", y = NULL) +
  theme_classic(base_size = 11) +
  theme(strip.background = element_blank(), strip.text = element_text(face = "bold", size = 11))
# weights of the three mechanistic scenarios, by data set and prior scale of theta_D
w_data <- ev %>% filter(dual != "churcher") %>%
  mutate(setting = factor(paste0(data, ", prior scale ", theta_scale)),
         scenario = factor(labels[dual], levels = labels[1:3]))
w_data$setting <- factor(w_data$setting, levels = rev(sort(levels(w_data$setting))))
wt <- ggplot(w_data, aes(prob, setting, fill = scenario)) +
  geom_col(width = 0.6, position = position_stack(reverse = TRUE)) +
  scale_fill_manual(values = setNames(cols, labels[1:3]), name = NULL) +
  scale_x_continuous(labels = scales::percent, expand = c(0, 0)) +
  labs(x = "Posterior probability (equal prior odds)", y = NULL) +
  theme_classic(base_size = 11) + theme(legend.position = "bottom") + guides(fill = guide_legend(nrow = 2))
dir.create(file.path(V4, "figures"), showWarnings = FALSE)
ggsave(file.path(V4, "figures", "evidence.png"), bf / wt + plot_layout(heights = c(1.1, 1)), width = 9, height = 6.6,
       dpi = 220, bg = "white")
