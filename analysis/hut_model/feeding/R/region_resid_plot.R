# Residuals by net type and region: feeding and 72 h mortality, arm z at the fitted-trial and new-trial levels,
# new nets; and within-trial feeding contrasts against pyrethroid-only by region
#   Rscript region_resid_plot.R <fit>   writes figures/resid_region_<fit>.png (copied from the scratch version, parameterised by fit)
suppressMessages({library(tidyverse); library(patchwork)})
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
SV <- file.path(HUT, "share_v1"); FD <- file.path(HUT, "feeding")
source(file.path(SV, "fit_data.R")); fit <- commandArgs(TRUE)[1]; fd <- fit_data(fit)
trials <- read_csv(file.path(fd$dir, "trials.csv"), show_col_types = FALSE) %>% select(trial, site)
arms <- read_csv(file.path(fd$dir, "arms.csv"), show_col_types = FALSE) %>% select(arm = arm_id, trial, age_years)
z <- function(p) qnorm(pmin(pmax(p, 0.0005), 0.9995))
region <- function(site) if_else(str_detect(site, "_(Tanzania|Uganda|Ethopia|Ethiopia|Kenya)$"), "East", "West and Central")
types <- c("Untreated", "Pyrethroid-only", "PBO", "Dual-AI")
fe <- read_csv(file.path(FEED_OUT, "results", paste0("pit_beh_", fit, ".csv")), show_col_types = FALSE) %>% filter(quantity == "Blood-fed", age == 0) %>%
  left_join(trials, by = "trial") %>% pivot_longer(c(pit_fit, pit_new), names_to = "level", values_to = "pit") %>%
  transmute(outcome = "Blood-fed", level = if_else(level == "pit_fit", "Fitted trial", "New trial"), type, region = region(site), z = z(pit))
mo <- read_csv(file.path(SV_OUT, "results", paste0("pit_", fit, ".csv")), show_col_types = FALSE) %>% filter(quantity == "72 h deaths") %>%
  left_join(arms, by = "arm") %>% filter(age_years == 0) %>% left_join(trials, by = "trial") %>%
  transmute(outcome = "72 h deaths", level, type, region = region(site), z = z(pit))
x <- bind_rows(fe, mo) %>% mutate(type = factor(type, types), outcome = factor(outcome, c("Blood-fed", "72 h deaths")))
s <- x %>% group_by(outcome, level, type, region) %>% summarise(n = n(), m = mean(z), se = sd(z) / sqrt(n()), .groups = "drop")
cols <- c(East = "#5B8DB8", `West and Central` = "#C0703A")
pd <- position_dodge(width = 0.6)
p1 <- ggplot(x, aes(type, z, colour = region)) +
  geom_hline(yintercept = 0, colour = grey(0.6), linewidth = 0.3) +
  geom_point(position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.6), size = 0.6, alpha = 0.35) +
  geom_pointrange(data = s, aes(y = m, ymin = m - 1.96 * se, ymax = m + 1.96 * se), position = pd, size = 0.3, linewidth = 0.6) +
  geom_text(data = s, aes(y = -3.3, label = n), position = pd, size = 2.3, show.legend = FALSE) +
  facet_grid(outcome ~ level) + scale_colour_manual(values = cols, name = NULL) + coord_cartesian(ylim = c(-3.4, 3.4)) +
  labs(x = NULL, y = "Residual z (below 0: observed below predicted)") +
  theme_minimal(base_size = 9) + theme(legend.position = "top", panel.grid.minor = element_blank())
# within-trial feeding contrasts vs pyrethroid-only (fitted level, log odds observed minus predicted)
f2 <- read_csv(file.path(FEED_OUT, "results", paste0("pit_beh_", fit, ".csv")), show_col_types = FALSE) %>% filter(quantity == "Blood-fed", age == 0) %>% left_join(trials, by = "trial") %>%
  group_by(trial, site, type) %>% summarise(lo = qlogis((sum(y) + 0.5) / (sum(n) + 1)), lp = qlogis(weighted.mean(pred_fit, n)), .groups = "drop")
c2 <- f2 %>% filter(type != "Untreated") %>% group_by(trial) %>% filter(any(type == "Pyrethroid-only")) %>%
  mutate(d = (lo - lo[type == "Pyrethroid-only"]) - (lp - lp[type == "Pyrethroid-only"])) %>% ungroup() %>%
  filter(type != "Pyrethroid-only") %>% mutate(region = region(site), type = paste(type, "minus pyrethroid-only"))
s2 <- c2 %>% group_by(type, region) %>% summarise(n = n(), m = mean(d), se = sd(d) / sqrt(n()), .groups = "drop")
p2 <- ggplot(c2, aes(type, d, colour = region)) + geom_hline(yintercept = 0, colour = grey(0.6), linewidth = 0.3) +
  geom_point(position = position_jitterdodge(jitter.width = 0.12, dodge.width = 0.6), size = 0.8, alpha = 0.5) +
  geom_pointrange(data = s2, aes(y = m, ymin = m - 1.96 * se, ymax = m + 1.96 * se), position = pd, size = 0.3, linewidth = 0.6) +
  geom_text(data = s2, aes(y = -2.4, label = paste(n, "trials")), position = pd, size = 2.3, show.legend = FALSE) +
  scale_colour_manual(values = cols, guide = "none") + coord_cartesian(ylim = c(-2.5, 2)) +
  labs(x = NULL, y = "Within-trial feeding contrast,\nobserved minus predicted (log odds)") + theme_minimal(base_size = 9) + theme(panel.grid.minor = element_blank())
out <- file.path(FEED_OUT, "figures", paste0("resid_region_", fit, ".png"))
ggsave(out, p1 / p2 + plot_layout(heights = c(2.2, 1)), width = 7.5, height = 8, dpi = 220, bg = "white"); cat(out, "\n")
print(as.data.frame(s), digits = 2); print(as.data.frame(s2), digits = 2)
