# share_v1: new-trial PIT residuals z = Phi^-1(PIT) (pit_hist.R) against trial year, pyrethroid-only, PBO (by region) and dual-AI arms (72 h
# deaths, or 24 h deaths of 24 h-only arms), points coloured by: deltamethrin or not; PermaNet or not; Nash et al.
# database or not. Lines: loess of each group (span 1).    Rscript pit_year.R f3a_spl   writes figures/pit_year_<fit>.png
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
suppressMessages(library(tidyverse))
D <- HUT; SV <- file.path(D, "share_v1")
fit <- commandArgs(TRUE)[1]
arms <- read_csv(file.path(D, "joint_v4/data_v6/arms.csv"), show_col_types = FALSE)
trials <- read_csv(file.path(D, "joint_v4/data_v6/trials.csv"), show_col_types = FALSE)
x <- read_csv(file.path(SV_OUT, "results", paste0("pit_", fit, ".csv")), show_col_types = FALSE) %>%
  filter(level == "New trial", type %in% c("Pyrethroid-only", "PBO", "Dual-AI"), quantity != "24 h deaths given 72 h") %>%
  left_join(arms %>% select(arm = arm_id, trial, product, pyrethroid), by = "arm") %>%
  left_join(trials %>% select(trial, site, year), by = "trial") %>%
  mutate(z = qnorm(pmin(pmax(pit, 0.0005), 0.9995)), type = if_else(type == "PBO", if_else(str_detect(site, "_(Tanzania|Uganda|Ethopia|Ethiopia|Kenya)$"), "PBO, East", "PBO, West and Central"), type),
         type = factor(type, c("Pyrethroid-only", "PBO, West and Central", "PBO, East", "Dual-AI")),
         Deltamethrin = if_else(pyrethroid == "deltamethrin", "Yes", "No"),
         PermaNet = if_else(str_detect(product, "PermaNet"), "Yes", "No"),
         `Nash et al. database` = if_else(str_detect(trial, "^Nash"), "Yes", "No"))
long <- x %>% pivot_longer(c(Deltamethrin, PermaNet, `Nash et al. database`), names_to = "variable", values_to = "group") %>%
  mutate(variable = factor(variable, c("Deltamethrin", "PermaNet", "Nash et al. database")))
print(long %>% count(type, variable, group))
g <- ggplot(long, aes(year, z, colour = group)) +
  geom_hline(yintercept = 0, colour = grey(0.5)) +
  geom_hline(yintercept = c(-1.64, 1.64), colour = grey(0.8), linetype = "22") +
  geom_point(size = 1.1, alpha = 0.75) +
  geom_smooth(data = long %>% group_by(type, variable, group) %>% filter(n() >= 6, n_distinct(year) >= 4),
              method = "loess", span = 1, se = FALSE, linewidth = 0.7, formula = y ~ x) +
  facet_grid(type ~ variable) +
  scale_colour_manual(values = c(Yes = "#D7301F", No = grey(0.55)), name = NULL) +
  coord_cartesian(ylim = c(-3.3, 3.3)) + labs(x = "Trial year", y = "PIT residual (z)") +
  theme_classic(base_size = 9) + theme(strip.background = element_blank(), strip.text = element_text(face = "bold"),
                                       legend.position = "top")
ggsave(file.path(SV_OUT, "figures", paste0("pit_year_", fit, ".png")), g, width = 9, height = 9, dpi = 220, bg = "white")
