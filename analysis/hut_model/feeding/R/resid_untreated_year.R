# Untreated-net mortality residuals against trial year, by hut design, coloured by the time points the arm reports:
# the residual evidence for an era effect on the background hazard of death.
#   Rscript analysis/hut_model/feeding/R/resid_untreated_year.R <fit> [<fit> ...]   writes FEED_OUT/figures/resid_untreated_year.png
suppressMessages({library(tidyverse)})
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
source(file.path(HUT, "share_v1", "fit_data.R"))
fits <- commandArgs(TRUE)
z <- function(p) qnorm(pmin(pmax(p, 0.0005), 0.9995))
d <- map_dfr(fits, function(fit) {
  fd <- fit_data(fit)
  arms <- read_csv(file.path(fd$dir, "arms.csv"), show_col_types = FALSE) %>%
    transmute(arm = arm_id, trial, reported = case_when(!is.na(d24) & !is.na(d72) ~ "24 and 72 h", !is.na(d72) ~ "72 h only", TRUE ~ "24 h only"))
  trials <- read_csv(file.path(fd$dir, "trials.csv"), show_col_types = FALSE) %>% select(trial, year)
  read_csv(file.path(SV_OUT, "results", paste0("pit_", fit, ".csv")), show_col_types = FALSE) %>%
    filter(type == "Untreated", quantity %in% c("72 h deaths", "24 h deaths (24 h-only arms)")) %>%
    left_join(arms, by = "arm") %>% left_join(trials, by = "trial") %>% left_join(fd$hut, by = "trial") %>%
    mutate(hut = if_else(hut_design %in% c("East African", "Ifakara"), "East African huts", "West African huts"), fit, z = z(pit))
})
s <- d %>% mutate(era = if_else(year < 2015, 2008, 2019)) %>% group_by(fit, level, hut, era) %>%
  summarise(n = n(), m = mean(z), se = sd(z) / sqrt(n()), .groups = "drop")
g <- ggplot(d, aes(year, z)) + geom_hline(yintercept = 0, colour = grey(0.6), linewidth = 0.3) + geom_vline(xintercept = 2014.5, colour = grey(0.75), linetype = 3) +
  geom_point(aes(colour = reported), position = position_jitter(width = 0.2, height = 0, seed = 1), size = 1.3, alpha = 0.75) +
  geom_pointrange(data = s, aes(x = era, y = m, ymin = m - 1.96 * se, ymax = m + 1.96 * se), colour = grey(0.2), size = 0.3, linewidth = 0.6) +
  geom_text(data = s, aes(x = era, y = -3.3, label = paste0("n", n)), size = 2.4, colour = grey(0.3)) +
  facet_grid(paste(fit, level, sep = "\n") ~ hut) +
  scale_colour_manual(values = c(`24 h only` = "#6A93BA", `24 and 72 h` = "#C0703A", `72 h only` = "#86AE6E"), name = NULL) +
  coord_cartesian(ylim = c(-3.4, 3.4)) + labs(x = "Trial year", y = "Untreated-net mortality residual z (below 0: observed below predicted)") +
  theme_minimal(base_size = 9) + theme(legend.position = "top", panel.grid.minor = element_blank())
ggsave(file.path(FEED_OUT, "figures", "resid_untreated_year.png"), g, width = 8, height = 2.3 * 2 * length(fits) + 0.8, dpi = 200, bg = "white")
