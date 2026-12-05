# New-trial mortality residuals of unused treated nets in East African huts (Ifakara huts included, as in the model),
# one column per trial site, to see whether the overprediction in these huts comes from a few sites or from many.
# Mortality: 72 h deaths, or 24 h deaths of 24 h-only arms. Colour: era of the trial; shape: net type.
#   Rscript analysis/hut_model/feeding/R/resid_by_site.R <fit> [<fit> ...]   writes FEED_OUT/figures/resid_site_east_huts.png
suppressMessages({library(tidyverse)})
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
source(file.path(HUT, "share_v1", "fit_data.R"))
fits <- commandArgs(TRUE)
z <- function(p) qnorm(pmin(pmax(p, 0.0005), 0.9995))
d <- map_dfr(fits, function(fit) {
  fd <- fit_data(fit)
  arms <- read_csv(file.path(fd$dir, "arms.csv"), show_col_types = FALSE) %>% select(arm = arm_id, trial, age_years)
  trials <- read_csv(file.path(fd$dir, "trials.csv"), show_col_types = FALSE) %>% select(trial, site, year)
  read_csv(file.path(SV_OUT, "results", paste0("pit_", fit, ".csv")), show_col_types = FALSE) %>%
    filter(level == "New trial", quantity %in% c("72 h deaths", "24 h deaths (24 h-only arms)"), type != "Untreated") %>%
    left_join(arms, by = "arm") %>% filter(age_years == 0) %>% left_join(trials, by = "trial") %>%
    left_join(fd$hut, by = "trial") %>% filter(hut_design %in% c("East African", "Ifakara")) %>%
    transmute(fit, site = str_replace(site, "_", ", "), era = if_else(year < 2015, "Before 2015", "2015 on"), type, z = z(pit))
})
site_order <- d %>% group_by(site) %>% summarise(m = mean(z)) %>% arrange(m) %>% pull(site)
d <- d %>% mutate(site = factor(site, site_order), era = factor(era, c("Before 2015", "2015 on")),
                  type = factor(type, c("Pyrethroid-only", "PBO", "Dual-AI")))
s <- d %>% group_by(fit, site) %>% summarise(n = n(), m = mean(z), se = sd(z) / sqrt(n()), .groups = "drop")
g <- ggplot(d, aes(site, z)) + geom_hline(yintercept = 0, colour = grey(0.6), linewidth = 0.3) +
  geom_pointrange(data = s, aes(y = m, ymin = m - 1.96 * se, ymax = m + 1.96 * se), colour = grey(0.35), size = 0.25, linewidth = 0.5) +
  geom_point(aes(colour = era, shape = type), position = position_jitter(width = 0.15, height = 0, seed = 1), size = 1.8, alpha = 0.8) +
  geom_text(data = s, aes(y = -3.3, label = n), size = 2.4, colour = grey(0.35)) +
  facet_wrap(~ fit, ncol = 1) + scale_colour_manual(values = c(`Before 2015` = "#C0703A", `2015 on` = "#5B8DB8"), name = NULL) +
  scale_shape_manual(values = c(`Pyrethroid-only` = 16, PBO = 17, `Dual-AI` = 15), name = NULL) + coord_cartesian(ylim = c(-3.4, 3.4)) +
  labs(x = NULL, y = "New-trial mortality residual z (below 0: observed below predicted)") +
  theme_minimal(base_size = 9) + theme(legend.position = "top", panel.grid.minor = element_blank(), axis.text.x = element_text(angle = 30, hjust = 1))
ggsave(file.path(FEED_OUT, "figures", "resid_site_east_huts.png"), g, width = 8, height = 2.9 * length(fits) + 1, dpi = 200, bg = "white")
print(as.data.frame(s %>% mutate(across(c(m, se), ~ round(.x, 2)))))
