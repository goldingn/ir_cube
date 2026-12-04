# Deltamethrin share of single-AI pyrethroid nets recorded in DHS/MIS household surveys (ir_cube
# data/raw/nets_by_ingredients_20240625.csv, as R/calculate_ingredient_fractions.R): per survey, the nets whose active
# ingredient is unambiguously deltamethrin, permethrin or alpha-cypermethrin; share deltamethrin with a Jeffreys 95%
# interval treating nets as independent (no design effect, no spatial weighting). Smoother: quasibinomial GAM of the survey
# counts on year (mgcv, k = 5), 95% interval scaled by the between-survey overdispersion.     Rscript survey_deltamethrin.R
suppressMessages({library(tidyverse); library(mgcv)})
d <- read_csv("/home/nick/Dropbox/github/ir_cube/data/raw/nets_by_ingredients_20240625.csv", show_col_types = FALSE) %>%
  filter(active_ingredient %in% c("Deltamethrin", "Permethrin", "Alpha-cypermethrin")) %>%
  group_by(surveyname, country, year) %>%
  summarise(delta = sum(count[active_ingredient == "Deltamethrin"]), n = sum(count), .groups = "drop") %>%
  mutate(p = delta / n, lo = qbeta(0.025, delta + 0.5, n - delta + 0.5), hi = qbeta(0.975, delta + 0.5, n - delta + 0.5))
g <- gam(cbind(delta, n - delta) ~ s(year, k = 5), family = quasibinomial, data = d)
nd <- tibble(year = seq(min(d$year), max(d$year), by = 0.1))
pr <- predict(g, nd, se.fit = TRUE)
cat("dispersion", round(summary(g)$dispersion), "\n")
nd <- nd %>% mutate(m = plogis(pr$fit), lo = plogis(pr$fit - 1.96 * pr$se.fit), hi = plogis(pr$fit + 1.96 * pr$se.fit))
cat(nrow(d), "surveys,", n_distinct(d$country), "countries,", sum(d$n), "nets; by period:\n")
print(d %>% mutate(period = cut(year, c(1998, 2010, 2015, 2018, 2022))) %>% group_by(period) %>%
        summarise(surveys = n(), nets = sum(n), deltamethrin = round(sum(delta) / sum(n), 2)))
write_csv(d, "survey_deltamethrin.csv")
p <- ggplot(d, aes(year, p)) +
  geom_ribbon(data = nd, aes(year, ymin = lo, ymax = hi), inherit.aes = FALSE, fill = "#D7301F", alpha = 0.15) +
  geom_line(data = nd, aes(year, m), colour = "#D7301F", linewidth = 0.8) +
  geom_linerange(aes(ymin = lo, ymax = hi), colour = grey(0.6), linewidth = 0.3,
                 position = position_jitter(width = 0.25, height = 0, seed = 1)) +
  geom_point(aes(size = n), colour = grey(0.35), alpha = 0.7, position = position_jitter(width = 0.25, height = 0, seed = 1)) +
  scale_size_area(max_size = 4, name = "Nets in survey", breaks = c(1000, 5000, 20000)) +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1), expand = c(0, 0)) +
  labs(x = "Survey year", y = "Deltamethrin share of pyrethroid-only nets") +
  theme_classic(base_size = 10) + theme(legend.position = "right")
ggsave("figures/survey_deltamethrin.png", p, width = 7, height = 4, dpi = 220, bg = "white")
