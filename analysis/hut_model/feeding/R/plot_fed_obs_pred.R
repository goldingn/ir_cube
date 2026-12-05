# Predicted vs observed blood-fed proportion by arm (fitted trial: posterior median of P(fed) with the arm's own trial
# and block effects; results/pit_beh_<fit>.csv), coloured by net type (repo net colours; untreated grey). Point area by
# number collected. No title (caption in the report).
#   Rscript plot_fed_obs_pred.R <fit>    writes figures/fed_obs_pred_<fit>.png
suppressMessages(library(tidyverse))
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
FD <- file.path(HUT, "feeding")
fit <- commandArgs(TRUE)[1]
x <- read_csv(file.path(FEED_OUT, "results", paste0("pit_beh_", fit, ".csv")), show_col_types = FALSE) %>%
  filter(quantity == "Blood-fed") %>%
  mutate(obs = y / n, type = factor(type, c("No net", "Untreated", "Pyrethroid-only", "PBO", "Dual-AI")))
cols <- c(`No net` = "black", Untreated = "grey55", `Pyrethroid-only` = "#56B1F7", PBO = "#8279BE", `Dual-AI` = "#AE017E")
g <- ggplot(x, aes(pred_fit, obs, colour = type)) +
  geom_abline(slope = 1, intercept = 0, colour = grey(0.6), linetype = "22") +
  geom_point(aes(size = n), alpha = 0.7) +
  scale_colour_manual(values = cols, name = NULL, drop = TRUE) + scale_size_area(max_size = 4, name = "Collected") +
  scale_x_continuous(labels = scales::percent, limits = c(0, 1), name = "Predicted blood-fed") +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1), name = "Observed blood-fed") +
  coord_equal() + theme_classic(base_size = 10)
ggsave(file.path(FEED_OUT, "figures", paste0("fed_obs_pred_", fit, ".png")), g, width = 6, height = 4.8, dpi = 220, bg = "white")
cat("correlation obs vs pred:", round(cor(x$obs, x$pred_fit), 3), "\n")
print(x %>% group_by(type) %>% summarise(n = n(), mean_obs = mean(obs), mean_pred = mean(pred_fit), .groups = "drop"))
