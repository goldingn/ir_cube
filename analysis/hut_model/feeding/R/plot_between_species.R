# Between-net contrasts (check_panel.R: log ratio of two arms' insecticide hazards, each over its own experiment's
# untreated arm) at the sites of one dominant species, trial by trial (#75, 6 Dec 2026): observed (point) against the
# new-trial predictive median and 95% interval (bar), by outcome (rows) and pair (columns); trials labelled by site and
# year, ordered by year. Positive: the first net's insecticide hazard is the larger.
#   Rscript analysis/hut_model/feeding/R/plot_between_species.R <fit> [species, default funestus_group]   writes FEED_OUT/figures/between_<species>_<fit>.png
suppressMessages(library(tidyverse))
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R")); source(file.path(HUT, "share_v1", "fit_data.R"))
args <- commandArgs(TRUE); fit <- args[1]; spp <- if (length(args) > 1) args[2] else "funestus_group"; tag <- str_remove(fit, "f3a_splPDENL_v7_")
fd <- fit_data(fit); arms <- read_csv(file.path(fd$dir, "arms.csv"), show_col_types = FALSE)
trials <- read_csv(file.path(fd$dir, "trials.csv"), show_col_types = FALSE) %>% select(trial, site, year)
u <- read_csv(file.path(FEED_OUT, "results", paste0("check_panel_units_", fit, ".csv")), show_col_types = FALSE) %>%
  filter(family == "Between nets", species == spp) %>% left_join(trials, by = "trial") %>%
  mutate(lab = paste0(str_replace(site, "_", ", "), " ", year, " (", trial, ")"), z = qnorm(pmin(pmax(pit, 5e-4), 1 - 5e-4)),
         pairlab = paste(arms$product[a1], "/", arms$product[a2]), outcome = factor(outcome, c("Mortality", "Feeding", "Entering")))
u <- u %>% mutate(lab = factor(lab, unique(lab[order(year)])))
g <- ggplot(u, aes(y = lab)) + geom_vline(xintercept = 0, colour = grey(0.6), linewidth = 0.3) +
  geom_errorbarh(aes(xmin = pred_lo, xmax = pred_hi), height = 0, colour = grey(0.55), linewidth = 0.6, position = position_dodge2(width = 0.6)) +
  geom_point(aes(x = pred), shape = 124, size = 3, colour = grey(0.35)) +
  geom_point(aes(x = y, colour = z), size = 2) +
  scale_colour_gradient2(low = "#3E6E9E", mid = grey(0.75), high = "#C03A2B", midpoint = 0, limits = c(-2.5, 2.5), oob = scales::squish, name = "z") +
  facet_grid(type ~ outcome, scales = "free_y", space = "free_y") +
  labs(x = "Log ratio of insecticide hazards (first / second net); bar: predictive 95%, tick: median", y = NULL,
       title = sprintf("%s: between-net contrasts at %s sites", tag, spp)) +
  theme_minimal(base_size = 8) + theme(panel.grid.minor = element_blank(), strip.text.y = element_text(angle = 0))
ggsave(file.path(FEED_OUT, "figures", paste0("between_", spp, "_", tag, ".png")), g, width = 11, height = 2 + 0.25 * nrow(distinct(u, lab, type)), dpi = 200, bg = "white")
options(width = 220)
print(u %>% transmute(site, year, trial, type, outcome, pair = pairlab, obs = round(y, 2), pred = round(pred, 2), lo = round(pred_lo, 2), hi = round(pred_hi, 2), z = round(z, 2)) %>%
        arrange(outcome, year, trial) %>% as.data.frame())
