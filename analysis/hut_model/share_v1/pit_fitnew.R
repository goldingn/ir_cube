# share_v1: fitted-trial against new-trial PIT residuals (pit_hist.R) of the same residuals, joined by a line, for
# pyrethroid-only arms: one panel per pyrethroid, the three quantities within it (72 h deaths; 24 h deaths given 72 h;
# 24 h deaths of 24 h-only arms), each with its fitted-trial (left) and new-trial (right) column. Fitted trial: the arm's
# own fitted trial effects; new trial: trial effects redrawn. Tests (resid_tests.R) per column; tint orange p < 0.05,
# red below the min-p threshold for familywise error 0.05 over the figure. Red circles: outside the central 95%.
# ERA=<year>: rows split by trial year (before / from that year), tests per row (pit_fitnew_era<year>_<fit>.png).
#   Rscript pit_fitnew.R <fit>      writes figures/pit_fitnew_<fit>.png
suppressMessages({library(tidyverse)})
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
D <- HUT; SV <- file.path(D, "share_v1")
source(file.path(SV, "resid_tests.R"))
fit <- commandArgs(TRUE)[1]
ERA <- as.numeric(Sys.getenv("ERA", "NA"))
source(file.path(HUT, "share_v1/fit_data.R")); fd <- fit_data(fit)
trials <- read_csv(file.path(fd$dir, "trials.csv"), show_col_types = FALSE)
arms <- read_csv(file.path(fd$dir, "arms.csv"), show_col_types = FALSE)
qs <- c("72 h deaths", "24 h deaths given 72 h", "24 h deaths (24 h-only arms)")
ql <- c("72 h", "24 h given 72 h", "24 h\n(24 h-only arms)")
x <- read_csv(file.path(SV_OUT, "results", paste0("pit_", fit, ".csv")), show_col_types = FALSE) %>%
  filter(type == "Pyrethroid-only") %>%
  left_join(arms %>% select(arm = arm_id, trial, pyrethroid), by = "arm") %>%
  left_join(trials %>% select(trial, year), by = "trial") %>%
  mutate(era = if (is.na(ERA)) "All trials" else if_else(year < ERA, paste("Trials before", ERA), paste("Trials from", ERA))) %>%
  mutate(q = factor(ql[match(quantity, qs)], ql), lev = factor(level, c("Fitted trial", "New trial")),
         z = qnorm(pmin(pmax(pit, 0.0005), 0.9995)), out = pit < 0.025 | pit > 0.975, r = row_number(),
         xc = as.integer(q) + if_else(lev == "New trial", 0.2, -0.2))
set.seed(1); off <- distinct(x, arm, quantity) %>% mutate(dx = runif(n(), -0.07, 0.07))
x <- x %>% left_join(off, by = c("arm", "quantity")) %>% mutate(xp = xc + dx)
tests <- x %>% group_by(era, pyrethroid, q, lev) %>% summarise(idx = list(r), xc = first(xc), .groups = "drop") %>% test_groups(x$pit)
thr <- attr(tests, "threshold")
s <- x %>% group_by(era, pyrethroid, q, lev, xc) %>% summarise(m = mean(z), se = sd(z) / sqrt(n()), .groups = "drop")
p <- ggplot(x, aes(xp, z)) +
  geom_tile(data = filter(tests, fail != "Passes") %>% mutate(tint = I(fail_fill[as.character(fail)])), aes(xc, 0, fill = tint),
            width = 0.36, height = 6.8, alpha = 0.6, inherit.aes = FALSE) +
  geom_text(data = tests, aes(xc, 3.25, label = sprintf("%d\n%s", n, fmt_p(p))), size = 1.9, lineheight = 0.85, inherit.aes = FALSE) +
  geom_hline(yintercept = 0, colour = grey(0.5)) + geom_hline(yintercept = c(-1.96, 1.96), colour = grey(0.75), linetype = "22") +
  geom_line(aes(group = paste(arm, quantity)), colour = grey(0.72), linewidth = 0.25) +
  geom_point(aes(colour = lev), size = 0.9, alpha = 0.8) +
  geom_point(data = filter(x, out), shape = 21, size = 2.6, colour = "red", fill = NA, stroke = 0.5) +
  geom_pointrange(data = s, aes(xc, m, ymin = m - 1.96 * se, ymax = m + 1.96 * se), colour = "black", size = 0.2,
                  linewidth = 0.4, inherit.aes = FALSE) +
  facet_grid(era ~ pyrethroid) +
  scale_colour_manual(values = c(`Fitted trial` = "#756BB1", `New trial` = "#E6550D"), name = NULL) +
  scale_x_continuous(breaks = seq_along(ql), labels = ql, name = NULL) + coord_cartesian(ylim = c(-3.4, 3.4)) +
  labs(y = "PIT residual (z)", title = "Pyrethroid-only: fitted-trial and new-trial residuals",
       caption = sprintf("Above each column: residuals, KS p. Tint: orange p < 0.05, red p < %s (min-p, familywise 0.05 over %d tests).",
                         fmt_p(thr), nrow(tests))) +
  theme_classic(base_size = 9) + theme(strip.background = element_blank(), strip.text = element_text(face = "bold"),
                                       legend.position = "bottom", plot.title = element_text(face = "bold"))
ggsave(file.path(SV_OUT, "figures", paste0("pit_fitnew_", if (!is.na(ERA)) paste0("era", ERA, "_") else "", fit, ".png")), p, width = 11,
       height = if (is.na(ERA)) 4.8 else 8.5, dpi = 220, bg = "white")
print(tests %>% select(era, pyrethroid, q, lev, n, p, fail) %>% mutate(p = signif(p, 2)), n = 30); cat("threshold", signif(thr, 3), "\n")
