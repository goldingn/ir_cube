# share_v1: residuals of the 24 h share (24 h deaths given 72 h deaths, arms reporting both) by net type, fitted-trial
# and new-trial levels (pit_hist.R). Tests (resid_tests.R) per type and level: tint orange p < 0.05, red below the min-p
# threshold (familywise 0.05 over the figure). Red circles: outside the central 95%. Black: mean and 95% interval.
#   Rscript pit_share_type.R <fit>      writes figures/pit_share_type_<fit>.png
suppressMessages({library(tidyverse)})
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
SV <- file.path(HUT, "share_v1")
source(file.path(SV, "resid_tests.R"))
fit <- commandArgs(TRUE)[1]
tl <- c("Untreated", "Pyrethroid-only", "PBO", "Dual-AI")
x <- read_csv(file.path(SV_OUT, "results", paste0("pit_", fit, ".csv")), show_col_types = FALSE) %>%
  filter(quantity == "24 h deaths given 72 h") %>%
  mutate(type = factor(type, tl), lev = factor(level, c("Fitted trial", "New trial")), z = qnorm(pmin(pmax(pit, 0.0005), 0.9995)),
         out = pit < 0.025 | pit > 0.975, r = row_number(), xc = as.integer(type) + if_else(lev == "New trial", 0.2, -0.2))
set.seed(1); x <- x %>% group_by(arm) %>% mutate(dx = runif(1, -0.07, 0.07)) %>% ungroup() %>% mutate(xp = xc + dx)
tests <- x %>% group_by(type, lev) %>% summarise(idx = list(r), xc = first(xc), .groups = "drop") %>% test_groups(x$pit)
thr <- attr(tests, "threshold")
s <- x %>% group_by(type, lev, xc) %>% summarise(m = mean(z), se = sd(z) / sqrt(n()), .groups = "drop")
p <- ggplot(x, aes(xp, z)) +
  geom_tile(data = filter(tests, fail != "Passes") %>% mutate(tint = I(fail_fill[as.character(fail)])), aes(xc, 0, fill = tint),
            width = 0.36, height = 6.8, alpha = 0.6, inherit.aes = FALSE) +
  geom_text(data = tests, aes(xc, 3.25, label = sprintf("%d\n%s", n, fmt_p(p))), size = 2.2, lineheight = 0.85, inherit.aes = FALSE) +
  geom_hline(yintercept = 0, colour = grey(0.5)) + geom_hline(yintercept = c(-1.96, 1.96), colour = grey(0.75), linetype = "22") +
  geom_line(aes(group = arm), colour = grey(0.8), linewidth = 0.25) +
  geom_point(aes(colour = lev), size = 1, alpha = 0.8) +
  geom_point(data = filter(x, out), shape = 21, size = 2.6, colour = "red", fill = NA, stroke = 0.5) +
  geom_pointrange(data = s, aes(xc, m, ymin = m - 1.96 * se, ymax = m + 1.96 * se), colour = "black", size = 0.25,
                  linewidth = 0.4, inherit.aes = FALSE) +
  scale_colour_manual(values = c(`Fitted trial` = "#756BB1", `New trial` = "#E6550D"), name = NULL) +
  scale_x_continuous(breaks = seq_along(tl), labels = tl, name = NULL) + coord_cartesian(ylim = c(-3.4, 3.4)) +
  labs(y = "PIT residual (z)", title = "24 h share residuals by net type",
       caption = sprintf("Residuals of 24 h deaths given 72 h deaths (arms reporting both). Above each column: residuals, KS p. Tint: orange p < 0.05, red p < %s (min-p, familywise 0.05 over %d tests).",
                         fmt_p(thr), nrow(tests))) +
  theme_classic(base_size = 9) + theme(legend.position = "bottom", plot.title = element_text(face = "bold"))
ggsave(file.path(SV_OUT, "figures", paste0("pit_share_type_", fit, ".png")), p, width = 7, height = 4.5, dpi = 220, bg = "white")
print(tests %>% select(type, lev, n, p, fail) %>% mutate(p = signif(p, 2))); print(s %>% mutate(across(c(m, se), ~ round(., 2))))
