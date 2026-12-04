# share_v1: pyrethroid-only new-trial PIT residuals by time points reported: 24 h deaths of 24 h-only arms; for arms
# reporting both, 24 h deaths given 72 h and 72 h deaths (the pair joined by a line); 72 h deaths of 72 h-only arms.
# Style of pit_covariates.R: dashed lines and red circles outside the central 95%, mean +- 1.96 se, KS tests tinted
# (orange p < 0.05, red below the min-p threshold for familywise error 0.05 over the figure's tests).
# RAW24=1: for arms reporting both, raw 24 h deaths (results/pit24_<fit>.csv) instead of 24 h deaths given 72 h.
# BYK=1: one row per tercile of k (posterior mean, terciles over the plotted arms); tests per row and column.
#   Rscript pit_pairs.R <fit>      writes figures/pit_pairs_<fit>.png (BYK=1: pit_pairs_k_<fit>.png)
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
suppressMessages(library(tidyverse))
SV <- file.path(HUT, "share_v1")
source(file.path(SV, "resid_tests.R"))
fit <- commandArgs(TRUE)[1]
BYK <- Sys.getenv("BYK") == "1"
RAW24 <- Sys.getenv("RAW24") == "1"
sd <- readRDS(file.path(SV_OUT, "runpod/data", paste0(fit, ".rds")))
kf <- colMeans(readRDS(file.path(SV_OUT, "fits", paste0(fit, ".rds")))$draws$k)
arm_ids <- read_csv(file.path(SV, "../joint_v4/data_v6/arms.csv"), show_col_types = FALSE)$arm_id
x <- read_csv(file.path(SV_OUT, "results", paste0("pit_", fit, ".csv")), show_col_types = FALSE) %>%
  filter(!(RAW24 & quantity == "24 h deaths given 72 h")) %>%
  bind_rows(if (RAW24) read_csv(file.path(SV_OUT, "results", paste0("pit24_", fit, ".csv")), show_col_types = FALSE)) %>%
  filter(level == "New trial", type == "Pyrethroid-only") %>%
  group_by(arm) %>% mutate(both = n() == 2) %>% ungroup() %>%
  mutate(g = case_when(quantity == "24 h deaths (24 h-only arms)" ~ "24 h only",
                       quantity == "24 h deaths given 72 h" ~ "24 h given 72 h\n(24 + 72 h arms)",
                       quantity == "24 h deaths (24 + 72 h arms)" ~ "24 h\n(24 + 72 h arms)",
                       both ~ "72 h\n(24 + 72 h arms)", TRUE ~ "72 h only"),
         g = factor(g, c("24 h only", if (RAW24) "24 h\n(24 + 72 h arms)" else "24 h given 72 h\n(24 + 72 h arms)", "72 h\n(24 + 72 h arms)", "72 h only")),
         z = qnorm(pmin(pmax(pit, 0.0005), 0.9995)), out = pit < 0.025 | pit > 0.975, r = row_number(),
         k = kf[sd$lat_a[match(arm, arm_ids)]])
kq <- quantile(distinct(x, arm, k)$k, c(1, 2) / 3)
x <- x %>% mutate(kt = if (BYK) cut(k, c(-Inf, kq, Inf), labels = sprintf("k tercile %d: %s", 1:3,
                                     c(sprintf("k < %.2f", kq[1]), sprintf("%.2f to %.2f", kq[1], kq[2]), sprintf("k > %.2f", kq[2])))) else "All")
set.seed(1)
off <- tibble(arm = unique(x$arm), dx = runif(length(unique(x$arm)), -0.15, 0.15))
x <- x %>% left_join(off, by = "arm") %>% mutate(xp = as.integer(g) + dx)
tests <- x %>% group_by(kt, g) %>% summarise(idx = list(r), .groups = "drop") %>% test_groups(x$pit)
thr <- attr(tests, "threshold")
s <- x %>% group_by(kt, g) %>% summarise(m = mean(z), se = sd(z) / sqrt(n()), .groups = "drop")
p <- ggplot(x, aes(xp, z)) +
  geom_tile(data = filter(tests, fail != "Passes") %>% mutate(tint = I(fail_fill[as.character(fail)])),
            aes(as.integer(g), 0, fill = tint), height = 6.8, width = 0.9, alpha = 0.6, inherit.aes = FALSE) +
  geom_hline(yintercept = 0, colour = grey(0.5)) + geom_hline(yintercept = c(-1.96, 1.96), colour = grey(0.75), linetype = "22") +
  geom_line(data = filter(x, both), aes(group = arm), colour = grey(0.7), linewidth = 0.3) +
  geom_point(aes(colour = quantity), size = 1.1, alpha = 0.8) +
  geom_point(data = filter(x, out), shape = 21, size = 3, colour = "red", fill = NA, stroke = 0.5) +
  geom_pointrange(data = s, aes(as.integer(g), m, ymin = m - 1.96 * se, ymax = m + 1.96 * se), colour = "black",
                  size = 0.25, linewidth = 0.5, inherit.aes = FALSE) +
  scale_colour_manual(values = c(`72 h deaths` = "#31A354", `24 h deaths given 72 h` = "#E6550D",
                                 `24 h deaths (24 h-only arms)` = "#3182BD", `24 h deaths (24 + 72 h arms)` = "#6BAED6"), guide = "none") +
  geom_text(data = tests, aes(as.integer(g), 3.2, label = sprintf("n = %d, p = %s", n, fmt_p(p))), size = 2.6, inherit.aes = FALSE) +
  facet_wrap(~ kt, ncol = 1) +
  scale_x_continuous(breaks = seq_along(levels(x$g)), labels = levels(x$g), name = NULL) +
  coord_cartesian(ylim = c(-3.4, 3.4)) + labs(y = "PIT residual (z)", title = "Pyrethroid-only",
                                              caption = sprintf("Red tint: p < %s (min-p, familywise 0.05 over %d tests)", fmt_p(thr), nrow(tests))) +
  theme_classic(base_size = 9) + theme(plot.title = element_text(face = "bold"), strip.background = element_blank(),
                                       strip.text = element_text(face = "bold", hjust = 0))
ggsave(file.path(SV_OUT, "figures", paste0(if (BYK) "pit_pairs_k_" else "pit_pairs_", if (RAW24) "raw24_" else "", fit, ".png")), p, width = 6.5,
       height = if (BYK) 10 else 4.2, dpi = 250, bg = "white")
print(tests %>% select(kt, g, n, p, fail), n = 20); cat("threshold", signif(thr, 3), "\n")
