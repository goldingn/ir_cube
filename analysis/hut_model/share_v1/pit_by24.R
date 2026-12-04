# share_v1: all pyrethroid-only new-trial PIT residuals (72 h deaths; 24 h deaths given 72 h; 24 h deaths of 24 h-only
# arms) against pyrethroid, trial year, bioassay mortality k, hut design and net age, coloured by whether the arm reports
# 24 h only; also product (products/product_key.csv). Categorical panels: the two reporting groups side by side within each level, each tested (KS of the PITs
# against uniform; tint orange p < 0.05, red below the min-p threshold for familywise error 0.05 over the figure's tests),
# with mean +- 1.96 se, and a horizontal bar at the mean over both groups of the level. Numeric panels: a loess smooth per reporting group. Red circles: outside the central 95%.
# CROSS=1: one panel, pyrethroid x region (East Africa: Tanzania, Uganda, Kenya, Ethiopia sites; West and Central Africa:
# the rest), same layout and tests (pit_by24_cross_<fit>.png).
#   Rscript pit_by24.R <fit>      writes figures/pit_by24_<fit>.png
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
suppressMessages({library(tidyverse); library(patchwork)})
D <- HUT; SV <- file.path(D, "share_v1")
source(file.path(SV, "resid_tests.R"))
fit <- commandArgs(TRUE)[1]
CROSS <- Sys.getenv("CROSS") == "1"
arms <- read_csv(file.path(D, "joint_v4/data_v6/arms.csv"), show_col_types = FALSE)
trials <- read_csv(file.path(D, "joint_v4/data_v6/trials.csv"), show_col_types = FALSE)
hut_tab <- read_csv(file.path(SV_OUT, "results/hut_design_trials.csv"), show_col_types = FALSE)
key <- read_csv(file.path(SV, "products/product_key.csv"), show_col_types = FALSE)
sd <- readRDS(file.path(SV_OUT, "runpod/data", paste0(fit, ".rds")))
kf <- colMeans(readRDS(file.path(SV_OUT, "fits", paste0(fit, ".rds")))$draws$k)
grp <- c("24 h + 72 h reported", "24 h only")
x <- read_csv(file.path(SV_OUT, "results", paste0("pit_", fit, ".csv")), show_col_types = FALSE) %>%
  filter(level == "New trial", type == "Pyrethroid-only") %>%
  left_join(arms %>% mutate(a = row_number()) %>% select(arm = arm_id, a, trial, pyrethroid, age_years), by = "arm") %>%
  left_join(trials %>% select(trial, site, year), by = "trial") %>%
  mutate(z = qnorm(pmin(pmax(pit, 0.0005), 0.9995)), out = pit < 0.025 | pit > 0.975, r = row_number(),
         k = kf[sd$lat_a[a]], hut = coalesce(hut_tab$hut_design[match(trial, hut_tab$trial)], "Not known"),
         product = key$product[match(arm, key$arm_id)],
         net_age = paste(age_years, if_else(age_years == 1, "year", "years")),
         rep = factor(if_else(sd$has72[a] == 0, grp[2], grp[1]), grp),
         region = if_else(str_detect(site, "_(Tanzania|Uganda|Ethopia|Ethiopia|Kenya)$"), "East Africa", "West and Central Africa"),
         cross = factor(paste(pyrethroid, region, sep = "\n")))
cats <- if (CROSS) c(cross = "Pyrethroid by region") else c(pyrethroid = "Pyrethroid", product = "Product", hut = "Hut design", net_age = "Net age")
tests <- map_dfr(names(cats), \(v) x %>% group_by(g = as.character(.data[[v]]), rep) %>% summarise(idx = list(r), .groups = "drop") %>%
                   mutate(aspect = v)) %>% test_groups(x$pit)
thr <- attr(tests, "threshold")
cols <- setNames(c("#3182BD", "#E6550D"), grp)
th <- theme_classic(base_size = 9) + theme(plot.title = element_text(face = "bold", size = 10), legend.position = "bottom")
band <- list(geom_hline(yintercept = 0, colour = grey(0.5)), geom_hline(yintercept = c(-1.96, 1.96), colour = grey(0.75), linetype = "22"))
common <- list(scale_colour_manual(values = cols, name = NULL), scale_alpha_manual(values = c(`FALSE` = 0, `TRUE` = 1), guide = "none"),
               coord_cartesian(ylim = c(-3.4, 3.4)), labs(y = "PIT residual (z)"), th)
dodge <- 0.22
cat_panel <- function(v) {
  xv <- x %>% mutate(g = factor(as.character(.data[[v]])), xp = as.integer(g) + if_else(rep == grp[2], dodge, -dodge))
  set.seed(1); xv$xj <- xv$xp + runif(nrow(xv), -0.08, 0.08)
  lv <- levels(xv$g)
  tv <- filter(tests, aspect == v) %>% mutate(xp = match(g, lv) + if_else(rep == grp[2], dodge, -dodge))
  s <- xv %>% group_by(g, rep, xp) %>% summarise(m = mean(z), se = sd(z) / sqrt(n()), .groups = "drop")
  s_all <- xv %>% group_by(g) %>% summarise(m = mean(z), .groups = "drop") %>% mutate(xc = match(g, lv))
  ggplot(xv, aes(xj, z)) +
    geom_tile(data = filter(tv, fail != "Passes") %>% mutate(tint = I(fail_fill[as.character(fail)])), aes(xp, 0, fill = tint),
              width = 0.4, height = 6.8, alpha = 0.6, inherit.aes = FALSE) +
    geom_text(data = tv, aes(xp, 3.25, label = sprintf("%d\n%s", n, fmt_p(p))), size = 1.9, lineheight = 0.85, inherit.aes = FALSE) +
    band + geom_point(aes(colour = rep), size = 0.9, alpha = 0.75) +
    geom_point(aes(alpha = out), shape = 21, size = 2.6, colour = "red", fill = NA, stroke = 0.5) +
    geom_segment(data = s_all, aes(x = xc - 0.42, xend = xc + 0.42, y = m, yend = m), colour = "black", linewidth = 0.6,
                 inherit.aes = FALSE) +
    geom_pointrange(data = s, aes(xp, m, ymin = m - 1.96 * se, ymax = m + 1.96 * se), colour = "black", size = 0.2,
                    linewidth = 0.4, inherit.aes = FALSE) +
    scale_x_continuous(breaks = seq_along(lv), labels = lv, name = NULL) + common + labs(title = cats[[v]])
}
num_panel <- function(v, lab) {
  ggplot(x, aes(.data[[v]], z, colour = rep)) + band + geom_point(size = 0.9, alpha = 0.75) +
    geom_point(aes(alpha = out), shape = 21, size = 2.6, colour = "red", fill = NA, stroke = 0.5) +
    geom_smooth(aes(fill = rep), method = "loess", span = 1, se = TRUE, linewidth = 0.5, alpha = 0.15, formula = y ~ x, show.legend = FALSE) +
    scale_fill_manual(values = cols, guide = "none") + common + labs(title = lab, x = NULL)
}
if (CROSS) {
  g <- cat_panel("cross") + plot_annotation(title = "Pyrethroid-only", caption = sprintf(paste("Above each group: residuals, KS p.",
         "Tint: orange p < 0.05, red p < %s (min-p, familywise 0.05 over %d tests). Bar: mean over both groups."), fmt_p(thr), nrow(tests)))
  ggsave(file.path(SV_OUT, "figures", paste0("pit_by24_cross_", fit, ".png")), g, width = 9, height = 5, dpi = 220, bg = "white")
  print(tests %>% select(g, rep, n, p, fail) %>% mutate(p = signif(p, 2))); cat("threshold", signif(thr, 3), "\n")
  quit(save = "no")
}
g <- (cat_panel("pyrethroid") | num_panel("year", "Trial year") | num_panel("k", "Bioassay mortality k (posterior mean)")) /
  (cat_panel("hut") | cat_panel("net_age") | plot_spacer()) /
  cat_panel("product") +
  plot_layout(guides = "collect") +
  plot_annotation(title = "Pyrethroid-only", caption = sprintf(paste("Above each group: residuals, KS p. Tint: orange p < 0.05, red p < %s",
                                                                       "(min-p, familywise 0.05 over %d tests). Red circles: outside the central 95%%."), fmt_p(thr), nrow(tests))) &
  theme(legend.position = "bottom")
ggsave(file.path(SV_OUT, "figures", paste0("pit_by24_", fit, ".png")), g, width = 12, height = 11, dpi = 220, bg = "white")
print(tests %>% select(aspect, g, rep, n, p, fail) %>% mutate(p = signif(p, 2)), n = 40); cat("threshold", signif(thr, 3), "\n")
