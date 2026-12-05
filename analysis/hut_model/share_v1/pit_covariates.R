# share_v1: all new-trial PIT residuals (pit_hist.R: 72 h deaths; 24 h deaths given 72 h; 24 h deaths of 24 h-only
# arms) of every arm, untreated included, against aspects of the data: quantity, pyrethroid, product
# (products/product_key.csv, as in the model), trial year, bioassay mortality k, net age, data source, time points
# reported, hut design. One panel per arm group (untreated, pyrethroid-only, PBO West and Central, PBO East, dual-AI).
# Residual z = Phi^-1(PIT), standard normal if the model is right; dashed lines and red circles: outside the central
# 95% (PIT < 0.025 or > 0.975). Tests (resid_tests.R): KS of the PITs against uniform for each arm group (p in the
# panel title; tinted panel) and for each level within it (tinted level, p above it), orange below 0.05, red below the
# min-p threshold for a familywise error rate of 0.05 over all the figure's tests. Black points and bars: mean z with
# mean +- 1.96 sd / sqrt(n).
#   Rscript pit_covariates.R <fit>      writes figures/pit_covariates_<fit><PIT_TAG>.png, results/pit_tests_<fit><PIT_TAG>.csv
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
suppressMessages({library(tidyverse); library(patchwork)})
D <- HUT; SV <- file.path(D, "share_v1")
source(file.path(SV, "resid_tests.R"))
fit <- commandArgs(TRUE)[1]
source(file.path(HUT, "share_v1/fit_data.R")); fd <- fit_data(fit)
arms <- read_csv(file.path(fd$dir, "arms.csv"), show_col_types = FALSE)
trials <- read_csv(file.path(fd$dir, "trials.csv"), show_col_types = FALSE)
hut_tab <- fd$hut
key <- read_csv(fd$key, show_col_types = FALSE)
k_fit <- readRDS(file.path(SV_OUT, "fits", paste0(fit, ".rds")))$draws$k
sd <- readRDS(file.path(SV_OUT, "runpod/data", paste0(fit, ".rds")))
groups <- c("Untreated", "Pyrethroid-only", "PBO, West and Central", "PBO, East", "Dual-AI")
quantities <- c("72 h deaths", "24 h deaths given 72 h", "24 h deaths (24 h-only arms)")
# PIT_TAG (env, e.g. _s12): another Monte Carlo seed's residuals (pit_hist.R with SEED, in feeding/results); outputs tagged
TAG <- Sys.getenv("PIT_TAG", "")
pit_file <- if (TAG == "") file.path(SV_OUT, "results", paste0("pit_", fit, ".csv")) else file.path(HUT_OUT, "feeding", "results", paste0("pit_", fit, TAG, ".csv"))
x <- read_csv(pit_file, show_col_types = FALSE) %>%
  filter(level == "New trial") %>%
  left_join(arms %>% mutate(a = row_number()) %>% select(arm = arm_id, a, trial, pyrethroid, age_years), by = "arm") %>%
  left_join(trials %>% select(trial, site, year), by = "trial") %>%
  mutate(z = qnorm(pmin(pmax(pit, 0.0005), 0.9995)), out = pit < 0.025 | pit > 0.975,
         k = if_else(sd$lat_a[a] > 0, colMeans(k_fit)[pmax(sd$lat_a[a], 1)], NA_real_),
         quantity = factor(quantity, quantities),
         pyrethroid = coalesce(pyrethroid, "none"),
         product = coalesce(key$product[match(arm, key$arm_id)], "Untreated"),
         net_age = if_else(age_years > 0, "Aged", "New"),
         source = if_else(str_detect(trial, "^Nash"), "Nash et al. database", "Later extractions"),
         reported = if_else(quantity == "24 h deaths (24 h-only arms)", "24 h only", "24 and 72 h"),
         hut = coalesce(hut_tab$hut_design[match(trial, hut_tab$trial)], "Not known"),
         type = if_else(type == "PBO", if_else(str_detect(site, "_(Tanzania|Uganda|Ethopia|Ethiopia|Kenya)$"), "PBO, East", "PBO, West and Central"), type),
         type = factor(type, groups), r = row_number())
stopifnot(!anyNA(x$type), !anyNA(x$product), !anyNA(x$year), !anyNA(x$k[x$type != "Untreated"]))

# tests: each arm group, and each level of each categorical aspect within each arm group (one family)
cats <- c(quantity = "Quantity", pyrethroid = "Pyrethroid", product = "Product", net_age = "Net age",
          source = "Data source", reported = "Time points reported", hut = "Hut design")
tests <- bind_rows(
  x %>% group_by(type) %>% summarise(idx = list(r), .groups = "drop") %>% mutate(aspect = "Arm group", g = NA_character_),
  map_dfr(names(cats), \(v) x %>% group_by(type, g = as.character(.data[[v]])) %>%
            summarise(idx = list(r), .groups = "drop") %>% mutate(aspect = v))) %>%
  test_groups(x$pit)
thr <- attr(tests, "threshold")
write_csv(tests %>% select(aspect, type, g, n, p, fail), file.path(SV_OUT, "results", paste0("pit_tests_", fit, TAG, ".csv")))
pan <- filter(tests, aspect == "Arm group")
strip_lab <- setNames(sprintf("%s\nn = %d, p = %s", pan$type, pan$n, fmt_p(pan$p)), as.character(pan$type))

cols <- c(`72 h deaths` = "#31A354", `24 h deaths given 72 h` = "#E6550D", `24 h deaths (24 h-only arms)` = "#3182BD")
yl <- c(-3.4, 3.4)
th <- theme_classic(base_size = 9) +
  theme(strip.background = element_blank(), strip.text = element_text(face = "bold", size = 7.5),
        axis.text.x = element_text(angle = 35, hjust = 1, size = 7), legend.position = "bottom",
        plot.title = element_text(size = 10, face = "bold"))
band <- list(geom_hline(yintercept = 0, colour = grey(0.5)),
             geom_hline(yintercept = c(-1.96, 1.96), colour = grey(0.75), linetype = "22"))
panel_tint <- geom_rect(data = filter(pan, fail != "Passes"), aes(xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf, fill = fail),
                        alpha = 0.3, inherit.aes = FALSE, show.legend = FALSE)
red_circles <- geom_point(aes(alpha = out), shape = 21, size = 2.6, colour = "red", fill = NA, stroke = 0.5)
# HL (default PermaNet Dual): that product's residuals marked with a blue square
HL <- Sys.getenv("HL", "PermaNet Dual"); x <- mutate(x, hl = product == HL)
hl_sq <- function(pos = "identity") geom_point(aes(alpha = hl), position = pos, shape = 22, size = 3.4, colour = "#08519C", fill = NA, stroke = 0.7)
jit <- position_jitter(width = 0.15, height = 0, seed = 1)   # same jitter for the points and their red circles
scales_theme <- list(scale_colour_manual(values = cols, name = NULL, drop = FALSE),
                     scale_alpha_manual(values = c(`FALSE` = 0, `TRUE` = 1), guide = "none"),
                     scale_fill_manual(values = fail_fill[-1], guide = "none"),
                     coord_cartesian(ylim = yl), labs(y = "PIT residual (z)"), th)
cat_panel <- function(v) {
  xv <- mutate(x, g = as.character(.data[[v]]))
  s <- xv %>% group_by(type, g) %>% summarise(m = mean(z), se = sd(z) / sqrt(n()), .groups = "drop")
  tv <- filter(tests, aspect == v)
  ggplot(xv, aes(g, z)) + panel_tint +
    geom_tile(data = filter(tv, fail != "Passes"), aes(g, 0, fill = fail), height = 6.8, width = 0.9, alpha = 0.6, inherit.aes = FALSE, show.legend = FALSE) +
    geom_text(data = filter(tv, fail != "Passes"), aes(g, 3.25, label = fmt_p(p)), size = 2, inherit.aes = FALSE) +
    band + geom_point(aes(colour = quantity), position = jit, size = 0.8, alpha = 0.7) +
    geom_point(aes(alpha = out), position = jit, shape = 21, size = 2.6, colour = "red", fill = NA, stroke = 0.5) + hl_sq(jit) +
    geom_pointrange(data = s, aes(g, m, ymin = m - 1.96 * se, ymax = m + 1.96 * se), colour = "black", size = 0.2,
                    linewidth = 0.4, inherit.aes = FALSE) +
    facet_wrap(~ type, nrow = 1, drop = FALSE, scales = "free_x", labeller = as_labeller(strip_lab)) +
    scales_theme + labs(x = NULL, title = cats[[v]])
}
num_panel <- function(v, lab, xlab) {
  xv <- filter(x, !is.na(.data[[v]]))
  ggplot(xv, aes(.data[[v]], z)) + panel_tint + band +
    geom_point(aes(colour = quantity), size = 0.8, alpha = 0.7) + red_circles + hl_sq() +
    geom_smooth(aes(group = 1), method = "loess", span = 1, se = TRUE, colour = "black", linewidth = 0.5, formula = y ~ x) +
    facet_wrap(~ type, nrow = 1, drop = FALSE, labeller = as_labeller(strip_lab)) +
    scales_theme + labs(x = xlab, title = lab) + theme(axis.text.x = element_text(angle = 0, hjust = 0.5))
}
g <- (cat_panel("quantity") | cat_panel("pyrethroid")) /
  cat_panel("product") /
  (num_panel("year", "Trial year", "Year") | num_panel("k", "Bioassay mortality", "k (posterior mean)")) /
  (cat_panel("net_age") | cat_panel("source")) /
  (cat_panel("reported") | cat_panel("hut")) +
  plot_layout(guides = "collect") +
  plot_annotation(caption = sprintf(paste("%d residuals; %d KS tests (arm groups: panel; levels: column). Orange: p < 0.05.",
                                          "Red: p < %s, the min-p threshold for familywise error 0.05. Red circles: outside the central 95%%. Blue squares: %s."),
                                    nrow(x), nrow(tests), fmt_p(thr), HL)) &
  theme(legend.position = "bottom")
ggsave(file.path(SV_OUT, "figures", paste0("pit_covariates_", fit, TAG, ".png")), g, width = 20, height = 22, dpi = 170, bg = "white")
cat("min-p threshold", signif(thr, 3), "over", nrow(tests), "tests\n")
options(width = 160)
print(tests %>% filter(fail != "Passes") %>% select(aspect, type, g, n, p, fail) %>% mutate(p = signif(p, 2)) %>% arrange(p), n = 100)
