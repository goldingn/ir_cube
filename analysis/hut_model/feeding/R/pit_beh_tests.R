# Tests and figure of the behavioural new-trial PIT residuals (results/pit_beh_<fit>.csv from pit_beh.R): every residual
# of each quantity, by arm group (untreated, pyrethroid-only, PBO West and Central, PBO East, dual-AI), by net age, hut
# design, extraction flag, and by trial (trials with >= 3 residuals of the quantity). KS of PITs against uniform, min-p
# familywise threshold over all the quantity's tests (share_v1/resid_tests.R).
#   Rscript pit_beh_tests.R <fit>  writes results/pit_beh_tests_<fit>.csv, figures/pit_beh_<fit>.png
suppressMessages({library(tidyverse); library(patchwork)})
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
SV <- file.path(HUT, "share_v1")
FD <- file.path(HUT, "feeding")
V7 <- file.path(HUT, "bioassay_audit/data_v7")
source(file.path(SV, "resid_tests.R")); source(file.path(FD, "R/fit_data.R"))
fit <- commandArgs(TRUE)[1]; fd <- fit_data(fit)
trials <- read_csv(file.path(fd$dir, "trials.csv"), show_col_types = FALSE)
o <- read_csv(file.path(FD, "data/arms_outcomes.csv"), show_col_types = FALSE, guess_max = 1000)
groups <- c("No net", "Untreated", "Pyrethroid-only", "PBO, West and Central", "PBO, East", "Dual-AI")
x <- read_csv(file.path(FEED_OUT, "results", paste0("pit_beh_", fit, ".csv")), show_col_types = FALSE) %>%
  left_join(trials %>% select(trial, site, year), by = "trial") %>%
  mutate(type = if_else(type == "PBO", if_else(str_detect(site, "_(Tanzania|Uganda|Ethopia|Ethiopia|Kenya)$"), "PBO, East", "PBO, West and Central"), type),
         type = factor(type, groups), net_age = if_else(age > 0, "Aged", "New"),
         hut = coalesce(fd$hut$hut_design[match(trial, fd$hut$trial)], "Not known"),
         flag = case_when(quantity == "Blood-fed" ~ o$fed_flag[match(arm_id, o$arm_id)],
                          quantity == "Exiting" ~ o$exit_flag[match(arm_id, o$arm_id)],
                          TRUE ~ o$nights_flag[match(arm_id, o$arm_id)]),
         flag = if_else(str_detect(arm_id, "^NN"), "no_net_arms.csv", flag),
         z = qnorm(pmin(pmax(pit_new, 0.0005), 0.9995)))
# feeding baseline with two hut levels (feedpw3 on: Ifakara = Lupiro, one site, merged into East African): the
# hut-design facet uses the model's levels
sdat <- readRDS(file.path(SV_OUT, "runpod/data", paste0(fit, ".rds")))
if (isTRUE(sdat$NH == 2)) x <- x %>% mutate(hut = if_else(hut == "Ifakara", "East African", hut))
tests <- map_dfr(unique(x$quantity), function(q) {
  xq <- x %>% filter(quantity == q) %>% mutate(r = row_number())
  tr_ok <- xq %>% count(trial) %>% filter(n >= 3) %>% pull(trial)
  tab <- bind_rows(
    xq %>% summarise(idx = list(r)) %>% mutate(aspect = "All", g = NA_character_),
    xq %>% group_by(g = as.character(type)) %>% summarise(idx = list(r), .groups = "drop") %>% mutate(aspect = "Arm group"),
    xq %>% group_by(g = net_age) %>% summarise(idx = list(r), .groups = "drop") %>% mutate(aspect = "Net age"),
    xq %>% group_by(g = hut) %>% summarise(idx = list(r), .groups = "drop") %>% mutate(aspect = "Hut design"),
    xq %>% group_by(g = flag) %>% summarise(idx = list(r), .groups = "drop") %>% mutate(aspect = "Extraction flag"),
    xq %>% filter(trial %in% tr_ok) %>% group_by(g = trial) %>% summarise(idx = list(r), .groups = "drop") %>% mutate(aspect = "Trial"))
  test_groups(tab, xq$pit_new) %>% mutate(quantity = q, threshold = attr(., "threshold"))
})
write_csv(tests %>% select(quantity, aspect, g, n, p, fail, threshold), file.path(FEED_OUT, "results", paste0("pit_beh_tests_", fit, ".csv")))
print(tests %>% filter(aspect != "Trial") %>% select(quantity, aspect, g, n, p, fail), n = 100)
print(tests %>% filter(aspect == "Trial", fail != "Passes") %>% select(quantity, g, n, p, fail), n = 100)
cat("threshold by quantity:", paste(unique(paste(tests$quantity, signif(tests$threshold, 3))), collapse = "; "), "\n")
# figure: all residuals (new trial) against each tested aspect (levels tinted orange if their KS p < 0.05, red below
# the min-p threshold; red circles: residuals outside the central 95%), plus z against bioassay mortality k and trial year
kf <- colMeans(readRDS(file.path(SV_OUT, "fits", paste0(fit, ".rds")))$draws$k)
sdat <- readRDS(file.path(SV_OUT, "runpod/data", paste0(fit, ".rds")))
x <- x %>% mutate(k = if_else(sdat$lat_a[a] > 0, kf[pmax(sdat$lat_a[a], 1)], NA_real_), out = pit_new < 0.025 | pit_new > 0.975)
th <- theme_classic(base_size = 8) + theme(strip.background = element_blank(), strip.text = element_text(face = "bold"),
                                           axis.text.x = element_text(angle = 30, hjust = 1))
band <- list(geom_hline(yintercept = 0, colour = grey(0.6)), geom_hline(yintercept = c(-1.96, 1.96), colour = grey(0.8), linetype = "22"))
asp <- c(type = "Arm group", net_age = "Net age", hut = "Hut design", flag = "Extraction flag")
rows <- map(unique(x$quantity), function(q) {
  xq <- filter(x, quantity == q)
  ps <- imap(asp, function(lab, v) {
    tq <- tests %>% filter(quantity == q, aspect == lab) %>% transmute(lv = g, fail)
    d <- xq %>% mutate(lv = as.character(.data[[v]])) %>% left_join(tq, by = "lv")
    ggplot(d, aes(lv, z)) +
      geom_tile(data = distinct(d, lv, fail) %>% filter(fail != "Passes"), aes(lv, 0, fill = fail), height = Inf, width = 0.9, inherit.aes = FALSE, alpha = 0.6) +
      band + geom_jitter(aes(colour = out), width = 0.2, height = 0, size = 0.8, alpha = 0.6) +
      stat_summary(fun.data = mean_cl_normal, colour = "black", size = 0.25) +
      scale_fill_manual(values = fail_fill[-1], drop = TRUE, guide = "none") +
      scale_colour_manual(values = c(`FALSE` = "grey30", `TRUE` = "red"), guide = "none") +
      labs(x = NULL, y = if (v == "type") paste0(q, ": z (new trial)") else NULL, title = lab) + coord_cartesian(ylim = c(-3.4, 3.4)) + th
  })
  pk <- ggplot(filter(xq, !is.na(k)), aes(k, z)) + band + geom_point(aes(colour = out), size = 0.8, alpha = 0.6) +
    geom_smooth(method = "loess", formula = y ~ x, colour = "black", linewidth = 0.5) +
    scale_colour_manual(values = c(`FALSE` = "grey30", `TRUE` = "red"), guide = "none") +
    labs(x = "Bioassay mortality k", y = NULL, title = "k") + coord_cartesian(ylim = c(-3.4, 3.4)) + th
  py <- ggplot(xq, aes(year, z)) + band + geom_point(aes(colour = out), size = 0.8, alpha = 0.6) +
    geom_smooth(method = "loess", formula = y ~ x, colour = "black", linewidth = 0.5) +
    scale_colour_manual(values = c(`FALSE` = "grey30", `TRUE` = "red"), guide = "none") +
    labs(x = "Trial year", y = NULL, title = "Year") + coord_cartesian(ylim = c(-3.4, 3.4)) + th
  wrap_plots(c(ps, list(pk, py)), nrow = 1, widths = c(1.5, 0.7, 1.1, 1, 1.2, 1.2))
})
ggsave(file.path(FEED_OUT, "figures", paste0("pit_beh_", fit, ".png")), wrap_plots(rows, ncol = 1),
       width = 13, height = 3.3 * length(rows), dpi = 200, bg = "white")
# trial panel: per-trial mean z with KS verdicts
tt <- tests %>% filter(aspect == "Trial") %>% select(quantity, trial = g, fail)
pt <- x %>% group_by(quantity, trial) %>% summarise(n = n(), m = mean(z), .groups = "drop") %>% left_join(tt, by = c("quantity", "trial")) %>%
  mutate(fail = coalesce(as.character(fail), "Not tested (< 3)"))
g2 <- ggplot(pt, aes(m, reorder(trial, m), colour = fail, size = n)) + geom_vline(xintercept = 0, colour = grey(0.6)) + geom_point() +
  facet_wrap(~ quantity) + scale_colour_manual(values = c(Passes = "grey40", `Fails (0.05)` = "#E6A23C", `Fails (adjusted)` = "#D9534F", `Not tested (< 3)` = "grey75"), name = NULL) +
  scale_size_area(max_size = 3, name = "Residuals") + labs(x = "Trial mean z (new trial)", y = NULL) + theme_classic(base_size = 7)
ggsave(file.path(FEED_OUT, "figures", paste0("pit_beh_trials_", fit, ".png")), g2, width = 9, height = 9, dpi = 200, bg = "white")
