# PBO feeding diagnostic (feedpw3): where does PBO feeding sit relative to the model? Residuals by region, age, product,
# hut design; and the within-trial PBO-vs-pyrethroid-only contrast in feeding and in mortality (fitted-trial level)
suppressMessages({library(tidyverse)}); options(width = 170)
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
SV <- file.path(HUT, "share_v1"); FD <- file.path(HUT, "feeding")
R <- HUT
fit <- "f3a_splPDENL_v7_feedpw3"
source(file.path(SV, "fit_data.R")); fd <- fit_data(fit)
trials <- read_csv(file.path(fd$dir, "trials.csv"), show_col_types = FALSE) %>% select(trial, site, year)
key <- read_csv(fd$key, show_col_types = FALSE) %>% select(arm_id, product)
hut <- fd$hut %>% select(trial, hut_design)
z <- function(p) qnorm(pmin(pmax(p, 0.0005), 0.9995))
f <- read_csv(file.path(FEED_OUT, "results", paste0("pit_beh_", fit, ".csv")), show_col_types = FALSE) %>% filter(quantity == "Blood-fed") %>%
  left_join(trials, by = "trial") %>% left_join(key, by = "arm_id") %>% left_join(hut, by = "trial") %>%
  mutate(region = if_else(str_detect(site, "_(Tanzania|Uganda|Ethopia|Ethiopia|Kenya)$"), "East", "West and Central"),
         z_new = z(pit_new), z_fit = z(pit_fit), obs = y / n, aged = age > 0)
summ <- function(d, ...) d %>% group_by(...) %>% summarise(arms = n(), trials = n_distinct(trial), obs = mean(obs), pred_fit = mean(pred_fit), pred_new = mean(pred_new),
  z_fit = mean(z_fit), z_fit_se = sd(z_fit) / sqrt(n()), z_new = mean(z_new), z_new_se = sd(z_new) / sqrt(n()), .groups = "drop")
p <- filter(f, type == "PBO")
cat("main-fit comparison follows at the end\n"); cat("PBO feeding residuals (z < 0: fewer fed than predicted)\n"); print(as.data.frame(summ(p)), digits = 2)
for (g in c("region", "aged", "hut_design", "product")) { cat("\nby", g, "\n"); print(as.data.frame(summ(p, .data[[g]])), digits = 2) }
cat("\nby trial (PBO arms), sorted by fitted-level z\n"); print(as.data.frame(summ(p, trial, region) %>% arrange(z_fit)), digits = 2)
# within-trial contrasts at the fitted-trial level: mean z of PBO arms minus mean z of pyrethroid-only arms, same trial, new nets
m <- read_csv(file.path(SV_OUT, "results", paste0("pit_", fit, ".csv")), show_col_types = FALSE) %>% filter(level == "Fitted trial", quantity != "24 h deaths given 72 h") %>%
  left_join(read_csv(file.path(fd$dir, "arms.csv"), show_col_types = FALSE) %>% select(arm = arm_id, trial, age_years), by = "arm") %>% mutate(z = z(pit))
con <- function(d, zcol, agecol) d %>% filter(type %in% c("PBO", "Pyrethroid-only"), .data[[agecol]] == 0) %>% group_by(trial, type) %>% summarise(z = mean(.data[[zcol]]), .groups = "drop") %>%
  pivot_wider(names_from = type, values_from = z) %>% filter(!is.na(PBO), !is.na(`Pyrethroid-only`)) %>% mutate(d = PBO - `Pyrethroid-only`)
cf <- con(f, "z_fit", "age"); cm <- con(m, "z", "age_years")
cat("\nWithin-trial PBO minus pyrethroid-only, fitted-trial z, new nets:\n")
cat(sprintf("feeding:   %d trials, mean %.2f (SE %.2f)\n", nrow(cf), mean(cf$d), sd(cf$d) / sqrt(nrow(cf))))
cat(sprintf("mortality: %d trials, mean %.2f (SE %.2f)\n", nrow(cm), mean(cm$d), sd(cm$d) / sqrt(nrow(cm))))
both <- inner_join(cf %>% select(trial, d_feed = d), cm %>% select(trial, d_mort = d), by = "trial") %>% left_join(trials, by = "trial")
cat(sprintf("trials with both: %d; correlation of the two contrasts %.2f\n", nrow(both), cor(both$d_feed, both$d_mort)))
# observed vs predicted PBO/pyr feeding odds ratio within trial (fitted level)
orr <- f %>% filter(type %in% c("PBO", "Pyrethroid-only"), age == 0) %>% group_by(trial, type) %>% summarise(lo = qlogis((sum(y) + 0.5) / (sum(n) + 1)), lp = qlogis(weighted.mean(pred_fit, n)), .groups = "drop") %>%
  pivot_wider(names_from = type, values_from = c(lo, lp)) %>% filter(!is.na(lo_PBO), !is.na(`lo_Pyrethroid-only`)) %>%
  mutate(obs_lor = lo_PBO - `lo_Pyrethroid-only`, pred_lor = lp_PBO - `lp_Pyrethroid-only`) %>% left_join(trials, by = "trial")
cat(sprintf("\nPBO vs pyrethroid-only log odds of feeding, within trial (%d trials): observed mean %.2f, predicted (fitted level) %.2f, difference %.2f (SE %.2f)\n",
  nrow(orr), mean(orr$obs_lor), mean(orr$pred_lor), mean(orr$obs_lor - orr$pred_lor), sd(orr$obs_lor - orr$pred_lor) / sqrt(nrow(orr))))

# same within-trial mortality contrast in the mortality-only main fit (72 h or 24 h-only deaths)
mm <- read_csv(file.path(SV_OUT, "results", "pit_f3a_splPDENL_v7.csv"), show_col_types = FALSE) %>% filter(level == "Fitted trial", quantity != "24 h deaths given 72 h") %>%
  left_join(read_csv(file.path(fd$dir, "arms.csv"), show_col_types = FALSE) %>% select(arm = arm_id, trial, age_years), by = "arm") %>% mutate(z = z(pit))
cmm <- con(mm, "z", "age_years")
cat(sprintf("main fit mortality contrast: %d trials, mean %.2f (SE %.2f)\n", nrow(cmm), mean(cmm$d), sd(cmm$d) / sqrt(nrow(cmm))))
reg <- function(d) d %>% left_join(trials, by = "trial") %>% mutate(region = if_else(str_detect(site, "_(Tanzania|Uganda|Ethopia|Ethiopia|Kenya)$"), "East", "West and Central")) %>%
  group_by(region) %>% summarise(trials = n(), mean_d = mean(d), se = sd(d) / sqrt(n()), .groups = "drop")
cat("\nby region, feeding contrast (feedpw3):\n"); print(as.data.frame(reg(cf)), digits = 2)
cat("by region, mortality contrast (feedpw3):\n"); print(as.data.frame(reg(cm)), digits = 2)
cat("by region, mortality contrast (main fit):\n"); print(as.data.frame(reg(cmm)), digits = 2)
cat("\nobserved minus predicted PBO-vs-pyr log odds of feeding by region:\n"); print(as.data.frame(orr %>% mutate(region = if_else(str_detect(site, "_(Tanzania|Uganda|Ethopia|Ethiopia|Kenya)$"), "East", "West and Central"), dd = obs_lor - pred_lor) %>% group_by(region) %>% summarise(trials = n(), obs = mean(obs_lor), pred = mean(pred_lor), diff = mean(dd), se = sd(dd)/sqrt(n()))), digits = 2)
for (fx in c("f3a_splPDENL_v7", "f3a_splPDENL_v7_feedpw3")) { d <- readRDS(file.path(SV_OUT, "fits", paste0(fx, ".rds")))$draws; cat(fx, ": phi (W&C)", round(median(d$phi), 3), " phi_E", round(median(d$phi_E), 3), " ell_B", round(median(d$ell_B), 3), "\n") }
