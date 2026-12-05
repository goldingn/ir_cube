# Residual trends with bioassay mortality k: mortality (main vs feedpw3) and feeding (feedpw3), new treated nets
suppressMessages({library(tidyverse)})
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
SV <- file.path(HUT, "share_v1"); FD <- file.path(HUT, "feeding")
source(file.path(SV, "fit_data.R"))
karm <- function(fit) {
  fd <- fit_data(fit); arms <- read_csv(file.path(fd$dir, "arms.csv"), show_col_types = FALSE)
  k_fit <- readRDS(file.path(SV_OUT, "fits", paste0(fit, ".rds")))$draws$k; sd <- readRDS(file.path(SV_OUT, "runpod/data", paste0(fit, ".rds")))
  tibble(arm = arms$arm_id, age_y = arms$age_years, k = if_else(sd$lat_a > 0, colMeans(k_fit)[pmax(sd$lat_a, 1)], NA_real_))
}
z <- function(p) qnorm(pmin(pmax(p, 0.0005), 0.9995))
mort <- function(fit, lab) read_csv(file.path(SV_OUT, "results", paste0("pit_", fit, ".csv")), show_col_types = FALSE) %>%
  left_join(karm(fit), by = "arm") %>% filter(type != "Untreated", age_y == 0, quantity == "72 h deaths") %>%
  transmute(fit = lab, outcome = "72 h deaths", level, type, k, z = z(pit))
feed <- function(fit, lab) read_csv(file.path(FEED_OUT, "results", paste0("pit_beh_", fit, ".csv")), show_col_types = FALSE) %>%
  filter(quantity == "Blood-fed") %>% left_join(karm(fit), by = c("arm_id" = "arm")) %>% filter(type != "Untreated", age_y == 0) %>%
  pivot_longer(c(pit_new, pit_fit), names_to = "level", values_to = "pit") %>%
  transmute(fit = lab, outcome = "Blood-fed", level = if_else(level == "pit_new", "New trial", "Fitted trial"), type, k, z = z(pit))
x <- bind_rows(mort("f3a_splPDENL_v7", "main"), mort("f3a_splPDENL_v7_feedpw3", "feedpw3"), feed("f3a_splPDENL_v7_feedpw3", "feedpw3")) %>% filter(!is.na(k))
x <- x %>% mutate(kb = cut(k, c(0, 0.2, 0.4, 0.6, 0.8, 1), include.lowest = TRUE))
slope <- x %>% group_by(fit, outcome, level) %>% summarise(n = n(), slope = coef(lm(z ~ k))[2], se = summary(lm(z ~ k))$coef[2, 2], .groups = "drop") %>% mutate(t = slope / se)
cat("Slope of residual z on k (new treated nets; z < 0 = observed below predicted):\n"); print(as.data.frame(slope), digits = 2)
bins <- x %>% group_by(fit, outcome, level, kb) %>% summarise(n = n(), mean_z = mean(z), se = sd(z) / sqrt(n()), .groups = "drop")
cat("\nMean z by k bin:\n"); print(as.data.frame(bins %>% filter(level == "New trial") %>% select(-level) %>% pivot_wider(names_from = c(fit, outcome), values_from = c(mean_z, n))), digits = 2)
cat("\nby type, new-trial level, slope of z on k:\n")
print(as.data.frame(x %>% filter(level == "New trial") %>% group_by(fit, outcome, type) %>% filter(n() > 8) %>% summarise(n = n(), slope = coef(lm(z ~ k))[2], se = summary(lm(z ~ k))$coef[2, 2], .groups = "drop")), digits = 2)
write_csv(x, file.path(FEED_OUT, "results", "k_resid.csv"))
