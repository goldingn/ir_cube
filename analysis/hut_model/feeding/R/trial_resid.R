# Blood-fed residuals of named trials, arm by arm, against the other trials' arms of the same net type, pyrethroid and
# region (#75, 6 Dec 2026). From pit_beh_<fit>.csv (pit_beh.R): observed proportion fed, posterior median prediction
# at the fitted-trial level (the trial's own effects) and the new-trial level (site, trial, exposure and dual-AI arm
# effects redrawn; the level of the trial KS tests), and z = Phi^-1(PIT) at both levels. Region: East (Ethiopia, Kenya,
# Tanzania, Uganda) or West and Central. Comparison: mean z over the arms of every other trial with the same net type,
# pyrethroid and region (all net ages), with its SE, arms and trials.
#   Rscript analysis/hut_model/feeding/R/trial_resid.R <fit> <trial> [<trial> ...]
suppressMessages(library(tidyverse))
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
source(file.path(HUT, "share_v1", "fit_data.R"))
args <- commandArgs(TRUE); fit <- args[1]; tr <- args[-1]
fd <- fit_data(fit)
z <- function(p) qnorm(pmin(pmax(p, 0.0005), 0.9995))
region <- function(site) if_else(str_detect(site, "_(Tanzania|Uganda|Ethopia|Ethiopia|Kenya)$"), "East", "West and Central")
arms <- read_csv(file.path(fd$dir, "arms.csv"), show_col_types = FALSE) %>% select(arm_id, product, pyrethroid)
trials <- read_csv(file.path(fd$dir, "trials.csv"), show_col_types = FALSE) %>% select(trial, site, year)
x <- read_csv(file.path(FEED_OUT, "results", paste0("pit_beh_", fit, ".csv")), show_col_types = FALSE) %>%
  filter(quantity == "Blood-fed") %>% left_join(arms, by = "arm_id") %>% left_join(trials, by = "trial") %>%
  mutate(region = region(site), pyrethroid = coalesce(pyrethroid, "none"), z_fit = z(pit_fit), z_new = z(pit_new))
options(width = 220)
for (t in tr) {
  a <- x %>% filter(trial == t)
  cat("\n==", t, "|", a$site[1], a$year[1], "|", a$region[1], "\n")
  print(a %>% transmute(arm = arm_id, type, product, pyrethroid, age, n, obs = round(y / n, 3), pred_fit = round(pred_fit, 3),
                        pred_new = round(pred_new, 3), z_fit = round(z_fit, 2), z_new = round(z_new, 2)) %>% as.data.frame(), right = FALSE)
  cmp <- a %>% distinct(type, pyrethroid, region) %>% pmap_dfr(function(type, pyrethroid, region) {
    o <- x %>% filter(trial != t, .data$type == .env$type, .data$pyrethroid == .env$pyrethroid, .data$region == .env$region)
    tibble(type, pyrethroid, region, arms = nrow(o), trials = n_distinct(o$trial), mean_z_new = mean(o$z_new),
           se_new = sd(o$z_new) / sqrt(nrow(o)), mean_z_fit = mean(o$z_fit), se_fit = sd(o$z_fit) / sqrt(nrow(o)))
  })
  cat("other trials, same net type x pyrethroid x region:\n")
  print(cmp %>% mutate(across(where(is.double), ~ round(.x, 2))) %>% as.data.frame(), right = FALSE)
}
