# tnet (4 Dec 2026): pit_covariates.R's test table only (no figure) for one Monte Carlo PIT replicate,
# results/pit_<fit><tag>.csv (pit_hist.R with SEED; tag e.g. _s11, empty for the default seed); writes tnet/pit_tests_<fit><tag>.csv.
#   Rscript tnet/pit_cov_seed.R <fit> [tag]
# share_v1: all new-trial PIT residuals (pit_hist.R: 72 h deaths; 24 h deaths given 72 h; 24 h deaths of 24 h-only
# arms) of every arm, untreated included, against aspects of the data: quantity, pyrethroid, product
# (products/product_key.csv, as in the model), trial year, bioassay mortality k, net age, data source, time points
# reported, hut design. One panel per arm group (untreated, pyrethroid-only, PBO West and Central, PBO East, dual-AI).
# Residual z = Phi^-1(PIT), standard normal if the model is right; dashed lines and red circles: outside the central
# 95% (PIT < 0.025 or > 0.975). Tests (resid_tests.R): KS of the PITs against uniform for each arm group (p in the
# panel title; tinted panel) and for each level within it (tinted level, p above it), orange below 0.05, red below the
# min-p threshold for a familywise error rate of 0.05 over all the figure's tests. Black points and bars: mean z with
# mean +- 1.96 sd / sqrt(n).
#   Rscript pit_covariates.R <fit>      writes figures/pit_covariates_<fit>.png, results/pit_tests_<fit>.csv
suppressMessages({library(tidyverse); library(patchwork)})
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
D <- HUT; SV <- file.path(D, "share_v1")
source(file.path(SV, "resid_tests.R"))
fit <- commandArgs(TRUE)[1]; TAG <- c(commandArgs(TRUE)[2], "")[1]; if (is.na(TAG)) TAG <- ""
source(file.path(HUT, "feeding/R/fit_data.R")); fd <- fit_data(fit)
arms <- read_csv(file.path(fd$dir, "arms.csv"), show_col_types = FALSE)
trials <- read_csv(file.path(fd$dir, "trials.csv"), show_col_types = FALSE)
hut_tab <- fd$hut
key <- read_csv(fd$key, show_col_types = FALSE)
k_fit <- readRDS(file.path(SV_OUT, "fits", paste0(fit, ".rds")))$draws$k
sd <- readRDS(file.path(SV_OUT, "runpod/data", paste0(fit, ".rds")))
groups <- c("Untreated", "Pyrethroid-only", "PBO, West and Central", "PBO, East", "Dual-AI")
quantities <- c("72 h deaths", "24 h deaths given 72 h", "24 h deaths (24 h-only arms)")
x <- read_csv(file.path(file.path(FEED_OUT, "results"), paste0("pit_", fit, TAG, ".csv")), show_col_types = FALSE) %>%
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
write_csv(tests %>% select(aspect, type, g, n, p, fail), file.path(file.path(FEED_OUT, "results"), paste0("pit_tests_", fit, TAG, ".csv")))
cat(fit, TAG, ": threshold", signif(thr, 3), "; fails at 0.05:", sum(tests$fail != "Passes"), "; adjusted:", sum(tests$fail == "Fails (adjusted)"), "of", nrow(tests), "\n")
print(tests %>% filter(fail == "Fails (adjusted)") %>% select(aspect, type, g, n, p))
