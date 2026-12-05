# share_v1: estimated product effects for the supplement. Per product p in the hut data: its net type, arms and trials,
# survey weight within its type (procurement/survey_product_weights.csv; blank: not in the surveys), and exp(nu_p), the
# multiplier on its net hazard relative to its type (posterior median and 95% interval); plus sigma_nu.
#   Rscript product_effects.R <fit>      writes results/product_effects_<fit>.csv
suppressMessages(library(tidyverse))
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
SV <- file.path(HUT, "share_v1")
fit <- commandArgs(TRUE)[1]
d <- readRDS(file.path(SV_OUT, "fits", paste0(fit, ".rds")))$draws
stopifnot(!is.null(d$z_nu))
nu <- as.vector(d$sigma_nu) * d$z_nu
source(file.path(HUT, "share_v1/fit_data.R")); fd <- fit_data(fit)
key <- read_csv(fd$key, show_col_types = FALSE)
pidx <- read_csv(fd$index, show_col_types = FALSE)
arms <- read_csv(file.path(fd$dir, "arms.csv"), show_col_types = FALSE)
w <- read_csv(file.path(SV, "../procurement/survey_product_weights.csv"), show_col_types = FALSE)
tab <- key %>% left_join(arms %>% select(arm_id, trial), by = "arm_id") %>% group_by(product) %>%
  summarise(net_type = paste(unique(type), collapse = "/"), arms = n(), trials = n_distinct(trial), .groups = "drop") %>%
  left_join(pidx, by = "product") %>%
  mutate(survey_weight = w$weight[match(product, w$product)],
         mult_median = apply(exp(nu[, p, drop = FALSE]), 2, median),
         mult_lo = apply(exp(nu[, p, drop = FALSE]), 2, quantile, 0.025),
         mult_hi = apply(exp(nu[, p, drop = FALSE]), 2, quantile, 0.975)) %>%
  arrange(net_type, desc(arms)) %>% select(-p)
write_csv(tab, file.path(SV_OUT, "results", paste0("product_effects_", fit, ".csv")))
options(width = 160); print(tab %>% mutate(across(where(is.double), ~ round(., 2))), n = 30)
cat("sigma_nu", sprintf("%.2f (%.2f, %.2f)", median(d$sigma_nu), quantile(d$sigma_nu, 0.025), quantile(d$sigma_nu, 0.975)), "\n")
