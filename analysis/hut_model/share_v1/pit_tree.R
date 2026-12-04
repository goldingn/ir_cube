# share_v1: regression tree (rpart, anova) of the pyrethroid-only new-trial PIT residuals z on every available arm, trial
# and site variable; 20-fold cross-validation, pruned at the minimum cross-validated error and at the 1-SE rule.
# Sites named churcher_dual_* are unlocated (country "Unlocated", region "Unlocated"; the model treats them as not East).
# DROP: comma-separated variables to leave out. Cross-validation folds by trial (all residuals of a trial in one fold).
#   Rscript pit_tree.R <fit>
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
suppressMessages({library(tidyverse); library(rpart)})
SV <- file.path(HUT, "share_v1"); fit <- commandArgs(TRUE)[1]
key <- read_csv(file.path(SV, "products/product_key.csv"), show_col_types = FALSE)
arms <- read_csv(file.path(SV, "../joint_v4/data_v6/arms.csv"), show_col_types = FALSE)
tr <- read_csv(file.path(SV, "../joint_v4/data_v6/trials.csv"), show_col_types = FALSE)
hut <- read_csv(file.path(SV_OUT, "results/hut_design_trials.csv"), show_col_types = FALSE)
sd <- readRDS(file.path(SV_OUT, "runpod/data", paste0(fit, ".rds"))); kf <- colMeans(readRDS(file.path(SV_OUT, "fits", paste0(fit, ".rds")))$draws$k)
x <- read_csv(file.path(SV_OUT, "results", paste0("pit_", fit, ".csv")), show_col_types = FALSE) %>%
  filter(level == "New trial", type == "Pyrethroid-only") %>%
  left_join(arms %>% mutate(a = row_number()) %>% select(arm = arm_id, a, trial, pyrethroid, age_years, n, sources), by = "arm") %>%
  left_join(tr %>% select(trial, site, year, year_imputed), by = "trial") %>%
  transmute(trial, z = qnorm(pmin(pmax(pit, 5e-4), 1 - 5e-4)), quantity = factor(quantity),
            reported = factor(if_else(sd$has72[a] == 0, "24 h only", "24 + 72 h")), pyrethroid = factor(pyrethroid),
            product = factor(key$product[match(arm, key$arm_id)]), year, year_imputed = factor(year_imputed), k = kf[sd$lat_a[a]],
            hut = factor(coalesce(hut$hut_design[match(trial, hut$trial)], "Not known")),
            country = factor(if_else(str_detect(site, "^churcher_dual"), "Unlocated", sub(".*_", "", site))),
            region = factor(case_when(str_detect(site, "^churcher_dual") ~ "Unlocated",
                                      str_detect(site, "_(Tanzania|Uganda|Ethopia|Ethiopia|Kenya)$") ~ "East", TRUE ~ "West/Central")),
            net_age = age_years, source = factor(if_else(str_detect(trial, "^Nash"), "Nash", "Later")),
            extraction = factor(case_when(str_detect(sources, "derived") ~ "derived", str_detect(sources, "figure read") ~ "figure read",
                                          TRUE ~ "table/text")), log_n = log(n))
drop <- strsplit(Sys.getenv("DROP"), ",")[[1]]
set.seed(1); tri <- unique(x$trial); fold <- sample(rep(1:10, length.out = length(tri)))[match(x$trial, tri)]
x <- select(x, -trial, -any_of(drop))
cat("residuals", nrow(x), "; dropped:", if (length(drop)) drop else "none", "; folds by trial: 10\n")
t <- rpart(z ~ ., data = x, method = "anova", control = rpart.control(cp = 0.001, minbucket = 8), xval = fold)
printcp(t)
cpt <- t$cptable; best <- cpt[which.min(cpt[, "xerror"]), ]
se1 <- cpt[cpt[, "xerror"] <= best["xerror"] + best["xstd"], , drop = FALSE][1, ]
cat("\n1-SE tree:\n"); print(prune(t, cp = se1["CP"])); cat("\nminimum-error tree:\n"); print(prune(t, cp = best["CP"]))
cat("\nvariable importance (unpruned, share):\n"); print(round(t$variable.importance / sum(t$variable.importance), 2))
cat("\nfirst-split competitors and surrogates:\n"); print(t$splits[1:min(12, nrow(t$splits)), c("count", "improve")])
