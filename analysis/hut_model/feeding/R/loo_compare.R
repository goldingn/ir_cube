# Out-of-sample fit of hut-model fits by outcome: PSIS-LOO expected log predictive density per data block (arm-level
# pointwise log likelihoods: mortality per arm recomputed from the saved L72 (cumulative 72 h hazard, background
# included) and lf (logit 24 h share) with the Dirichlet-multinomial factorisation of joint_cond.stan (dm 1); feeding
# ll_fed_i and entering ll_det_i as saved), by net type and for new and aged nets. Leaves out one arm's counts at a time
# (fitted-trial level: the arm's own trial and site effects kept).
#   Rscript analysis/hut_model/feeding/R/loo_compare.R <fit> <fit>
suppressMessages({library(tidyverse); library(loo)})
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
fits <- commandArgs(TRUE)
source(file.path(HUT, "feeding/R/arm_ll.R"))   # mort_ll
res <- map_dfr(fits, function(fit) {
  d <- readRDS(file.path(SV_OUT, "fits", paste0(fit, ".rds")))$draws
  sd <- readRDS(file.path(SV_OUT, "runpod/data", paste0(fit, ".rds")))
  ll <- mort_ll(d, sd)
  typ <- c("Untreated", "Pyrethroid-only", "PBO", "Dual-AI")[sd$type_a + 1]; age <- if_else(sd$age_a > 0, "aged", "new")
  blocks <- list(list(ll = ll, block = paste("Mortality,", typ, age)))
  if (!is.null(d$ll_fed_i)) blocks <- c(blocks, list(list(ll = d$ll_fed_i, block = paste("Feeding,", typ[sd$a_f], age[sd$a_f]))))
  if (!is.null(d$ll_det_i)) blocks <- c(blocks, list(list(ll = d$ll_det_i, block = paste("Entering,", typ[sd$a_d], age[sd$a_d]))))
  map_dfr(blocks, function(B) {
    l <- suppressWarnings(loo(B$ll, r_eff = NA))
    tibble(fit, block = B$block, elpd = l$pointwise[, "elpd_loo"], k = l$diagnostics$pareto_k, unit = seq_along(B$block))
  })
})
res <- res %>% mutate(outcome = word(block, 1), group = str_remove(block, "^[A-Za-z]+, "))
# paired differences (second fit minus first), by outcome and by group (net type x new/aged); positive: the second fit
# predicts held-out arms better
if (length(fits) == 2) {
  w <- res %>% select(fit, outcome, group, unit, elpd) %>% pivot_wider(names_from = fit, values_from = elpd) %>%
    mutate(dd = .data[[fits[2]]] - .data[[fits[1]]])
  summ <- function(g) w %>% group_by(across(all_of(g))) %>% summarise(arms = n(), diff = sum(dd), se = sqrt(n()) * sd(dd), .groups = "drop")
  cat("elpd_loo difference,", fits[2], "minus", fits[1], "\n"); print(as.data.frame(summ("outcome")), digits = 3)
  print(as.data.frame(summ(c("outcome", "group"))), digits = 3)
  cat("Pareto k > 0.7:\n"); print(res %>% group_by(fit, outcome) %>% summarise(bad = sum(k > 0.7), n = n(), .groups = "drop"))
}
