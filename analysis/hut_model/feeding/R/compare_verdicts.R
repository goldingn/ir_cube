# Mortality residual verdicts (pit_covariates tests, 102 facets, 6 Monte Carlo PIT seeds) of the main fit
# (share_v1/tnet/pit_tests_f3a_splPDENL_v7*.csv) against behavioural fits (results/pit_tests_<fit>*.csv).
#   Rscript compare_verdicts.R <fit> ...   writes results/verdicts_compare.csv
suppressMessages(library(tidyverse))
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
SV <- file.path(HUT, "share_v1")
FD <- file.path(HUT, "feeding")
tags <- c("", paste0("_s", 11:15))
rd <- function(fit) map_dfr(tags, function(t) {
  f <- if (fit == "f3a_splPDENL_v7") file.path(SV_OUT, "tnet", paste0("pit_tests_", fit, t, ".csv")) else file.path(FEED_OUT, "results", paste0("pit_tests_", fit, t, ".csv"))
  if (!file.exists(f)) return(NULL)
  read_csv(f, show_col_types = FALSE) %>% mutate(seed = t, fit = fit)
})
x <- map_dfr(c("f3a_splPDENL_v7", commandArgs(TRUE)), rd)
print(x %>% group_by(fit) %>% summarise(seeds = n_distinct(seed), adj_fails_per_seed = paste(tapply(fail == "Fails (adjusted)", seed, sum), collapse = "/"),
                                       fails05_median = median(tapply(fail != "Passes", seed, sum)), .groups = "drop"))
facet <- x %>% group_by(fit, aspect, type, g) %>% summarise(median_p = median(p), n_adj = sum(fail == "Fails (adjusted)"), .groups = "drop")
w <- facet %>% group_by(aspect, type, g) %>% filter(any(n_adj > 0) | any(median_p < 0.01)) %>% ungroup() %>%
  mutate(v = sprintf("%.4f (%d)", median_p, n_adj)) %>% select(aspect, type, g, fit, v) %>% pivot_wider(names_from = fit, values_from = v)
print(w, n = 50, width = 250)
write_csv(facet, file.path(FEED_OUT, "results", "verdicts_compare.csv"))
