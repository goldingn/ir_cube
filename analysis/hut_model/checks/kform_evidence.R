# Evidence for the k forms: the stepping-stone log marginal likelihoods of the four mortality-only k-form models
# (KFORM_FITS: spline, linear, Churcher et al. fixed, Churcher et al. refitted; one csv per fit in HUT_OUT/ml), their
# differences from the best (d, nats) and posterior model probabilities with equal prior weights (w).
#   Rscript analysis/hut_model/checks/kform_evidence.R   writes results/kform_evidence.csv
suppressMessages(library(tidyverse))
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
ev <- map_dfr(KFORM_FITS, ~ read_csv(file.path(HUT_OUT, "ml", paste0(.x, ".csv")), show_col_types = FALSE) %>% mutate(model = .x)) %>%
  mutate(d = log_ml - max(log_ml), w = exp(d) / sum(exp(d)))
write_csv(ev, file.path(out_dir("results"), "kform_evidence.csv"))
print(ev %>% transmute(model, log_ml = round(log_ml, 1), se = round(se, 1), d = round(d, 1), w = signif(w, 2), min_ess = round(min_ess), divergent, max_rhat_ll = round(max_rhat_ll, 3)) %>% as.data.frame())
