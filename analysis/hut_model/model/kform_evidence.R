# k-form evidence table: the stepping-stone log marginal likelihoods (stepping_stones.R, ml/<fit>.csv) of the five
# k-form fits (KFORM_FITS), their differences from the best (d, nats) and posterior model probabilities with equal
# prior weights (w).
#   Rscript analysis/hut_model/model/kform_evidence.R [ml folder]   (default HUT_OUT/ml); writes HUT_OUT/results/kform_evidence.csv
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
suppressMessages(library(tidyverse))
dir <- commandArgs(TRUE)[1]; if (is.na(dir)) dir <- file.path(HUT_OUT, "ml")
ev <- map_dfr(unname(KFORM_FITS), ~ read_csv(file.path(dir, paste0(.x, ".csv")), show_col_types = FALSE) %>% mutate(model = .x)) %>%
  mutate(d = log_ml - max(log_ml), w = exp(d) / sum(exp(d)))
write_csv(ev, file.path(out_dir("results"), "kform_evidence.csv"))
print(ev %>% transmute(model, log_ml = round(log_ml, 1), se = round(se, 1), d = round(d, 1), w = signif(w, 2), min_ess = round(min_ess), rejections, max_rhat_ll = round(max_rhat_ll, 3)) %>% as.data.frame())
