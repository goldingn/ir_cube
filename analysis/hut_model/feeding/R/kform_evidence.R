# k-form evidence table (#75): the stepping-stone log marginal likelihoods (runpod/pod_ss_cond.R, ml/<model>.csv) of
# the four k-form models kf_<form>_<tag>, their differences from the best (d, nats) and posterior model probabilities
# with equal prior weights (w).   Rscript feeding/R/kform_evidence.R <tag> <ml folder>   writes results/kform_evidence_<tag>.csv (SV_OUT)
suppressMessages(library(tidyverse))
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
a <- commandArgs(TRUE); tag <- a[1]; dir <- a[2]
ev <- map_dfr(paste0("kf_", c("spl", "lin", "cfix", "cfree"), "_", tag), ~ read_csv(file.path(dir, paste0(.x, ".csv")), show_col_types = FALSE)) %>%
  mutate(d = log_ml - max(log_ml), w = exp(d) / sum(exp(d)))
write_csv(ev, file.path(SV_OUT, "results", paste0("kform_evidence_", tag, ".csv")))
print(ev %>% transmute(model, log_ml = round(log_ml, 1), se = round(se, 1), d = round(d, 1), w = signif(w, 2), min_ess = round(min_ess), divergent, max_rhat_ll = round(max_rhat_ll, 3)) %>% as.data.frame())
