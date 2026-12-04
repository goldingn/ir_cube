# data_v7, N imputation (4 Dec 2026, Nick): a bioassay whose source prints the % mortality but not the number tested
# (flag N_not_printed in bioassays_all/data_bioassays_all.csv, a stated range such as '4 replicates of 20-25' included,
# or in bioassays_all/digitised/digitised.csv, where the % is the one read from the figure) gets the number tested the IR cube data preparation imputes for such records: infer_sample_size() in the
# repository's R/functions.R (the number closest to 100 in 50-200 that gives a whole number dead, else 100; as used in
# R/prep_bioassays.R), and D = round(N x % / 100). Called by build_audit.py, which applies the result to data_v7.
#   Rscript impute_n.R <R/functions.R> <data_v7/bioassays.csv> <data_bioassays_all.csv> <digitised.csv> <out.csv>
# out.csv: one row per data_v7 bioassay whose source row has no printed N: test_id, source row, printed (or read) %, the
# data_v6 N and D, the imputed N and D.
suppressMessages(library(tidyverse))
args <- commandArgs(TRUE)
source(args[1])  # infer_sample_size()
bio <- read_csv(args[2], col_types = cols(.default = "c"))
ext <- bind_rows(
  read_csv(args[3], col_types = cols(.default = "c")) %>% mutate(from = paste("bioassays_all row", row_number())),
  read_csv(args[4], col_types = cols(.default = "c")) %>% mutate(from = paste("digitised row", row_number()),
                                                                 pct_printed = pct_used))
not_printed <- ext %>% filter(str_detect(flags, "N_not_printed"))
stopifnot(is.na(not_printed$N), is.na(not_printed$D), !is.na(as.numeric(not_printed$pct_printed)))

imp <- bio %>%
  mutate(from = str_extract_all(source, "(bioassays_all|digitised) row \\d+")) %>%
  unnest(from) %>%
  inner_join(not_printed %>% select(from, pct_printed), by = "from")
# a model row pooled from several tests (test_id joined by '+') would need its own rule: none has an unprinted N
stopifnot(!anyDuplicated(imp$test_id), !str_detect(imp$test_id, "\\+"))
imp <- imp %>%
  mutate(pct = as.numeric(pct_printed),
         N_new = infer_sample_size(pct),
         D_new = round(N_new * pct / 100)) %>%
  transmute(test_id, trial, insecticide, from, pct_printed, N_old = N, D_old = D, N_new, D_new)
write_csv(imp, args[5])
