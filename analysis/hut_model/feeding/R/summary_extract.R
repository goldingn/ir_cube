# Extraction summary: arms by net type x flag for feeding, entry (hut-nights) and exiting; feeding % by net type;
# untreated outliers. Writes results/extract_summary_*.csv
suppressMessages(library(tidyverse))
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
FD <- file.path(HUT, "feeding")
V7 <- file.path(HUT, "bioassay_audit/data_v7")
arms <- read_csv(file.path(V7, "arms.csv"), show_col_types = FALSE)
o <- read_csv(file.path(FD, "data/arms_outcomes.csv"), show_col_types = FALSE, guess_max = 1000) %>%
  left_join(arms %>% select(arm_id, type, age_years, n), by = "arm_id")
f1 <- o %>% count(type, fed_flag) %>% pivot_wider(names_from = fed_flag, values_from = n, values_fill = 0)
f2 <- o %>% count(type, exit_flag) %>% pivot_wider(names_from = exit_flag, values_from = n, values_fill = 0)
f3 <- o %>% count(type, nights_flag) %>% pivot_wider(names_from = nights_flag, values_from = n, values_fill = 0)
print(f1); print(f2); print(f3)
write_csv(bind_rows(f1 %>% mutate(outcome = "fed"), f2 %>% mutate(outcome = "exited"), f3 %>% mutate(outcome = "hut_nights")),
          file.path(FEED_OUT, "results/extract_summary_flags.csv"))
p <- o %>% filter(!is.na(fed_total), fed_denominator > 0) %>% mutate(pct = 100 * fed_total / fed_denominator,
     group = paste(type, if_else(age_years > 0, "aged", "new")))
s <- p %>% group_by(group) %>% summarise(arms = n(), median = median(pct), q10 = quantile(pct, 0.1), q90 = quantile(pct, 0.9),
                                        min = min(pct), max = max(pct), .groups = "drop") %>% mutate(across(where(is.double), ~ round(., 1)))
print(s); write_csv(s, file.path(FEED_OUT, "results/extract_summary_fed_pct.csv"))
u <- p %>% filter(type == "untreated") %>% arrange(pct) %>% select(arm_id, trial, paper_id, fed_total, fed_denominator, pct, fed_flag)
print(u, n = 100)
