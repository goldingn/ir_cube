# Data tables of the hut model for the checks and figures: arms, trials and bioassays of the final fit (in the order of
# its Stan data), each trial's dominant species and hut design, the product key and index, survey weights of products
# within net types, and Churcher et al.'s (2024) curves at their medians.
#   tb <- hut_tables()
# The files are read from the development folders for now.
suppressMessages(library(tidyverse))
TABLES_DEV <- path.expand("~/Dropbox/github/ir_cube_epi_impact/analysis/hut_model")
TABLES_DEV_OUT <- path.expand("~/ir_cube_checks/2026-11-30_epi_impact/dual_ai/share_v1")
hut_tables <- function() {
  rd <- function(...) read_csv(file.path(...), show_col_types = FALSE)
  # hut design: the decisions from the full texts, else the design recorded for the trial
  fix <- rd(TABLES_DEV, "bioassay_audit/fulltext_decisions/hut_design.csv") %>% select(trial, hut_design)
  hut <- bind_rows(fix, rd(TABLES_DEV_OUT, "results/hut_design_trials.csv") %>% select(trial, hut_design) %>% filter(!trial %in% fix$trial))
  list(arms = rd(TABLES_DEV, "bioassay_audit/data_v7/arms.csv"),
       trials = rd(TABLES_DEV, "bioassay_audit/data_v7/trials.csv"),
       bioassays = rd(TABLES_DEV, "bioassay_audit/data_v7/bioassays.csv"),
       species = rd(TABLES_DEV, "bioassay_audit/trial_species.csv") %>% select(trial, dominant_species),
       hut = hut,
       key = rd(TABLES_DEV, "share_v1/products/product_key.csv"),
       index = rd(TABLES_DEV, "share_v1/products/product_index.csv"),
       weights = rd(TABLES_DEV, "procurement/survey_product_weights.csv"),
       churcher = rd(TABLES_DEV, "joint_v4/churcher_scenario.csv"))
}
