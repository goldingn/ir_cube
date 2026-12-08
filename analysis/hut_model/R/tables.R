# Data tables of the hut model: arms, trials (with each trial's dominant species and hut design) and bioassays of the
# final fit (in the order of its model data), the product index, survey weights of products within net types,
# and Churcher et al.'s (2024) curves at their medians. Built tables from HUT_OUT/model_data/tables (data/build_tables.R),
# inputs from data/.
#   tb <- hut_tables()
suppressMessages(library(tidyverse))
hut_tables <- function() {
  rd <- function(...) read_csv(file.path(...), show_col_types = FALSE)
  tab <- file.path(HUT_OUT, "model_data", "tables")
  list(arms = rd(tab, "arms.csv"), trials = rd(tab, "trials.csv"), bioassays = rd(tab, "bioassays.csv"),
       index = rd("data/raw/hut_trials", "product_index.csv"),
       weights = rd("data/raw/hut_trials", "survey_product_weights.csv"), churcher = rd("data/raw/hut_trials", "churcher_scenario.csv"))
}
