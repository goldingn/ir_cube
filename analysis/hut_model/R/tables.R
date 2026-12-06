# Data tables of the hut model: arms, trials and bioassays of the final fit (in the order of its model data), each
# trial's dominant species and hut design, the product key and index, survey weights of products within net types, and
# Churcher et al.'s (2024) curves at their medians. Built tables from HUT_OUT/model_data/tables (data/build_tables.R),
# inputs from data/.
#   tb <- hut_tables()
suppressMessages(library(tidyverse))
hut_tables <- function() {
  rd <- function(...) read_csv(file.path(...), show_col_types = FALSE)
  tab <- file.path(HUT_OUT, "model_data", "tables")
  trials <- rd(tab, "trials.csv")
  list(arms = rd(tab, "arms.csv"), trials = trials, bioassays = rd(tab, "bioassays.csv"),
       species = select(trials, trial, dominant_species), hut = select(trials, trial, hut_design),
       key = rd(tab, "product_key.csv"), index = rd(HUT, "data", "product_index.csv"),
       weights = rd(HUT, "data", "survey_product_weights.csv"), churcher = rd(HUT, "data", "churcher_scenario.csv"))
}
