# share_v1: the data tables of a fit. Fits whose names end in _v7 were made from data_v7, the version of record in the
# repository (analysis/hut_model/bioassay_audit/data_v7, products and species there, hut designs here with the 4 Dec
# (_v7_tnet: the exploratory T_net fit, data_v7 too)
# full-text corrections); other share_v1 fits from data_v6 (joint_v4/data_v6; the products and trial species of the
# repository, whose product key and index only add rows to those the data_v6 fits used).
#   fd <- fit_data(fit): fd$dir (arms.csv, trials.csv, bioassays.csv), fd$key, fd$index (product key and index),
#   fd$species (trial_species.csv), fd$hut (tibble trial, hut_design)
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
suppressMessages(library(tidyverse))
fit_data <- function(fit) {
  v7 <- grepl("_v7(_tnet|_feed[a-z0-9]*)?$", fit)
  hut <- read_csv(file.path(SV_OUT, "results/hut_design_trials.csv"), show_col_types = FALSE) %>% select(trial, hut_design)
  if (v7) {
    fix <- read_csv(file.path(HUT, "bioassay_audit/fulltext_decisions/hut_design.csv"), show_col_types = FALSE) %>% select(trial, hut_design)
    hut <- bind_rows(fix, filter(hut, !trial %in% fix$trial))
  }
  # _nn fits (feedpw3nn): data_v7 plus the four no-net arms and two trials (feeding/R/build_nn.R), West African huts
  nnf <- grepl("nn$", fit)
  if (nnf) hut <- bind_rows(hut, tibble(trial = c("ngufor2014a_tiassale_t1", "ngufor2014b_vdk_t1"), hut_design = "West African"))
  list(v7 = v7, dir = if (nnf) file.path(HUT, "feeding/data/data_v7nn") else if (v7) file.path(HUT, "bioassay_audit/data_v7") else file.path(HUT, "joint_v4/data_v6"),
       key = file.path(HUT, "share_v1/products/product_key.csv"),
       index = file.path(HUT, "share_v1/products/product_index.csv"),
       species = file.path(HUT, "bioassay_audit/trial_species.csv"), hut = hut)
}
