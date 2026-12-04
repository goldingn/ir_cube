# joint_v4 data: joint_v3's trials, bioassays and unused treated arms (age 0), plus the untreated arms of each
# trial and the field-aged treated arms (dual_ai/untreated/). Each hut arm once, with its 24 h and/or 72 h dead.
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
suppressMessages(library(tidyverse))
D <- HUT
out <- file.path(D, "joint_v4")
v3 <- read_csv(file.path(D, "joint_v3/arms.csv"), show_col_types = FALSE)
untreated <- read_csv(file.path(D, "untreated/data_untreated_arms.csv"), show_col_types = FALSE)
aged <- read_csv(file.path(D, "untreated/data_aged_arms.csv"), show_col_types = FALSE)
arms <- bind_rows(
  v3 %>% transmute(arm_id, trial, type, product, pyrethroid, n, d24, d72, age_years = 0, sources),
  aged %>% transmute(arm_id, trial, type, product, pyrethroid, n, d24, d72, age_years = months / 12, sources = source),
  untreated %>% transmute(arm_id, trial, type = "untreated", product, pyrethroid = NA_character_, n, d24, d72,
                          age_years = 0, sources = source))
stopifnot(!anyDuplicated(arms$arm_id), all(!is.na(arms$d24) | !is.na(arms$d72)), all(arms$d72 >= arms$d24, na.rm = TRUE),
          all(arms$n >= pmax(arms$d24, arms$d72, na.rm = TRUE)),
          all(arms$type %in% c("untreated", "pyrethroid", "pbo", "dual")),
          all(!is.na(arms$pyrethroid) | arms$type == "untreated"))
trials <- read_csv(file.path(D, "joint_v3/trials.csv"), show_col_types = FALSE)
stopifnot(all(arms$trial %in% trials$trial))
file.copy(file.path(D, "joint_v3", c("trials.csv", "bioassays.csv")), out, overwrite = TRUE)
write_csv(arms, file.path(out, "arms.csv"))
print(arms %>% count(type, aged = age_years > 0))
cat("trials with an untreated arm:", n_distinct(arms$trial[arms$type == "untreated"]), "of", nrow(trials), "\n")
