# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# All MINT tables with no prior nets or IRS: every row (intervention, net use)
# with its setting and resistance level. Run from the worktree root.
suppressPackageStartupMessages(library(tidyverse))
d <- "data/raw/mint_zenodo_8344312"
S <- "/home/nick/ir_cube_checks/2026-11-30_epi_impact/mint_noise"
idx <- readRDS(file.path(d, "index.rds"))
cat("index columns and levels:\n")
for (n in names(idx)) cat(" ", n, ":", paste(head(sort(unique(idx[[n]])), 12), collapse = " | "),
                          if (length(unique(idx[[n]])) > 12) "..." else "", "\n")
sel <- filter(idx, itnUsage == "0%", sprayInput == "0%")
files <- paste0("table/", sel$index, ".rds")
unzip(file.path(d, "table.zip"), files = files, exdir = tempdir())
tables <- sel %>%
  mutate(table = map(file.path(tempdir(), files), readRDS)) %>%
  unnest(table) %>%
  mutate(susceptibility = 1 - parse_number(levelOfResistance) / 100,
         prevalence = parse_number(currentPrevalence) / 100) %>%
  group_by(currentPrevalence, bitingPeople, bitingIndoors, seasonalityOfTransmission) %>%
  mutate(setting = cur_group_id()) %>% ungroup()
saveRDS(tables, file.path(S, "tables.rds"))
cat("rows:", nrow(tables), "\n")
