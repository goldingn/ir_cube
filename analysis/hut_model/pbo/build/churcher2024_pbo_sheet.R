# Churcher et al. 2024 (Lancet Glob Health) appendix 2, sheet "data PBO impact analysis": the 42 paired
# PBO-net vs pyrethroid-only hut rows, as printed, with a row number (sheet_row = spreadsheet data row 1-42)
# and which of Churcher's 51 pyrethroid-only rows (joint_v2/data_pyr.csv) has the same comparator arm.
# Writes ../extract/churcher2024pbo_rows.csv. Counts exactly as in the sheet.
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
suppressMessages(library(tidyverse)); library(readxl)
src <- file.path(HUT_CHECKS, "churcher_check/data/source/churcher2024_appendix2_mmc2.xlsx")
d <- read_excel(src, sheet = "data PBO impact analysis") %>% select(1:18) %>% filter(!is.na(author), !str_detect(author, "UNPUBLISHED")) %>%
  transmute(sheet_row = row_number(), author, published = publishedDate, trial_code_dbB = `Trial  Code Database B`, site_label = country, orig_id = Orig_ID,
            pbo_product = net_name.washes, pyr_product = comparison, species,
            n1 = as.integer(N_total_pyrethroid), d1 = as.integer(N_dead_comb_pyrethroid), n2 = as.integer(N_total_B), d2 = as.integer(N_dead_comb_B),
            hut = Hut, washed = as.integer(washed))
pyr <- read_csv(file.path(HUT, "joint_v2/data_pyr.csv"), show_col_types = FALSE)
m <- pyr %>% filter(source == "Churcher 51") %>% group_by(N_h, D_h) %>% summarise(churcher51_rows = paste(row_c, collapse = ";"),
  churcher51_site = first(site_label), churcher51_net = first(net), churcher51_bioassays = paste(bioassay, collapse = "; "), .groups = "drop")
d <- d %>% left_join(m, by = c(n1 = "N_h", d1 = "D_h"))
write_csv(d, "../extract/churcher2024pbo_rows.csv")
print(d %>% select(sheet_row, author, site_label, pbo_product, pyr_product, n1, d1, n2, d2, washed, churcher51_rows), n = 50)
