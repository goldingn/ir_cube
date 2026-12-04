# What the Vector Atlas (VA) abstraction file holds for the experimental hut trial (EHT) papers in this
# set: rows matched by DOI, their data types and bioassays. Writes va_rows_from_eht_papers.csv.
suppressMessages(library(tidyverse))
va <- read_csv("data/raw/va.new.COMBINED_20261103.csv", guess_max = 20000, show_col_types = FALSE) %>%
  mutate(va_row = row_number(), across(where(is.character), ~ iconv(.x, "UTF-8", "UTF-8", sub = "?")),
         doi = str_to_lower(str_remove_all(str_remove(citation_doi, "^https?://(dx\\.)?doi.org/"), "\\s")))
cat("VA rows:", nrow(va), "; columns:", ncol(va), "\n")
cat("columns naming huts, deterrence, exophily, blood-feeding inhibition or hut mortality:",
    sum(str_detect(names(va), regex("hut|deterr|exophil|inhibit|bfi|killing", ignore_case = TRUE))), "\n")
cat("test_protocol values:", paste(sort(unique(na.omit(va$test_protocol))), collapse = "; "), "\n")
papers <- read_csv("dual_ai_eht_comparisons.csv", show_col_types = FALSE) %>% distinct(key, doi) %>%
  bind_rows(tibble(key = c("mbewe2022", "ogutu2024"), doi = c("10.1186/s13071-022-05454-w", "10.1186/s12936-024-05157-w"))) %>%
  mutate(doi = str_to_lower(doi))
rows <- va %>% inner_join(papers, by = "doi") %>%
  transmute(key, va_row, source_id, doi, country, site, latitude_1, longitude_1, year_start, month_start, year_end, month_end, species,
            adult_data, larval_data, pheno_data, geno_data, sampling_occurrence_1, generation, test_protocol, insecticide_tested,
            concentration_percent, intensity_multiplier, synergist_tested, mosquitoes_tested_n, mosquitoes_dead_n, percent_mortality)
write_csv(rows, "va_rows_from_eht_papers.csv")
print(rows %>% group_by(key) %>% summarise(va_rows = n(), bioassay_rows = sum(!is.na(test_protocol)),
                                          with_n_tested = sum(!is.na(mosquitoes_tested_n)), with_n_dead = sum(!is.na(mosquitoes_dead_n))))
cat("papers in this set with no VA rows:", paste(setdiff(papers$key, rows$key), collapse = ", "), "\n")
b <- va %>% filter(!is.na(test_protocol))
cat("VA bioassay rows:", nrow(b), "; from 2024-25 publications:", sum(b$publication_year %in% 2024:2025, na.rm = TRUE),
    "; with n dead:", sum(!is.na(b$mosquitoes_dead_n)), "; chlorfenapyr:", sum(b$insecticide_tested == "chlorfenapyr", na.rm = TRUE), "\n")
