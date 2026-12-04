# Wider screen of VA paper titles: any mention of nets, LLINs, ITNs, PBO, synergists or net products.
# Writes va_net_titles.csv (one row per paper) for screening by hand.
suppressMessages(library(tidyverse))
va <- read_csv("data/raw/va.new.COMBINED_20261103.csv", guess_max = 20000, show_col_types = FALSE) %>%
  mutate(across(where(is.character), ~ iconv(.x, "UTF-8", "UTF-8", sub = "?")),
         doi = str_to_lower(str_remove_all(str_remove(citation_doi, "^https?://(dx\\.)?doi.org/"), "\\s")))
cat("VA papers (source_id):", n_distinct(va$source_id), "\n")
pat <- "\\bnets?\\b|llin|\\bitns?\\b|bednet|bed net|mosquito net|permanet|olyset|interceptor|veeralin|tsara|duranet|pbo|piperonyl|synergist|hut"
p <- va %>% group_by(source_id, doi, author, article_title, publication_year) %>%
  summarise(n_rows = n(), n_bioassay = sum(!is.na(test_protocol)), n_pbo_bioassay = sum(!is.na(synergist_tested) & str_detect(str_to_lower(synergist_tested), "pbo|piperonyl")),
            countries = paste(sort(unique(na.omit(country))), collapse = "; "), .groups = "drop") %>%
  filter(str_detect(str_to_lower(str_squish(article_title)), pat)) %>% arrange(publication_year)
write_csv(p, "va_net_titles.csv"); cat("titles matching:", nrow(p), "\n")
