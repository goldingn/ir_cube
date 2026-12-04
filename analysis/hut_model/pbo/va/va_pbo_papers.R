# Papers in the Vector Atlas (VA) abstraction file that look like experimental hut trials of PBO nets:
# article title or notes mention huts, or a PBO net product. Writes va_hut_papers.csv (one row per paper).
suppressMessages(library(tidyverse))
va <- read_csv("data/raw/va.new.COMBINED_20261103.csv", guess_max = 20000, show_col_types = FALSE) %>%
  mutate(va_row = row_number(), across(where(is.character), ~ iconv(.x, "UTF-8", "UTF-8", sub = "?")),
         doi = str_to_lower(str_remove_all(str_remove(citation_doi, "^https?://(dx\\.)?doi.org/"), "\\s")))
txt <- function(...) str_to_lower(paste(...))
pbo_net <- "permanet ?3|olyset ?plus|veeralin|tsara ?(boost|plus)|duranet ?plus|pbo[- ]?net|pbo ?llin|pbo ?itn|pbo net|pbo-treated|piperonyl.*net|net.*piperonyl|synergist.*net|combination (llin|net)|dawaplus ?[34]"
hut <- "experimental hut|hut trial|hut study|huts\\b|\\bhut\\b|semi-field|semi field"
p <- va %>% mutate(t_title = txt(article_title), t_notes = txt(source_notes, site_notes, control_notes, bioassay_notes, occurrence_notes)) %>%
  group_by(source_id, doi, author, article_title, journal_title, publication_year) %>%
  summarise(n_rows = n(), n_bioassay = sum(!is.na(test_protocol)),
            title_hut = any(str_detect(t_title, hut)), title_pbo = any(str_detect(t_title, pbo_net)),
            notes_hut = any(str_detect(t_notes, hut)), notes_pbo = any(str_detect(t_notes, pbo_net)),
            countries = paste(sort(unique(na.omit(country))), collapse = "; "),
            sites = str_trunc(paste(sort(unique(na.omit(site))), collapse = "; "), 120), .groups = "drop") %>%
  filter(title_hut | title_pbo | notes_hut | notes_pbo) %>% arrange(publication_year)
write_csv(p, "va_hut_papers.csv")
cat("VA papers flagged:", nrow(p), "\n"); print(count(p, title_hut, title_pbo, notes_hut, notes_pbo))
