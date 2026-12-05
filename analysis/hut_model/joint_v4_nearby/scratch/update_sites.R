# sites.csv: final coordinates after the Vector Atlas / IR cube place-name cross-check (scratch/va_check.R)
suppressMessages(library(tidyverse))
s <- read_csv("sites.csv", show_col_types = FALSE)
upd <- tribble(~site, ~latitude, ~longitude, ~source, ~precision, ~what_located, ~note,
  "Akron_Benin", 6.466, 2.635, "Vector Atlas / IR Mapper place name 'Akron' (8 records at 3 points within 0.1 km)", "database geocode", "village (Porto-Novo)",
  "paper's 6°30′N 2°47′E (va/newer_pyr/txt/PMC4613873.txt) is 17 km east and inconsistent with its own text (periphery of Porto-Novo, near Lake Nokoué; Pennetier 2013): database point used",
  "GGDam_Ethopia", 7.754, 37.241, "Vector Atlas place name 'Asendabo' (modal of 94 records)", "database geocode", "village where the huts are (Asendabo)",
  "papers print only a region box (pbo/lit/txt/PMC3973027.txt), whose midpoint is 6 km away; huts are at Asendabo",
  "Magugu_Tanzania", -4.055, 35.763, "Vector Atlas / IR Mapper place name 'Magugu' (7 records)", "database geocode", "village",
  "paper's 3°53′S 35°42′E (Mahande 2018, PMC6219078) is for 'the area', 20 km away; hut location not printed",
  "NewBussa_Nigeria", 9.883, 4.517, "IR Mapper / MTM place name 'New Bussa' (6 records at 2 points within 1 km)", "database geocode", "town",
  "no coordinates in local papers; 2 IR Mapper records place New Bussa 120 km east (9.93, 5.60), discounted",
  "Yaokoffikro_Cotedivoire", NA, NA, "not established", NA, NA,
  "papers: 'near Bouaké' only; database geocodes disagree (Vector Atlas 7.18 N -5.02 E, 56 km south of Bouaké; IR Mapper 7.76 N -5.10 E; Vector Atlas 7.94 N -4.93 E): excluded")
s <- rows_update(s, upd, by = "site")
va <- read_csv("scratch/va_check_points.csv", show_col_types = FALSE)
km <- function(lat1, lon1, lat2, lon2) { r <- pi / 180
  a <- sin((lat2 - lat1) * r / 2)^2 + cos(lat1 * r) * cos(lat2 * r) * sin((lon2 - lon1) * r / 2)^2; 2 * 6371 * asin(pmin(1, sqrt(a))) }
chk <- va %>% select(-km, -s_lat, -s_lon) %>% left_join(s %>% select(site, s_lat = latitude, s_lon = longitude), by = "site") %>%
  mutate(km = km(s_lat, s_lon, latitude, longitude)) %>% filter(!is.na(km)) %>%
  group_by(site) %>% summarise(va_records = sum(n), va_median_km = round(median(rep(km, n)), 1),
                               va_names = paste(unique(name), collapse = "/"), .groups = "drop")
s <- s %>% select(-any_of(c("va_records", "va_median_km", "va_names", "va_check"))) %>% left_join(chk, by = "site") %>%
  mutate(va_check = case_when(
    is.na(latitude) ~ NA_character_,
    is.na(va_records) ~ "no Vector Atlas / IR cube record of this place name",
    site == "Misungwi_Tanzania" ~ "IR Mapper 'Misungwi' geocoded 366 km away (wrong region); paper's hut coordinates kept",
    site == "Mibellon_Cameroon" ~ "IR Mapper 'Mibellon' 106 km away, from the invalid '6°46′N 11°70′E' of Menze 2018; three hut papers' valid DMS kept",
    site == "Welamasonga_Tanzania" ~ "database has only Magu district points (median 36 km); paper's hut coordinates kept",
    site == "Mayuge_Uganda" ~ "database has only a Mayuge district point (17 km); paper's hut-village coordinates kept",
    site == "ZaKpota_Benin" ~ "database has only a Za-Kpota town point (12 km); paper's station coordinates kept",
    site == "Mabogini_Tanzania" ~ "database Mabogini points 2-22 km away (median 12); paper's village coordinates kept",
    site %in% c("Muheza_Tanzania", "Zeneti_Tanzania") ~ "agrees with 'Zeneti' (0 km); 'Muheza' town points 15 km",
    site %in% c("Akron_Benin", "GGDam_Ethopia", "Magugu_Tanzania", "NewBussa_Nigeria") ~ "database point used (see note)",
    va_median_km <= 5 ~ paste0("agrees (median ", va_median_km, " km over ", va_records, " records)"),
    TRUE ~ paste0("median ", va_median_km, " km over ", va_records, " records")))
s <- s %>% mutate(note = if_else(str_detect(site, "^churcher_dual"),
  "excluded: unpublished trial in Churcher et al. 2024, site not named; not matched to a published trial (va/dual_ai_eht_comparisons.csv: the only candidate, row 19, rejected for both Oxborough 2013 and Martin 2024a)",
  note))
write_csv(s, "sites.csv", na = "NA")
print(s %>% select(site, latitude, longitude, va_check), n = 50, width = 200)
