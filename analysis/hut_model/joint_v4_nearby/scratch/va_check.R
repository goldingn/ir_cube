# Cross-check of hut-site coordinates against place names in the local Vector Atlas download and the IR cube records
suppressMessages(library(tidyverse))
hits <- read_csv("scratch/va_name_hits.csv", show_col_types = FALSE)
names_ok <- list(
  Akron_Benin = c("akron", "akron porto novo"), Cove_Benin = c("cove", "cové", "covè"), Elende_Cameroon = "elende",
  GGDam_Ethopia = c("asendabo", "gilgel-ghibe"), Kolokope_Togo = c("kolokope", "kolokopé"),
  LowerMoshi_Tanzania = c("lower moshi", "lower moshi site 3"), Lupiro_Tanzania = "lupiro",
  Mabogini_Tanzania = c("mabogini", "mabogini village"), Magugu_Tanzania = "magugu", Malanville_Benin = "malanville",
  Mayuge_Uganda = "mayuge", Mbe_Cotedivoire = c("m'be", "m'be valley", "mbe"), Mibellon_Cameroon = "mibellon",
  Misungwi_Tanzania = c("misungwi", "mwagagala"), Muheza_Tanzania = c("muheza", "zeneti", "zeneti village", "muheza (zeneti village)"),
  Zeneti_Tanzania = c("muheza", "zeneti", "zeneti village", "muheza (zeneti village)"), Pitoa_Cameroon = c("pitoa", "pitoa site 3"),
  Tengrela_BurkinaFaso = "tengrela", Tiassale_Cotedivoire = c("tiassale", "tiassalé", "tiassalekro", "tiassalékro"),
  Tiefora_BurkinaFaso = "tiefora",
  VDK_BurkinaFaso = c("vallee du kou", "vk7", "vk5", "vk1", "vk2", "vk3", "vk6", "village 7, vallee du kou", "vallee du kou 7", "vallee du kou 5", "vallee du kou 3", "bama, vallee du kou", "kou valley (vk 7)", "kou valley (vk5)", "vk5 site 3", "vk 2"),
  Welamasonga_Tanzania = c("magu", "mwanza (magu)", "magu (mwanza region)"), ZaKpota_Benin = c("za-kpota", "zakpota", "ganhoua"),
  NewBussa_Nigeria = "new bussa", Yaokoffikro_Cotedivoire = "yaokoffikro")
km <- function(lat1, lon1, lat2, lon2) { r <- pi / 180
  a <- sin((lat2 - lat1) * r / 2)^2 + cos(lat1 * r) * cos(lat2 * r) * sin((lon2 - lon1) * r / 2)^2; 2 * 6371 * asin(pmin(1, sqrt(a))) }
sites <- read_csv("sites.csv", show_col_types = FALSE)
pts <- imap_dfr(names_ok, function(nm, s) hits %>% filter(tolower(name) %in% nm) %>% mutate(site = s)) %>%
  left_join(sites %>% select(site, s_lat = latitude, s_lon = longitude), by = "site") %>%
  mutate(km = km(s_lat, s_lon, latitude, longitude))
options(width = 220)
print(pts %>% group_by(site) %>% summarise(records = sum(n), points = n(), median_km = round(median(rep(km, n)), 1),
                                           min_km = round(min(km), 1), max_km = round(max(km), 1),
                                           modal = paste(name[which.max(n)], round(latitude[which.max(n)], 3), round(longitude[which.max(n)], 3)),
                                           .groups = "drop"), n = 50)
write_csv(pts, "scratch/va_check_points.csv")
