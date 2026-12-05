# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# look up hut-site place names in the local Vector Atlas download and the IR cube records
suppressMessages(library(tidyverse))
va <- read_csv("/home/nick/Dropbox/github/ir_cube/data/raw/1_standard-WHO-susc-test_complex-subgroup.csv",
               show_col_types = FALSE, guess_max = 20000) %>%
  transmute(source = "VA raw", country = Country, name = `Site name`, latitude = Latitude, longitude = Longitude,
            admin = `Admin level`) %>% mutate(across(c(name, latitude, longitude, country), ~ iconv(.x, "latin1", "UTF-8")), latitude = suppressWarnings(as.numeric(str_remove_all(latitude, "[^0-9.-]"))), longitude = suppressWarnings(as.numeric(str_remove_all(longitude, "[^0-9.-]"))))
ir <- readRDS(file.path("/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/joint_v4_nearby", "ircube_pyrethroid_bioassays_raw.rds")) %>%
  transmute(source = paste("IR cube", database), country = country_name, name = site, latitude, longitude, admin = NA)
allp <- bind_rows(va, ir) %>% filter(!is.na(latitude))
pats <- c(Akron = "akron", Cove = "cov[eèé]", Elende = "elende", GGDam = "gilgel|asendabo|gibe", Kolokope = "kolokop",
          LowerMoshi = "lower moshi|pasua|kcmuco", Lupiro = "lupiro", Mabogini = "mabogini", Magugu = "magugu",
          Malanville = "malanville", Mayuge = "mayuge|kigandalo", Mbe = "m'? ?b[eé]$|m’b[eé]|m'b[eé] ", Mibellon = "mibellon",
          Misungwi = "mwagagala|misungwi", Muheza = "muheza|zeneti", Pitoa = "pitoa", Tengrela = "tengrela",
          Tiassale = "tiassal", Tiefora = "ti[eé]fora", VDK = "vall[eé]e du kou|valley du kou|vk ?[0-9]|kou valley",
          Welamasonga = "welamasonga|magu", ZaKpota = "za-?kpota|ganhoua", NewBussa = "bussa|kainji", Yaokoffikro = "yaokoffi|bouak")
res <- imap_dfr(pats, function(p, s) allp %>% filter(str_detect(tolower(name), p)) %>%
  group_by(source, name, latitude = round(latitude, 4), longitude = round(longitude, 4)) %>% summarise(n = n(), .groups = "drop") %>%
  mutate(site = s))
options(width = 200)
print(res %>% arrange(site, desc(n)) %>% select(site, source, name, latitude, longitude, n), n = 400)
write_csv(res, "/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/joint_v4_nearby/scratch/va_name_hits.csv")
