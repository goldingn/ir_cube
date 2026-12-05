# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# Build per-arm bioassay vs EHT data tables from the published supplements.
# Sources (downloaded via Europe PMC supplementaryFiles):
#   papers/nash_supp/mmc2.xlsx          Nash et al. 2021, Supplementary file 2 (Database A1)
#   papers/churcher2024_supp/mmc2.xlsx  Churcher et al. 2024, appendix 2 ("Data 1 mortality Nash update")
#   papers/churcher2016_supp/elife-16090-fig2-data2.xlsx  Churcher et al. 2016, Figure 2 source data 2 (M1)
library(readxl)

setwd("/home/nick/ir_cube_checks/2026-11-30_epi_impact/churcher_check")

# ---- Nash et al. 2021 Database A1 ----
nash <- as.data.frame(read_excel("papers/nash_supp/mmc2.xlsx", sheet = "Data"))
refs <- as.data.frame(read_excel("papers/nash_supp/mmc2.xlsx", sheet = "References", skip = 2))
refs <- refs[!is.na(refs$`Trial Code`) & grepl("^[0-9]+$", refs$`Trial Code`), ]
refs$Trial_code <- as.numeric(refs$`Trial Code`)
nash$row_in_source <- seq_len(nrow(nash)) + 1  # spreadsheet row (header is row 1)
nash <- merge(nash, refs[, c("Trial_code", "Author", "Year", "Title", "Reference link", "Notes")],
              by = "Trial_code", all.x = TRUE, sort = FALSE)
names(nash)[names(nash) == "Author"] <- "ref_author"
names(nash)[names(nash) == "Year"] <- "ref_year"
names(nash)[names(nash) == "Title"] <- "ref_title"
names(nash)[names(nash) == "Reference link"] <- "ref_link"
names(nash)[names(nash) == "Notes"] <- "ref_notes"
for (v in c("Bioassay_N_tested", "Bioassay_N_dead", "Bioassay_mort", "N_total", "N_dead",
            "Perc_dead", "Est_Start")) nash[[v]] <- as.numeric(nash[[v]])

# Churcher et al. 2024 appendix 2, sheet "Data 1 mortality Nash update"
c24 <- as.data.frame(read_excel("papers/churcher2024_supp/mmc2.xlsx",
                                sheet = "Data 1 mortality Nash update"))
names(c24)[1] <- "c24_study_label"
c24 <- c24[!is.na(c24$Trial_code), ]
common <- c("Trial_code", "Net", "Bioassay_N_tested", "Bioassay_N_dead", "Bioassay_insecticide",
            "N_total", "N_dead", "Site")
key <- function(d) do.call(paste, c(lapply(d[, common], function(x) trimws(as.character(x))), sep = "|"))
nash$in_churcher2024_data1 <- key(nash) %in% key(c24)

# product list quoted in Churcher et al. 2024 appendix 1 section 1.2
who_products <- c("Olyset Net", "Interceptor", "PermaNet 2.0", "MiraNet", "DuraNet", "MAGNet",
                  "DawaPlus 2.0", "Yorkool", "Royal Sentry")
nash$churcher2024_listed_product <- nash$Net %in% who_products
nash$used_in_nash_fit <- nash$Hut %in% c("East", "West")
nash$candidate_churcher2024_figS1A <- nash$churcher2024_listed_product & nash$used_in_nash_fit

nash$bioassay_mortality <- nash$Bioassay_N_dead / nash$Bioassay_N_tested
nash$eht_mortality <- nash$N_dead / nash$N_total

out <- nash[, c("row_in_source", "Trial_code", "ref_author", "ref_year", "ref_title", "ref_link",
                "ref_notes", "Est_Start", "Inter_Type", "Net", "Net_insecticide", "N_washes",
                "Bioassay_type", "Bioassay_N_known", "Bioassay_N_tested", "Bioassay_N_dead",
                "Bioassay_mort", "bioassay_mortality", "Bioassay_insecticide", "conc",
                "Nights_known", "Nights_collected", "N_total", "N_dead", "Perc_dead",
                "eht_mortality", "Species", "Hut", "Country", "Site", "Control_type",
                "Control_total", "Control_dead", "Control_perc_dead", "used_in_nash_fit",
                "in_churcher2024_data1", "churcher2024_listed_product",
                "candidate_churcher2024_figS1A")]
out <- out[order(out$row_in_source), ]
write.csv(out, "data/nash2021_databaseA1_bioassay_eht.csv", row.names = FALSE, na = "")
cat("Nash rows:", nrow(out), " used in fit (East/West):", sum(out$used_in_nash_fit),
    " in C24 data1:", sum(out$in_churcher2024_data1),
    " candidate Fig S1A:", sum(out$candidate_churcher2024_figS1A), "\n")

# ---- Churcher et al. 2016 M1 ----
c16 <- as.data.frame(read_excel("papers/churcher2016_supp/elife-16090-fig2-data2.xlsx"))
c16$bioassay_mortality <- c16$Total_Dead_In_Bioassay / c16$Total_Tested_In_Bioassay
c16$eht_mortality <- c16$Total_Dead_In_Hut_Trial / c16$Total_Collected_In_Hut_Trial
# match to Nash rows on identical hut counts (N_total and N_dead) where possible
m <- match(paste(c16$Total_Collected_In_Hut_Trial, c16$Total_Dead_In_Hut_Trial),
           paste(nash$N_total, nash$N_dead))
c16$matched_nash_trial_code <- nash$Trial_code[m]
c16$matched_nash_ref <- paste(nash$ref_author, nash$ref_year)[m]
c16$matched_nash_ref[is.na(m)] <- NA
c16$matched_nash_site <- nash$Site[m]
write.csv(c16, "data/churcher2016_M1_bioassay_eht.csv", row.names = FALSE, na = "")
print(c16[, c("ID", "Paper_Reference", "Country", "Total_Collected_In_Hut_Trial",
              "Total_Dead_In_Hut_Trial", "matched_nash_trial_code", "matched_nash_ref",
              "matched_nash_site")])

# ---- Churcher et al. 2024 fit subset, from EllieSherrardSmith/Mosq-Net-Efficacy ----
# data/mortality_data_from_Nash2021.csv (last changed d61c4f5, 2022-04-30) and the product filter
# in "R code/Part 1 log logistic fit.R" (repo head 057ac81, 2024-07-15). The file is Nash
# Database A1 (98 rows) plus 3 rows of the unpublished trials 36 and 37.
mne <- read.csv("data/source/mosqnetefficacy_mortality_data_from_Nash2021.csv", stringsAsFactors = FALSE)
sel <- c("Olyset Net", "Interceptor", "PermaNet 2.0", "PermaNet", "MiraNet", "DuraNet", "Duranet",
         "Yahe", "MAGNet", "DawaPlus 2.0", "Yorkool", "Panda Net 2.0", "PandaNet 2.0", "Royal Sentry")
mne$in_churcher2024_fit <- mne$Hut != "Ifakara" & mne$Net %in% sel
mne$bioassay_mortality <- mne$Bioassay_N_dead / mne$Bioassay_N_tested
mne$eht_mortality <- mne$N_dead / mne$N_total
mne$in_nash_public_file <- paste(mne$Trial_code, mne$Net, mne$Bioassay_N_tested, mne$Bioassay_N_dead,
                                 mne$N_total, mne$N_dead) %in%
  paste(nash$Trial_code, nash$Net, nash$Bioassay_N_tested, nash$Bioassay_N_dead, nash$N_total, nash$N_dead)
write.csv(mne, "data/mosqnetefficacy_bioassay_eht_with_churcher2024_fit_flag.csv", row.names = FALSE, na = "")
fitkey <- with(mne[mne$in_churcher2024_fit, ], paste(Trial_code, Net, Bioassay_N_tested, Bioassay_N_dead, N_total, N_dead))
out$in_churcher2024_fit <- paste(out$Trial_code, out$Net, out$Bioassay_N_tested, out$Bioassay_N_dead,
                                 out$N_total, out$N_dead) %in% fitkey
write.csv(out, "data/nash2021_databaseA1_bioassay_eht.csv", row.names = FALSE, na = "")
cat("Churcher 2024 fit rows:", sum(mne$in_churcher2024_fit), " of which in Nash public file:",
    sum(mne$in_churcher2024_fit & mne$in_nash_public_file), "\n")
