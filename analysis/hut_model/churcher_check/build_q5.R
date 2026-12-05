# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# Q5: arms with observed bioassay mortality < 20% and 20-30%.
setwd("/home/nick/ir_cube_checks/2026-11-30_epi_impact/churcher_check")
nash <- read.csv("data/nash2021_databaseA1_bioassay_eht.csv", stringsAsFactors = FALSE)
site <- read.csv("data/trial_site_details.csv", stringsAsFactors = FALSE, check.names = FALSE)
c16 <- read.csv("data/churcher2016_M1_bioassay_eht.csv", stringsAsFactors = FALSE)

d <- merge(nash, site, by = "Trial_code", all.x = TRUE, sort = FALSE)
d$band <- cut(100 * d$bioassay_mortality, c(-Inf, 20, 30), right = FALSE,
              labels = c("<20%", "20-30%"))
q <- d[!is.na(d$band), ]
q$source_dataset <- "Nash 2021 Database A1"
q <- q[, c("band", "source_dataset", "row_in_source", "Trial_code", "ref_author", "ref_year",
           "original_paper", "Country", "Site", "site_as_named", "coordinates_as_printed",
           "coordinates_source", "Est_Start", "trial_dates_as_printed",
           "bioassay_dates_as_printed", "Net", "Inter_Type", "Bioassay_type",
           "Bioassay_insecticide", "conc", "Species", "Bioassay_N_known", "Bioassay_N_tested",
           "Bioassay_N_dead", "bioassay_mortality", "N_total", "N_dead", "eht_mortality", "Hut",
           "used_in_nash_fit", "in_churcher2024_data1", "candidate_churcher2024_figS1A")]
q <- q[order(q$band, q$bioassay_mortality, q$Trial_code), ]

# Churcher 2016 M1 rows below 30% that are not in the Nash database
c16q <- c16[100 * c16$bioassay_mortality < 30 & is.na(c16$matched_nash_trial_code), ]
c16q$band <- ifelse(100 * c16q$bioassay_mortality < 20, "<20%", "20-30%")
write.csv(q, "data/q5_low_bioassay_mortality_arms_nash.csv", row.names = FALSE, na = "")
write.csv(c16q, "data/q5_low_bioassay_mortality_arms_churcher2016_only.csv", row.names = FALSE,
          na = "")
cat("Nash rows <20%:", sum(q$band == "<20%"), " 20-30%:", sum(q$band == "20-30%"), "\n")
cat("unique EHT arms <20%:", nrow(unique(q[q$band == "<20%", c("Trial_code", "Net", "N_total", "N_dead")])), "\n")
cat("Churcher 2016-only rows:", nrow(c16q), "\n")
print(c16q[, c("ID", "Country", "Net_Tested_In_Hut_Trial", "Total_Tested_In_Bioassay",
               "Total_Dead_In_Bioassay", "Total_Collected_In_Hut_Trial", "Total_Dead_In_Hut_Trial")])

# markdown table for the report
f <- function(x, k = 1) formatC(100 * x, format = "f", digits = k)
md <- with(q, paste0("| ", band, " | ", ref_author, " ", ref_year, " (T", Trial_code, ") | ", Country,
                     " | ", ifelse(is.na(site_as_named) | site_as_named == "", Site, site_as_named),
                     " | ", ifelse(is.na(coordinates_as_printed), "", coordinates_as_printed),
                     " | ", ifelse(is.na(trial_dates_as_printed) | trial_dates_as_printed == "",
                                   "", trial_dates_as_printed),
                     " (Est_Start ", Est_Start, ") | ", Net, " | ", Bioassay_insecticide, " ", conc,
                     "% | ", Species, " | ", Bioassay_N_tested, ifelse(Bioassay_N_known == 0, "*", ""),
                     " | ", f(bioassay_mortality), " | ", N_dead, "/", N_total, " = ",
                     f(eht_mortality), " | ", Hut, ifelse(candidate_churcher2024_figS1A, " / C24", ""),
                     " |"))
writeLines(md, "data/q5_table_rows.md")

# rows of the unpublished trials 36/37 released in the Mosq-Net-Efficacy repo, below 30%
mne <- read.csv("data/mosqnetefficacy_bioassay_eht_with_churcher2024_fit_flag.csv", stringsAsFactors = FALSE)
u <- mne[!mne$in_nash_public_file & mne$bioassay_mortality < 0.3, ]
write.csv(u, "data/q5_low_bioassay_mortality_arms_unpublished_mosqnet.csv", row.names = FALSE, na = "")
print(u[, c("Trial_code", "Est_Start", "Net", "Bioassay_insecticide", "Bioassay_N_tested", "Bioassay_N_dead",
            "N_total", "N_dead", "Species", "Hut", "Site", "in_churcher2024_fit")])
