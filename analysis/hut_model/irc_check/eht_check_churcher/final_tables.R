# Final tables for the Churcher 2024 fit's bioassays, after compare_records.R,
# irc_eht_analysis.R and pit_summary.R. Run from eht_check_churcher/:
#   Rscript final_tables.R
# Adds the paper checks (by hand, from the open full texts in
# churcher_check/orig/, Ngufor 2017's Additional file 1, Europe PMC) and
# writes:
#   record_comparison_final.csv  per bioassay: Nash/Churcher's entry, our
#       record, what the paper reports (test, holding time, Abbott, numbers,
#       dates), the match status, why ours is outside the model if it is, and
#       our record's in-sample map value and cross-validation scores
#   mismatches.csv  one row per mismatched field: Nash's value, ours, the
#       paper, which is right, evidence
#   all_bioassays.csv  every bioassay with the model comparison, PIT and
#       match status
#   compact_table_low.csv  the bioassays below 30% mortality
# Mortalities in %.

suppressMessages(library(tidyverse))
here <- getwd()
comparison <- read_csv("record_comparison.csv", show_col_types = FALSE)
model <- read_csv("eht_comparison.csv", show_col_types = FALSE) %>%
  filter(variant == "primary", coord_variant == "primary")
pit <- read_csv("pit_by_bioassay.csv", show_col_types = FALSE) %>%
  select(row_id, model, pit_random) %>%
  pivot_wider(names_from = model, values_from = pit_random,
              names_prefix = "pit_")

# what each paper reports about its susceptibility test ----------------------
paper <- tribble(
  ~trial, ~paper_test, ~paper_holding, ~paper_abbott, ~paper_result,
  "3", "WHO test kits", "not stated", "Abbott if control >5%", "deltamethrin 18.75% (15/80)",
  "4", "WHO cylinder, 4 x 25", "24 h", "not stated", "Malanville deltamethrin 85%, 'just prior to the trials' (Jul-Sep 2008)",
  "5", "WHO cylinder, 4 x 25", "24 h", "not stated", "VK deltamethrin 23%, just prior to the trial (Sep-Nov 2007)",
  "6", "WHO cylinder, 4 x 25", "24 h", "not stated", "Pitoa deltamethrin 70% (An. arabiensis 95%), Jul-Sep 2008",
  "7", "WHO tube test", "24 h", "not stated", "Kolokope 2013: same counts",
  "8", "WHO test tubes, 20-25 x >=4", "24 h", "not stated (controls run)", "deltamethrin 0.05% 10.6%, permethrin 0.75% 43.9%; n not given (>=80); trial Apr-Jul 2009",
  "9", "WHO kit (WHOPES)", "24 h", "Abbott if control >5%", "deltamethrin 28.8%, permethrin 29.0%; n and dates not given (received 24 Nov 2015)",
  "10", "WHO kits", "not stated", "not stated", "alpha-cypermethrin 100% (An. gambiae N=351; An. funestus N=401)",
  "11", "WHO test kits", "24 h (Table 1)", "not stated", "fully susceptible to permethrin and deltamethrin (Table 1)",
  "12", "paper not accessible", NA, NA, NA,
  "13", "WHO cylinder", "24 h", "not stated", "Cove permethrin 8%, deltamethrin 12%; n and trial dates not given",
  "14", "WHO cylinder", "24 h", "not stated", "Tiassale deltamethrin 43% of 99",
  "15", "WHO cylinder", "24 h", "control 0%", "Table S1: permethrin 8/106, deltamethrin 10/103, June-August 2015",
  "16", "paper not accessible (closed)", NA, NA, NA,
  "17/18", "WHO cylinder (test kits)", "not stated", "not stated", "VK5 deltamethrin 2% (Results print '0.5%'; Methods and Table 1 0.05%), Aug-Nov 2011",
  "21", "no wild-population susceptibility test in the main text", NA, NA, "Malanville 2011; no 22% bioassay found",
  "22", "paper not accessible", NA, NA, NA,
  "23", "paper not accessible", NA, NA, NA,
  "24", "no susceptibility test reported", NA, NA, "states An. gambiae and An. funestus 'are susceptible to pyrethroids' (ref 36; unpublished)",
  "26", "WHO papers (Tungu 2021)", "not stated", "not stated", "permethrin: An. funestus 56.7% (2015), 52.6% (2016); An. gambiae 46.7%, 43%",
  "27", "paper not accessible (abstract only)", NA, NA, "abstract: An. gambiae 'highly resistant to pyrethroids'",
  "33", "not found in the open text", NA, NA, NA,
  "34", "as trial 15 (WHOPES report of the same trial)", NA, NA, NA,
  "35", "WHO papers (Tungu 2021)", "not stated", "not stated", "permethrin: An. funestus 56.7% (2015), 52.6% (2016)",
  "36", "unpublished", NA, NA, NA,
  "37", "unpublished", NA, NA, NA)

# match status, corrected by hand where the automatic match was another paper
status_override <- tribble(
  ~row_id, ~match_status_final,
  "T16_perm", "not in our data (our Ngufor 2015 Cove profile record has the same 10/100, another paper)",
  "T34_perm", "differs (n: Nash imputed 50; same trial as T15, our Ngufor 2017a record)",
  "T34_delta", "differs (n: Nash imputed 50; same trial as T15, our Ngufor 2017a record)",
  "T37_perm", "not in our data (unpublished)",
  "T37_delta", "not in our data (unpublished)",
  "T24_delta", "differs (n, year); neither is a reported bioassay",
  "T6_delta", "not in our data (dropped: raw IR Mapper record has no year)",
  "T13_perm", "not in our data (no database has this test)",
  "T13_delta", "not in our data (no database has this test)",
  "T14_delta", "not in our data (dropped: raw Vector Atlas record has no year)",
  "T21_perm", "not in our data (no database has it; not in the paper's main text)",
  "T27_pyr", "not in our data",
  "T33_perm", "not in our data (no database has it)",
  "T33_delta", "not in our data (no database has it)",
  "T36_perm", "not in our data (unpublished)")

mismatches <- tribble(
  ~row_id, ~field, ~nash, ~ours, ~paper, ~right, ~evidence,
  "T4_delta", "year", "2008", "2005", "bioassay just prior to the trial, Jul-Sep 2008", "Nash", "Corbel 2010 Methods: 'In each site ... just prior to the trials'; trials 'from July till September 2008 in Malanville and Pitoa'",
  "T5_delta", "year", "2007", "2008", "trial Sep-Nov 2007", "Nash", "Corbel 2010: 'conducted from September till November 2007 in the Vallée du Kou'",
  "T6_delta", "in our data", "70/100, 2008", "dropped (raw record has no year)", "70% Pitoa, 2008", "Nash", "IR Mapper record 3609 has no start year, so the cleaning drops it ('missing a field')",
  "T8_delta", "concentration", "0.05%", "0.50% (so outside the model)", "0.05% deltamethrin papers", "Nash", "Koudou 2011 Methods: 'papers impregnated with 0.05% deltamethrin, 0.75% permethrin and 4% DDT'",
  "T8_delta", "n", "50 (imputed)", "80", "not given; batches of 20-25, at least 4 replicates", "ours (paper bound >= 80)", "Koudou 2011 Methods",
  "T8_perm", "n", "50 (imputed)", "80", "not given; at least 80", "ours", "Koudou 2011 Methods",
  "T8_delta", "coordinates", "Yaokoffikro (no coordinates)", "7.183N, 5.017W (Koffi 2012's printed 7°11'N)", "no coordinates", "unclear; probably 7°41'N", "Koffi 2012 prints 7°11'N for a suburb of Bouaké (7°41'N); Tchicaya 2014: 35 km S of M'Bé (7.97N)",
  "T9_perm", "year", "2013 (Nash Est)", "2017", "no dates; received 24 Nov 2015", "neither verifiable; ours wrong (after submission)", "Kweka 2017 article history",
  "T9_delta", "year", "2013 (Nash Est)", "2017", "no dates; received 24 Nov 2015", "neither verifiable; ours wrong (after submission)", "Kweka 2017 article history",
  "T9_perm", "site", "Lower Moshi KCMUCo station", "Lower Moshi, -3.532, 37.429 (22 km away)", "huts in Mabogini village; no coordinates", "minor", "Kweka 2017 Study site",
  "T11_perm", "coordinates", "Zeneti 5°13'S 38°39'E", "-5.13, 38.39 (30 km away)", "Zeneti 5°13'S 38°39'E (Tungu 2010, Malima 2013)", "Nash (ours reads the DMS digits as decimal)", "Tungu 2010 and Malima 2013 Methods",
  "T11_delta", "coordinates", "Zeneti 5°13'S 38°39'E", "-5.13, 38.39 (30 km away)", "Zeneti 5°13'S 38°39'E", "Nash", "as above",
  "T13_perm", "year", "2012 (Nash Est)", "-", "no trial dates; received 25 Aug 2016", "unverifiable", "N'Guessan 2016; the Cove station's published monitoring starts Dec 2013 (Ngufor 2015)",
  "T13_delta", "n", "50 (imputed)", "-", "not given", "-", "N'Guessan 2016 Results: 'Percentage mortality was 8% and 12%'",
  "T15_perm", "n", "100", "106", "8/106", "ours", "Ngufor 2017 Additional file 1, Table S1 (June-August 2015)",
  "T15_delta", "n", "100", "103", "10/103", "ours", "Ngufor 2017 Table S1",
  "T14_delta", "in our data", "43/99, 2012 (Nash Est)", "dropped (raw record has no year)", "43% of 99; received Jul 2014", "Nash on counts; year unverifiable", "Ngufor 2014 Malar J Table 1",
  "T16_perm", "year", "2010 (Nash Est)", "-", "paper closed", "unverifiable", "Ngufor 2016 Sci Transl Med not open",
  "T21_perm", "bioassay", "22/100 permethrin", "-", "no wild-population susceptibility test in the main text", "unverified (Nash)", "Pennetier 2013: Malanville trial 18 Sep-10 Dec 2011; 22% appears only as control-hut exophily",
  "T22_perm", "coordinates", "VK5 4°25'W 11°24'N", "11.650, -4.683 (40 km NW)", "paper not accessible", "probably Nash (VK5 per Ngufor 2014b)", "Ngufor 2014b: VK5 at 4°25'W 11°24'N",
  "T22_delta", "coordinates", "VK5 4°25'W 11°24'N", "11.650, -4.683 (40 km NW)", "paper not accessible", "probably Nash", "as above",
  "T24_delta", "bioassay", "50/50 (n imputed), 2008", "100/100, 2010", "no susceptibility test reported; trial Jul-Oct 2008", "neither (a statement, not a test)", "Tungu 2010: 'The An. gambiae and An. funestus are susceptible to pyrethroids' [36]",
  "T27_pyr", "bioassay", "'pyrethroid' 50/50 (n imputed), 2000", "-", "abstract: An. gambiae 'highly resistant to pyrethroids'", "Nash doubtful", "Guillet 2001 abstract (Europe PMC)",
  "T37_perm", "values", "8/100", "-", "unpublished", "unverifiable", "identical to N'Guessan 2016's Cove result (8% permethrin, 12% deltamethrin)",
  "T37_delta", "values", "12/100", "-", "unpublished", "unverifiable", "identical to N'Guessan 2016 (12%) and our Ngufor 2015 record (12/100)")
write_csv(mismatches, "mismatches.csv")

# our record's in-sample map and cross-validation scores --------------------
setwd(file.path(here, "..", "work"))
suppressMessages({
  source("R/validation_scoring.R")
})
mask <- terra::rast("data/clean/raster_mask.tif")
records <- readRDS("data/clean/all_gambiae_complex_data.RDS") %>%
  mutate(data_row = row_number(),
         cell = terra::cellFromXY(mask, cbind(longitude, latitude)))
in_sample <- read_csv("outputs/full_fit_maps_at_assays.csv",
                      show_col_types = FALSE)
cv <- read_csv("outputs/cv_scores.csv", show_col_types = FALSE) %>%
  filter(model == "two_stage") %>%
  mutate(experiment = ifelse(experiment == "temporal_forecasting",
                             paste0(experiment, "_", fold), experiment))
setwd(here)
ours <- records %>%
  filter(data_row %in% comparison$data_row) %>%
  left_join(in_sample, by = c("cell", "year", "insecticide_type")) %>%
  select(data_row, cell, year, insecticide_type, died, mosquito_number, study,
         insample_two_stage = two_stage) %>%
  left_join(cv %>%
              group_by(cell, year, insecticide_type, died, mosquito_number,
                       study, experiment) %>%
              summarise(cv_map = first(map), cv_pit = first(pit),
                        .groups = "drop") %>%
              group_by(cell, year, insecticide_type, died, mosquito_number,
                       study) %>%
              summarise(our_cv = paste(sprintf("%s: map %.0f%%, PIT %.2f",
                                               experiment, 100 * cv_map,
                                               cv_pit), collapse = "; "),
                        .groups = "drop"),
            by = c("cell", "year", "insecticide_type", "died",
                   "mosquito_number", "study")) %>%
  select(data_row, insample_two_stage, our_cv)

final <- comparison %>%
  left_join(status_override, by = "row_id") %>%
  mutate(match_status_final = coalesce(match_status_final, match_status),
         # an override to 'not in our data' drops the automatic match
         keep_ours = !grepl("^not in our data", match_status_final)) %>%
  left_join(paper, by = "trial") %>%
  left_join(ours, by = "data_row") %>%
  mutate(across(c(insample_two_stage, our_cv), ~ ifelse(keep_ours & in_model %in% TRUE, .x, NA)),
         why_not_modelled = ifelse(keep_ours, why_not_modelled, NA))
write_csv(final %>%
            mutate(nash_test = "WHO (Bioassay_type)") %>%
            select(row_id, trial, reference, station, species,
                   bioassay_insecticide, conc, n, n_imputed, died, m, year,
                   year_source, nash_test, match_status_final,
                   our_study, our_source, our_record_id, our_site,
                   our_latitude, our_longitude, distance_km, our_year_start,
                   our_year_end, our_month, our_insecticide,
                   our_concentration, our_test_type, our_species, our_n,
                   our_died, our_mortality, in_model, why_not_modelled,
                   insample_two_stage, our_cv, paper_test, paper_holding,
                   paper_abbott, paper_result, flags),
          "record_comparison_final.csv")

all <- model %>%
  select(row_id, station, insecticide, year, year_source, n, n_imputed, m,
         comparable, two_stage_mean, two_stage_lower, two_stage_upper,
         dynamical_mean, two_stage_new_assay_q025, two_stage_new_assay_q975,
         inside_new_assay_95, inside_new_assay_95_dynamical, local10_n_records,
         local10_pooled_mortality) %>%
  left_join(pit, by = "row_id") %>%
  left_join(final %>% select(row_id, trial, reference, match_status_final,
                             in_model, why_not_modelled, insample_two_stage,
                             our_cv), by = "row_id") %>%
  mutate(across(c(two_stage_mean, two_stage_lower, two_stage_upper,
                  dynamical_mean, two_stage_new_assay_q025,
                  two_stage_new_assay_q975, insample_two_stage,
                  local10_pooled_mortality), ~ round(100 * .x, 1)),
         across(starts_with("pit_"), ~ round(.x, 3))) %>%
  relocate(trial, reference, .after = row_id)
write_csv(all, "all_bioassays.csv")
write_csv(all %>% filter(m < 30) %>% arrange(m), "compact_table_low.csv")
cat(sprintf("wrote %i mismatches, %i bioassays, %i below 30%%\n",
            nrow(mismatches), nrow(all), sum(all$m < 30)))
print(table(sub(" \\(.*", "", final$match_status_final)))
