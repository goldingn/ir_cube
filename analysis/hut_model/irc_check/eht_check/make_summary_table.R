# The compact table: primary year and coordinates per EHT row, with the
# judgement of whether the EHT's own bioassay is in our data (read off
# eht_matches.csv by hand). Mortalities in %.
suppressMessages(library(tidyverse))
own <- tribble(
  ~row_id, ~own_bioassay_in_data,
  "T33_delta", "no (Bayili 2019 at VK, 2016, is another study)",
  "T33_perm", "no",
  "T7_lambda", "yes, same counts (Ketoh 2018, 2013)",
  "T7_perm", "yes, same counts",
  "T7_delta", "yes, same counts",
  "T17_18_delta", "yes, same counts (Ngufor 2014, VK5, 2011)",
  "T22_delta", "no (Toe 2014: 1-2/100 at VK7, 2012-13, another paper)",
  "T22_perm", "no",
  "T32_perm", "no; Darriet 1998 at Yaokoffikro 1997 has 29/99 at 1% and 28/176 at 0.25%, both outside the model (non-modal dose)",
  "T13_perm", "no",
  "T13_delta", "no",
  "T37_perm", "no",
  "T37_delta", "unclear: same counts 12/100 in Ngufor 2015 (2015), permethrin differs",
  "T15_perm", "yes (Ngufor 2017a, 8/106, 2015)",
  "T15_delta", "yes (Ngufor 2017a, 10/103, 2015)",
  "T34_perm", "as T15 (probable duplicate)",
  "T34_delta", "as T15 (probable duplicate)",
  "T8_delta", "yes but NOT modelled: Koudou 2011, 8/80, recorded at 0.50% (paper 0.05%), at 7deg11'N",
  "T16_perm", "no",
  "T23_perm", "yes, same counts (Toe 2018, Tengrela, 2014)",
  "T3_delta", "yes, same counts (Asale 2014, Asendabo, 2011)",
  "T21_perm", "no",
  "T25_lambda", "no (similar: Matowo 2017, 27/125, Lupiro 2015)",
  "T5_delta", "yes, same counts (Corbel 2010, VK7; dated 2008 in our data)",
  "T1_delta", "yes, same counts (Agossa 2014; dated 2011 in our data)",
  "T9_delta", "yes, same counts (Kweka 2017b; dated 2017 in our data)",
  "T9_perm", "yes, same counts (Kweka 2017b; dated 2017 in our data)",
  "K2014_perm", "not comparable (ball bioassay on netting)")
comparison <- read_csv("eht_comparison.csv", show_col_types = FALSE)
matches <- read_csv("eht_matches.csv", show_col_types = FALSE)
cv_own <- matches %>%
  filter(match_type < "4", !is.na(cv), cv != "") %>%
  group_by(row_id) %>%
  summarise(own_cv = first(cv), .groups = "drop")
table <- comparison %>%
  filter(variant == "primary", coord_variant == "primary") %>%
  left_join(own, by = "row_id") %>%
  left_join(cv_own, by = "row_id") %>%
  transmute(row_id, reference, station, insecticide,
            year = paste0(year, ifelse(year_source == "Nash Est", " (Nash Est)", "")),
            observed_pct = m, n, n_imputed,
            two_stage_mean_pct = round(100 * two_stage_mean, 1),
            two_stage_q025_pct = round(100 * two_stage_lower, 1),
            two_stage_q975_pct = round(100 * two_stage_upper, 1),
            dynamical_mean_pct = round(100 * dynamical_mean, 1),
            new_assay_q025_pct = round(100 * two_stage_new_assay_q025, 1),
            new_assay_q975_pct = round(100 * two_stage_new_assay_q975, 1),
            p_le = signif(two_stage_p_le, 2),
            inside_new_assay_95,
            inside_new_assay_95_dynamical,
            own_bioassay_in_data,
            own_insample_two_stage_pct = ifelse(
              grepl("^yes|^as T15|^unclear", own_bioassay_in_data) &
                !grepl("NOT modelled", own_bioassay_in_data),
              round(100 * match_insample_two_stage, 1), NA),
            own_cv = ifelse(grepl("^yes|^as T15", own_bioassay_in_data),
                            own_cv, NA),
            station10km_other_records = local10_n_records,
            station10km_pooled_pct = round(100 * local10_pooled_mortality, 1),
            station10km_insample_map_pct = round(100 * local10_insample_two_stage, 1),
            nearby50km_pooled_pct = round(100 * excl_pooled_mortality, 1),
            nearby50km_records = excl_n_records,
            note)
write_csv(table, "eht_summary_table.csv")
