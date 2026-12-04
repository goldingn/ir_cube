# Arms of the two Lissenden et al. 2025 trials that have both a full IG2 and a full Interceptor LN arm,
# summed from the published per-night dataset (Additional file 2)
suppressMessages(library(tidyverse))
d <- read_csv("lit/supp/lissenden2025/12936_2025_5264_MOESM2_ESM.csv", show_col_types = FALSE)
arms <- d %>%
  filter(study %in% c("CSRS IG2", "NIMR IG2"), treatment %in% c("fully treated", "untreated")) %>%
  group_by(study, Huttype, Mosquito, host, ITNAI, treatment) %>%
  summarise(n_total = sum(total), n_dead_24h = sum(dead_24), n_dead_72h = sum(dead_72),
            nights = n_distinct(day), .groups = "drop") %>%
  transmute(key = "lissenden2025", first_author = "Lissenden", pub_year = 2025, doi = "10.1186/s12936-025-05264-2",
            trial_id = study,
            country = if_else(study == "CSRS IG2", "Cote d'Ivoire", "Tanzania"),
            site = if_else(study == "CSRS IG2", "Tiassale", "Misungwi"),
            latitude = NA, longitude = NA, coord_source = NA,
            trial_start = if_else(study == "CSRS IG2", "2021-09", "2021-10"),
            trial_end = if_else(study == "CSRS IG2", "2022-03", "2022-03"),
            hut_design = if_else(Huttype == "West", "West African", "East African"), host,
            species = paste0(Mosquito, " (as labelled in dataset)"),
            net_label = ITNAI,
            net_product = recode(ITNAI, "Interceptor G2" = "Interceptor G2", "Interceptor LN" = "Interceptor", "untreated" = "untreated"),
            net_class = recode(ITNAI, "Interceptor G2" = "pyrethroid-pyrrole", "Interceptor LN" = "pyrethroid-only", "untreated" = "untreated"),
            insecticides = recode(ITNAI, "Interceptor G2" = "alpha-cypermethrin 100 mg/m2 + chlorfenapyr 200 mg/m2",
                                  "Interceptor LN" = "alpha-cypermethrin 200 mg/m2", "untreated" = "none"),
            wash_status = "unwashed", n_washes_or_months = "0 (assumed: paper does not mention washing)",
            n_total, n_dead_24h, n_dead_72h,
            mort_24h_pct = round(100 * n_dead_24h / n_total, 1), mort_72h_pct = round(100 * n_dead_72h / n_total, 1),
            counts_source = "Additional file 2 (per-night dataset) summed by study x treatment",
            counts_exact = TRUE,
            notes = paste0(nights, " collection days in dataset; dataset Location column reads ", 
                           if_else(study == "NIMR IG2", "'CSRS' for this NIMR trial (label error in file)", "CSRS")))
write_csv(arms, "extract/lissenden2025_arms.csv")
print(arms %>% select(trial_id, net_product, n_total, n_dead_24h, n_dead_72h, mort_72h_pct, notes))
