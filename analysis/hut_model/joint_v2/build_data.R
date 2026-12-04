# Build the data for joint_v2.stan and churcher_ind_v2.stan.
#  Pyrethroid-only part: Churcher's 51 rows (as joint/fit_joint.R) plus the new
#   rows in new_pyr_rows.csv (built by build_new_pyr.R from extract/).
#  Dual-AI part: Churcher's 26 rows, with the published counts where a row is
#   matched to a published trial and its counts were digitised, plus the new
#   unwashed comparisons with counts in both arms (va/dual_ai_eht_comparisons.csv).
#   One trial j per pyrethroid-only arm, one arm k per dual-AI net.
# Writes data_pyr.csv, data_dual_trials.csv, data_dual_arms.csv, sites.csv, data_base.rds
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
suppressMessages(library(tidyverse))
D <- HUT
N <- file.path(HUT_CHECKS, "nash_replicate")
V <- file.path(D, "joint_v2")
owd <- setwd(file.path(N, "churcher2024_run"))
ex <- parse("R code/Part 1 log logistic fit.R"); for (i in 4:9) eval(ex[[i]])
setwd(owd)
stopifnot(nrow(mt) == 51)
n_default <- 50  # bioassay n when the paper gives only %: Nash 2021's default (their Bioassay_N_known = 0 rows)
dead_from_pct <- function(pct, n) floor(pct * n / 100 + 0.5)
group_of <- function(s) if_else(str_detect(s, regex("funestus", ignore_case = TRUE)), "funestus", "gambiae complex")

# ---- pyrethroid-only part ----
pyr_c <- mt %>% transmute(source = "Churcher 51", row_c = row_number(), trial = paste0("Nash trial ", Trial_code),
                          site_label = Site, year = Est_Start, net = Net, species = Species,
                          N_h = N_total, D_h = N_dead, hut_timepoint_h = 24,
                          N_b = Bioassay_N_tested, D_b = Bioassay_N_dead, bioassay = paste(Bioassay_type, Bioassay_insecticide, conc),
                          bioassay_n_default = Bioassay_N_known == 0, flags = NA_character_)
new_file <- file.path(V, "new_pyr_rows.csv")
pyr_n <- if (file.exists(new_file)) read_csv(new_file, show_col_types = FALSE) else pyr_c[0, ]
pyr <- bind_rows(pyr_c, pyr_n %>% mutate(source = "new")) %>% mutate(i = row_number())

# ---- dual-AI part ----
ch <- read_csv(file.path(D, "churcher2024_dual_ai_data_both_arms.csv"), show_col_types = FALSE) %>% arrange(row)
comp <- read_csv(file.path(D, "va/dual_ai_eht_comparisons.csv"), show_col_types = FALSE)
# Churcher rows matched to published comparisons: va/assemble.R's confirmed matches, plus row 16 =
# Sovegnon 2024 trial 1 (probable: same pyrethroid-only n 170 and dual-AI n 250 vs 251, the same paper's
# trial 2 is row 26, both arms 5 points lower in Churcher's, as at 24 h)
match <- c(`1` = "C015", `2` = "C053", `3` = "C056", `4` = "C079", `6` = "C081", `8` = "C069", `9` = "C071",
           `16` = "C066", `26` = "C068")
# station of each published trial, as Churcher's site labels where the station is one of theirs
station <- function(key, trial_id) case_when(
  key %in% c("agbevo2024", "fagbohoun2026", "syme2023a", "syme2023b", "syme2025", "nguessan2016", "ngufor2017") ~ "Cove_Benin",
  key == "bayili2017" ~ "VDK_BurkinaFaso", key == "camara2018" ~ "Mbe_Cotedivoire",
  key == "kibondo2022" ~ "Lupiro_Tanzania", key == "lissenden2025" & str_detect(trial_id, "CSRS") ~ "Tiassale_Cotedivoire",
  key == "lissenden2025" ~ "Misungwi_Tanzania", key == "martin2024a" ~ "Welamasonga_Tanzania",
  key == "oruni2026" ~ "Mayuge_Uganda", key == "sanou2026" & str_detect(trial_id, "Tengrela") ~ "Tengrela_BurkinaFaso",
  key == "sanou2026" ~ "Tiefora_BurkinaFaso", key == "sovegnon2024" ~ "ZaKpota_Benin", key == "tchouakui2023" ~ "Elende_Cameroon",
  key == "tungu2021" ~ "Muheza_Tanzania", key == "zahouli2023" ~ "Tiassale_Cotedivoire")
# pyrethroid-only arms of dual-AI trials that are Churcher's 51 rows (same station, same arm n and 24 h dead):
# the trial takes that row's latent bioassay survival (the row with the permethrin test, as the primary)
link_row <- c(`2` = 20, `3` = 23, `4` = 42, `5` = 49, `6` = 48, C013 = 44)

cmp <- comp %>% mutate(pyr_dead_use = coalesce(pyr_dead_72h, pyr_dead_24h),
                       pyr_tp = if_else(!is.na(pyr_dead_72h), 72, 24))
# Churcher's 26 rows
dual_c <- ch %>% mutate(cid = match[as.character(row)]) %>% left_join(cmp, by = c(cid = "comparison_id")) %>%
  transmute(source = "Churcher 26", churcher_row = row, comparison_id = cid, key, trial_id,
            counts = case_when(n_pyr_source == "public" ~ "Churcher public", !is.na(cid) ~ "published (replaces digitised)", TRUE ~ "Churcher digitised"),
            n1 = if_else(counts == "published (replaces digitised)", pyr_n, n_pyr),
            d1 = if_else(counts == "published (replaces digitised)", pyr_dead_use, d_pyr),
            pyr_tp = if_else(counts == "published (replaces digitised)", pyr_tp, NA_real_),
            n2 = if_else(counts == "published (replaces digitised)", dual_n, n), d2 = if_else(counts == "published (replaces digitised)", dual_dead, d),
            dual_product, pyr_product, species_group = coalesce(species_group, "unknown"),
            site_label = case_when(row %in% c(2, 3) ~ "Cove_Benin", row %in% c(4, 6) ~ "Muheza_Tanzania", row == 5 ~ "LowerMoshi_Tanzania",
                                   !is.na(key) ~ station(key, trial_id),
                                   # unknown sites; rows with the same pyrethroid-only counts (23, 24) are one trial
                                   TRUE ~ paste0("Churcher dual-AI row ", ave(row, n_pyr, d_pyr, FUN = min))),
            link = unname(link_row[as.character(row)]))
# new comparisons: unwashed both arms, counts in both arms, factory-treated nets, standard huts, not one of Churcher's rows
new_c <- cmp %>% filter(unwashed_both, !is.na(pyr_dead_use), !is.na(dual_dead), !comparison_id %in% match)
excluded <- new_c %>% filter(key %in% c("oxborough2013") | str_detect(trial_id, "clothwindow|netwindow")) %>%
  mutate(reason = if_else(key == "oxborough2013", "hand-treated nets (not factory-treated)", "modified hut design (window covered), not a standard hut"))
dual_n <- new_c %>% filter(!comparison_id %in% excluded$comparison_id) %>%
  transmute(source = "new", churcher_row = NA_real_, comparison_id, key, trial_id, counts = "published",
            n1 = pyr_n, d1 = pyr_dead_use, pyr_tp, n2 = dual_n, d2 = dual_dead, dual_product, pyr_product,
            species_group, site_label = station(key, trial_id), link = unname(link_row[comparison_id]))
arms <- bind_rows(dual_c, dual_n) %>% mutate(k = row_number())
stopifnot(!anyNA(arms$site_label), !anyNA(arms$n1), !anyNA(arms$d1), !anyNA(arms$n2), !anyNA(arms$d2))
# one trial per pyrethroid-only arm: arms sharing site and pyrethroid-only counts share it
arms <- arms %>% mutate(trial_key = paste(site_label, n1, d1, coalesce(key, ""), coalesce(trial_id, "")),
                        j = match(trial_key, unique(trial_key)))
# bioassays of the dual-AI trials: the primary site bioassay of va/assemble.R (diagnostic dose, no
# synergist), when its species group is the hut arm's; n = n_default when the paper gives only %
bio <- cmp %>% transmute(comparison_id, b_test = bioassay_test, b_insecticide = bioassay_insecticide, b_species = bioassay_species,
                         b_n = bioassay_n_tested, b_dead = bioassay_n_dead, b_pct = bioassay_pct_mortality, b_year = bioassay_year,
                         b_source = bioassay_source, b_source_detail = bioassay_source_detail, b_km = bioassay_km_from_trial)
trials <- arms %>% group_by(j) %>% slice(1) %>% ungroup() %>%
  select(j, source, churcher_row, comparison_id, key, trial_id, counts, site_label, species_group, n1, d1, pyr_tp, pyr_product, link) %>%
  left_join(bio, by = "comparison_id") %>%
  mutate(b_ok = !is.na(b_pct) & is.na(link) & (group_of(b_species) == group_of(species_group)),
         b_n_default = b_ok & is.na(b_n),
         N_b = if_else(b_ok, coalesce(b_n, n_default), NA_real_),
         D_b = if_else(b_ok, coalesce(b_dead, dead_from_pct(b_pct, n_default)), NA_real_),
         b_note = case_when(!is.na(link) ~ paste0("bioassay = Churcher row ", link, " (linked)"),
                            !is.na(b_pct) & !b_ok ~ paste0("bioassay species (", b_species, ") not the hut arm's: not used"),
                            b_n_default ~ paste0("n not printed: n = ", n_default, " (Nash default), dead from ", b_pct, "%"),
                            b_ok ~ "", TRUE ~ "no site bioassay"),
         # trials whose only bioassay is the same test share one latent bioassay survival
         b_key = if_else(b_ok, paste(site_label, b_test, b_insecticide, b_species, N_b, D_b, b_pct, b_year), NA_character_))
lat <- trials %>% filter(is.na(link)) %>% mutate(g = if_else(is.na(b_key), paste("own", j), b_key)) %>%
  mutate(wi = match(g, unique(g))) %>% select(j, wi)
trials <- trials %>% left_join(lat, by = "j") %>% mutate(wi = coalesce(wi, 0L), link = coalesce(as.integer(link), 0L))
stopifnot(all((trials$link > 0) + (trials$wi > 0) == 1))

# ---- sites: Churcher's (with bioassays), then new ones with a bioassay, then the rest ----
site_c <- unique(data.frame(site_label = mt$Site, idx = data_list_MT$site)) %>% arrange(idx)
stopifnot(all(site_c$idx == seq_len(nrow(site_c))))
with_b <- unique(c(pyr$site_label[pyr$source == "new"], trials$site_label[trials$b_ok]))
sites <- tibble(site_label = c(site_c$site_label, setdiff(with_b, site_c$site_label),
                               setdiff(unique(trials$site_label), c(site_c$site_label, with_b)))) %>%
  mutate(site = row_number(), has_bioassay = site_label %in% c(site_c$site_label, with_b))
nsite_b <- sum(sites$has_bioassay); stopifnot(all(sites$has_bioassay[seq_len(nsite_b)]))
pyr <- pyr %>% left_join(sites %>% select(site_label, site), by = "site_label")
trials <- trials %>% left_join(sites %>% select(site_label, site), by = "site_label")
stopifnot(all(pyr$site <= nsite_b), all(trials$site[trials$b_ok] <= nsite_b),
          all(pyr$site[trials$link[trials$link > 0]] == trials$site[trials$link > 0]))
wtab <- trials %>% filter(wi > 0, b_ok) %>% group_by(wi) %>% slice(1) %>% ungroup() %>% arrange(wi)

data_base <- list(S = nrow(pyr), N_b = pyr$N_b, N_h = pyr$N_h, X_b = pyr$N_b - pyr$D_b, X_h = pyr$N_h - pyr$D_h,
                  nsite = nrow(sites), nsite_b = nsite_b, site = pyr$site,
                  J = nrow(trials), n1 = trials$n1, y1 = trials$n1 - trials$d1, site_j = trials$site, link = trials$link,
                  W = max(trials$wi), wi = trials$wi, Wb = nrow(wtab), wb = wtab$wi, N_bw = wtab$N_b, X_bw = wtab$N_b - wtab$D_b,
                  site_w = wtab$site,
                  K = nrow(arms), trial_k = arms$j, n2 = arms$n2, y2 = arms$n2 - arms$d2,
                  # Churcher's independent model counts deaths
                  d1 = trials$d1, d2 = arms$d2)
saveRDS(data_base, file.path(V, "data_base.rds"))
write_csv(pyr, file.path(V, "data_pyr.csv"))
write_csv(trials, file.path(V, "data_dual_trials.csv"))
write_csv(arms %>% select(k, j, source, churcher_row, comparison_id, key, trial_id, counts, site_label, n1, d1, pyr_tp, n2, d2, dual_product, pyr_product),
          file.path(V, "data_dual_arms.csv"))
write_csv(sites, file.path(V, "sites.csv"))
write_csv(excluded %>% select(comparison_id, key, trial_id, reason), file.path(V, "data_dual_excluded.csv"))
cat("pyrethroid-only rows:", nrow(pyr), "(new", sum(pyr$source == "new"), ")  sites:", nrow(sites), "(with bioassay", nsite_b, ")\n")
cat("dual-AI trials:", nrow(trials), " arms:", nrow(arms), " linked:", sum(trials$link > 0),
    " own latent bioassay survivals:", max(trials$wi), " with a bioassay:", nrow(wtab),
    " trials with a bioassay (incl. linked):", sum(trials$b_ok | trials$link > 0), "\n")
