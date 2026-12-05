# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# Hut mortality of field-aged (household-used) nets relative to new nets of the same product, for dual-AI
# (Interceptor G2), PBO (PermaNet 3.0, Olyset Plus) and pyrethroid-only (Interceptor) nets in the same hut
# trials. Data already extracted for the dual-AI and PBO hut-trial sets (read only):
#   va/extract/{martin2024a,agbevo2024,syme2025,sanou2026,fagbohoun2026}_arms.csv (dual-AI and pyrethroid-only)
#   pbo/extract/{martin2024a,agbevo2024,syme2025,sovegnon2024}_arms.csv (PBO arms)
# Descriptive only: 72 h hut mortality (24 h where 72 h is not printed), Abbott-corrected for the trial's
# untreated arm, and the corrected mortality of aged nets as a share of that of new nets of the same product
# ("retained"), with 95% intervals from independent Beta(1 + dead, 1 + alive) draws for each arm.
#   Rscript durability/hut_field_aged.R   ->  durability/hut_field_aged_arms.csv, hut_field_aged_retained.csv,
#   hut_field_aged_excess.csv
suppressMessages(library(tidyverse))
D <- "/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai"
out <- file.path(D, "durability")
num <- function(x) suppressWarnings(as.numeric(x))
rd <- function(f) read_csv(f, col_types = cols(.default = col_character()), show_col_types = FALSE)
arms <- bind_rows(
  map_dfr(file.path(D, "va/extract", paste0(c("martin2024a", "agbevo2024", "syme2025", "sanou2026", "fagbohoun2026"), "_arms.csv")), rd),
  map_dfr(file.path(D, "pbo/extract", paste0(c("martin2024a", "agbevo2024", "syme2025", "sovegnon2024"), "_arms.csv")), rd) %>%
    filter(net_class == "pyrethroid-PBO")) %>%
  mutate(n = num(n_total), dead = coalesce(num(n_dead_72h), num(n_dead_24h)),
         tp = if_else(!is.na(num(n_dead_72h)), 72, 24),
         months = case_when(wash_status == "field-aged" & str_detect(n_washes_or_months, "year") ~ 12 * num(str_extract(n_washes_or_months, "^[0-9]+")),
                            wash_status == "field-aged" ~ num(str_extract(n_washes_or_months, "^[0-9]+")),
                            wash_status == "unwashed" ~ 0, TRUE ~ NA_real_),
         product = case_when(str_detect(net_label, "IG2|Interceptor G2") ~ "Interceptor G2",
                             str_detect(net_label, "IG1|Interceptor") ~ "Interceptor",
                             str_detect(net_label, "PermaNet 3|P3") ~ "PermaNet 3.0",
                             str_detect(net_label, "PermaNet 2|P2") ~ "PermaNet 2.0",
                             str_detect(net_label, "Olyset Plus") ~ "Olyset Plus",
                             str_detect(net_label, "MAGNet") ~ "MAGNet",
                             net_class == "untreated" ~ "untreated", TRUE ~ net_label),
         # reference group: the study (one station; rounds pooled, as Agbevo 2024 pools its new and control arms),
         # or the round for Fagbohoun 2026 (rounds 18 months apart) and the site for Sanou 2026 (two sites)
         study = key, site_lab = if_else(key %in% c("sanou2026", "fagbohoun2026"), trial_id, key),
         species = str_extract(species, "An\\. (gambiae|funestus)")) %>%
  filter(!is.na(months), !is.na(n), !is.na(dead)) %>%
  distinct(key, trial_id, species, net_label, wash_status, n_washes_or_months, .keep_all = TRUE)

# reference arms per study x site x species: untreated control pooled over rounds; new nets of each product
# pooled over rounds (Martin 2024: the t0 nets of each product, not the positive-control Interceptor, which is
# a different batch; it is kept as a separate product "Interceptor (positive control)")
arms <- arms %>% mutate(product = if_else(str_detect(net_label, "positive control"), "Interceptor (positive control)", product))
ctrl <- arms %>% filter(product == "untreated") %>% group_by(study, site_lab, species) %>%
  summarise(n_c = sum(n), dead_c = sum(dead), .groups = "drop")
new <- arms %>% filter(months == 0, product != "untreated") %>% group_by(study, site_lab, species, product) %>%
  summarise(n_0 = sum(n), dead_0 = sum(dead), .groups = "drop")
aged <- arms %>% filter(months > 0) %>% group_by(study, site_lab, species, product, net_class, months) %>%
  summarise(n_t = sum(n), dead_t = sum(dead), tp = first(tp), .groups = "drop")
# Martin 2024: the new Interceptor reference for the field-aged Interceptor is the t0 nets of arm 4 (same batch)
tab <- aged %>% left_join(new, by = c("study", "site_lab", "species", "product")) %>%
  left_join(ctrl, by = c("study", "site_lab", "species"))

set.seed(1)
nd <- 4000
draw <- function(d, n) rbeta(nd, 1 + d, 1 + n - d)
retained <- function(dt, nt, d0, n0, dc, nc) {
  if (any(is.na(c(dt, nt, d0, n0)))) return(c(NA, NA, NA))
  pc <- if (is.na(nc)) rep(0, nd) else draw(dc, nc)
  r <- ((draw(dt, nt) - pc) / (1 - pc)) / ((draw(d0, n0) - pc) / (1 - pc))
  unname(quantile(r, c(0.5, 0.025, 0.975)))
}
res <- tab %>% mutate(q = pmap(list(dead_t, n_t, dead_0, n_0, dead_c, n_c), retained),
                      retained_median = map_dbl(q, 1), retained_lo = map_dbl(q, 2), retained_hi = map_dbl(q, 3),
                      mort_t = round(100 * dead_t / n_t, 1), mort_0 = round(100 * dead_0 / n_0, 1), mort_c = round(100 * dead_c / n_c, 1),
                      across(starts_with("retained"), ~ round(.x, 2))) %>%
  select(-q) %>% arrange(net_class, product, study, site_lab, species, months)

# excess over the pyrethroid-only Interceptor of the same study, species and age (the field-aged Interceptor for aged
# nets, the new Interceptor for new nets), as a share of that excess when new: how much of the PBO or chlorfenapyr
# net's advantage remains after household use (field-aged Interceptor exists in Martin 2024, Agbevo 2024, Syme 2025
# and Sanou 2026)
excess_retained <- function(dt, nt, d0, n0, pt, npt, p0, np0) {
  if (any(is.na(c(dt, nt, d0, n0, pt, npt, p0, np0)))) return(c(NA, NA, NA))
  r <- (draw(dt, nt) - draw(pt, npt)) / (draw(d0, n0) - draw(p0, np0))
  unname(quantile(r, c(0.5, 0.025, 0.975)))
}
pyr_ref <- tab %>% filter(product == "Interceptor") %>% select(study, site_lab, species, months, pt = dead_t, npt = n_t, p0 = dead_0, np0 = n_0)
exc <- tab %>% filter(net_class != "pyrethroid-only") %>% inner_join(pyr_ref, by = c("study", "site_lab", "species", "months")) %>%
  mutate(q = pmap(list(dead_t, n_t, dead_0, n_0, pt, npt, p0, np0), excess_retained),
         excess_new = round(100 * (dead_0 / n_0 - p0 / np0), 1), excess_aged = round(100 * (dead_t / n_t - pt / npt), 1),
         excess_retained_median = round(map_dbl(q, 1), 2), excess_retained_lo = round(map_dbl(q, 2), 2), excess_retained_hi = round(map_dbl(q, 3), 2)) %>%
  select(study, site_lab, species, product, net_class, months, excess_new, excess_aged, starts_with("excess_retained"))
write_csv(exc, file.path(out, "hut_field_aged_excess.csv"))
print(exc, n = 50, width = 200)

write_csv(arms %>% select(key, trial_id, site, species, net_label, product, net_class, wash_status, months, n, dead, tp, counts_source),
          file.path(out, "hut_field_aged_arms.csv"))
write_csv(res, file.path(out, "hut_field_aged_retained.csv"))
print(res %>% select(study, site_lab, species, product, months, n_t, mort_t, n_0, mort_0, mort_c, retained_median, retained_lo, retained_hi), n = 100, width = 200)
