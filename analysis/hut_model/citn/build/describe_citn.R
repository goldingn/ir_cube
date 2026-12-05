# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# Descriptive look at whether the cITN data could support (a) a fixed inferiority of a fresh cITN relative to an
# LLIN on the logit hut-survival scale and (b) a faster decline with resistance. No model is fitted: per pair, the
# difference in logit hut survival, delta = logit(s_cITN) - logit(s_LLIN), s = 1 - dead / n (positive = the cITN
# lets more mosquitoes survive), its binomial standard error, an inverse-variance pooled mean with a
# DerSimonian-Laird between-pair SD, and each pair's site bioassay survival where the trial has one.
#   Rscript citn/build/describe_citn.R  ->  citn/describe_citn.csv
suppressMessages(library(tidyverse))
C <- "/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/citn"
lg <- function(p) log(p / (1 - p))
dpyr <- read_csv("/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/joint_v2/data_pyr.csv", show_col_types = FALSE)
tri <- read_csv(file.path(C, "data_citn_trials.csv"), show_col_types = FALSE) %>%
  mutate(bio_surv = case_when(link > 0 ~ 1 - dpyr$D_b[pmax(link, 1)] / dpyr$N_b[pmax(link, 1)],
                              !is.na(b_pct) ~ 1 - b_pct / 100),
         bio_what = case_when(link > 0 ~ paste0("data_pyr i ", link, ": ", dpyr$bioassay[pmax(link, 1)],
                                                if_else(dpyr$bioassay_n_default[pmax(link, 1)], " (Nash default n)", "")),
                              !is.na(b_pct) ~ paste(b_insecticide, b_pct, "%", b_year)))
pair <- function(n1, d1, n2, d2) {
  s1 <- (n1 - d1 + 0.5) / (n1 + 1); s2 <- (n2 - d2 + 0.5) / (n2 + 1)
  tibble(delta = lg(s2) - lg(s1), se = sqrt(1 / (n1 - d1 + 0.5) + 1 / (d1 + 0.5) + 1 / (n2 - d2 + 0.5) + 1 / (d2 + 0.5)))
}
main <- read_csv(file.path(C, "data_citn_arms.csv"), show_col_types = FALSE) %>%
  mutate(set = "fresh cITN vs unwashed LLIN", citn_age = "unwashed", p = pmap(list(n1, d1, n2, d2), pair)) %>% unnest(p)
wsh <- read_csv(file.path(C, "data_citn_washed.csv"), show_col_types = FALSE)
w_u <- wsh %>% mutate(set = "washed/aged cITN vs unwashed LLIN", citn_age = citn_washes_or_age, p = pmap(list(n1, d1, n2, d2), pair)) %>% unnest(p)
w_w <- wsh %>% filter(!is.na(n1w), !is.na(d1w)) %>%
  mutate(set = "washed/aged cITN vs washed/aged LLIN", citn_age = paste(citn_washes_or_age, "vs LLIN", pyrw_washes_or_age),
         p = pmap(list(n1w, d1w, n2, d2), pair)) %>% unnest(p)
all <- bind_rows(main %>% select(set, j, key, citn_product, citn_age, n1, d1, n2, d2, delta, se),
                 w_u %>% select(set, j, key, citn_product, citn_age, n1, d1, n2, d2, delta, se),
                 w_w %>% transmute(set, j, key, citn_product, citn_age, n1 = n1w, d1 = d1w, n2, d2, delta, se)) %>%
  left_join(tri %>% select(j, site_label, bio_surv, bio_what), by = "j") %>%
  mutate(across(c(delta, se, bio_surv), ~ round(.x, 2)))
pool <- function(d) {
  w <- 1 / d$se^2; m <- sum(w * d$delta) / sum(w); Q <- sum(w * (d$delta - m)^2); k <- nrow(d)
  tau2 <- max(0, (Q - (k - 1)) / (sum(w) - sum(w^2) / sum(w)))
  wr <- 1 / (d$se^2 + tau2); mr <- sum(wr * d$delta) / sum(wr)
  tibble(k = k, n_trials = n_distinct(d$j), fixed_mean = m, fixed_se = sqrt(1 / sum(w)), Q = Q, tau = sqrt(tau2),
         random_mean = mr, random_se = sqrt(1 / sum(wr)), median_delta = median(d$delta),
         n_with_bioassay = sum(!is.na(d$bio_surv)), cor_delta_bio_surv = if (sum(!is.na(d$bio_surv)) >= 3) cor(d$delta, d$bio_surv, use = "complete.obs") else NA_real_)
}
summ <- all %>% group_by(set) %>% group_modify(~ pool(.x)) %>% ungroup() %>% mutate(across(where(is.double), ~ round(.x, 2)))
write_csv(all, file.path(C, "describe_citn.csv"))
write_csv(summ, file.path(C, "describe_citn_summary.csv"))
options(width = 220)
print(as.data.frame(all %>% mutate(citn_product = substr(citn_product, 1, 28), citn_age = substr(citn_age, 1, 30), bio_what = substr(bio_what, 1, 40))))
print(as.data.frame(summ))
