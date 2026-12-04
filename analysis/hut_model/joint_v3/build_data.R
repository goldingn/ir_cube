# joint_v3 data: one table of trials, one of hut arms (each physical arm once, with its 24 h and/or 72 h
# survivors), one of site bioassays (each test once), from
#   joint_v2/data_pyr.csv          Churcher et al.'s 51 pyrethroid-only rows (33 arms) + 13 newer rows
#   joint_v2/data_dual_trials.csv  dual-AI trials (comparator arms) and data_dual_arms.csv (dual-AI arms)
#   va/dual_ai_eht_comparisons.csv trial dates and the comparators' 24 h counts, where printed
#   pbo/data_pbo_trials.csv        PBO trials (comparator arms) and data_pbo_arms.csv (PBO arms)
# Rules (agreed 1 Dec 2026):
# - a hut arm enters once: arms repeated across sources (Churcher's rows repeated per bioassay insecticide,
#   comparators shared between datasets) are merged, keeping every timepoint printed;
# - each arm carries its net's pyrethroid; each bioassay its insecticide; trials get one latent bioassay
#   survival per pyrethroid needed;
# - dual-AI trials sharing one bioassay test (joint_v2's `wi` groups) share one latent trial;
# - Churcher's unpublished dual-AI rows: Interceptor G2 against Interceptor (both alpha-cypermethrin),
#   year 2017, each its own site (assumptions, flagged);
# - the one bioassay with no insecticide (Nash trial 27) is dropped; its arm stays.
suppressMessages(library(tidyverse))
D <- "/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai"
out <- file.path(D, "joint_v3")
pyrethroids <- c("permethrin", "deltamethrin", "alpha-cypermethrin", "lambda-cyhalothrin")
insecticide_of <- function(x) case_when(
  str_detect(x, regex("alpha", TRUE)) ~ "alpha-cypermethrin",
  str_detect(x, regex("lambda", TRUE)) ~ "lambda-cyhalothrin",
  str_detect(x, regex("delta", TRUE)) ~ "deltamethrin",
  str_detect(x, regex("permethrin", TRUE)) ~ "permethrin",
  TRUE ~ NA_character_)
net_pyrethroid <- function(x) case_when(
  str_detect(x, regex("olyset", TRUE)) ~ "permethrin",
  str_detect(x, regex("permanet|dawaplus|yorkool|panda|tsara", TRUE)) ~ "deltamethrin",
  str_detect(x, regex("interceptor|duranet|magnet|royal sentry|veeralin|vector guard", TRUE)) ~ "alpha-cypermethrin",
  TRUE ~ NA_character_)
rho <- read_csv("/home/nick/Dropbox/github/ir_cube/outputs/bioassay_rho_hierarchical.csv", show_col_types = FALSE) %>%
  transmute(insecticide = tolower(insecticide_type), rho)

arms <- list(); bioassays <- list(); trials <- list()
add_arm <- function(arm_id, trial, type, product, pyrethroid, n, d24 = NA, d72 = NA, comparator = NA, source) {
  arms[[length(arms) + 1]] <<- tibble(arm_id, trial, type, product, pyrethroid, n, d24, d72, comparator, source)
}

# A. pyrethroid-only rows: an arm is a (trial, net, n, dead) combination
pyr <- read_csv(file.path(D, "joint_v2/data_pyr.csv"), show_col_types = FALSE) %>% filter(source != "source") %>%
  mutate(i = row_number(), tp = coalesce(hut_timepoint_h, 24),
         arm_key = paste(trial, net, N_h, D_h), arm_id = paste0("P", match(arm_key, arm_key)))
for (a in split(pyr, pyr$arm_id)) {
  a <- a[1, ]
  add_arm(a$arm_id, a$trial, "pyrethroid", a$net, net_pyrethroid(a$net), a$N_h,
          d24 = if (a$tp == 24) a$D_h else NA, d72 = if (a$tp == 72) a$D_h else NA,
          source = paste0(a$source, ": ", a$trial))
}
trials[["pyr"]] <- pyr %>% distinct(trial, site = site_label, year)
bioassays[["pyr"]] <- pyr %>% transmute(trial, insecticide = insecticide_of(bioassay), N = N_b, D = D_b, source = paste0(source, ": ", trial))
row_arm <- pyr$arm_id; row_trial <- pyr$trial

# B. dual-AI trials: linked comparators are a pyrethroid-only row's arm; others are new arms in the `wi` trial
comp <- read_csv(file.path(D, "va/dual_ai_eht_comparisons.csv"), show_col_types = FALSE) %>%
  select(comparison_id, trial_start, trial_year_approx, pyr_n, pyr_dead_24h, pyr_dead_72h)
dt <- read_csv(file.path(D, "joint_v2/data_dual_trials.csv"), show_col_types = FALSE) %>%
  left_join(comp, by = "comparison_id") %>%
  mutate(tp = coalesce(pyr_tp, 72),
         trial = if_else(link > 0, row_trial[pmax(link, 1)], paste0("dual_w", wi)),
         year = coalesce(as.numeric(substr(trial_start, 1, 4)), trial_year_approx, b_year, 2017),
         site = if_else(is.na(trial_id) & source == "Churcher 26", paste0("churcher_dual_", churcher_row), site_label),
         product = coalesce(pyr_product, "Interceptor (assumed)"),
         arm_id = if_else(link > 0, row_arm[pmax(link, 1)], paste0("D", j)))
dual_arm_of_j <- set_names(dt$arm_id, dt$j); dual_trial_of_j <- set_names(dt$trial, dt$j)
for (r in seq_len(nrow(dt))) {
  x <- dt[r, ]
  d24 <- if (x$tp == 24) x$d1 else if (!is.na(x$pyr_dead_24h) && coalesce(x$pyr_n, -1) == x$n1) x$pyr_dead_24h else NA
  d72 <- if (x$tp == 72) x$d1 else NA
  add_arm(x$arm_id, x$trial, "pyrethroid", x$product, net_pyrethroid(x$product), x$n1, d24, d72,
          source = paste0("dual-AI ", x$source, ": ", coalesce(x$trial_id, paste("row", x$churcher_row))))
}
trials[["dual"]] <- dt %>% filter(link == 0) %>% group_by(trial) %>%
  summarise(site = first(site), year = mean(year), .groups = "drop")
bioassays[["dual"]] <- dt %>% filter(link == 0, !is.na(N_b)) %>%
  transmute(trial, insecticide = insecticide_of(b_insecticide), N = N_b, D = D_b, source = paste0("dual-AI: ", trial_id))
da <- read_csv(file.path(D, "joint_v2/data_dual_arms.csv"), show_col_types = FALSE) %>%
  mutate(product = coalesce(dual_product, "Interceptor G2 (assumed)"),
         pyrethroid = if_else(str_detect(product, regex("permanet", TRUE)), "deltamethrin", "alpha-cypermethrin"))
for (r in seq_len(nrow(da))) {
  x <- da[r, ]
  add_arm(paste0("A", x$k), dual_trial_of_j[[as.character(x$j)]], "dual", x$product, x$pyrethroid, x$n2,
          d72 = x$d2, comparator = dual_arm_of_j[[as.character(x$j)]], source = paste0("dual-AI arm ", x$k))
}

# C. PBO trials: linked comparators (pyrethroid-only row, or dual-AI trial) are those arms; others new
pt <- read_csv(file.path(D, "pbo/data_pbo_trials.csv"), show_col_types = FALSE) %>%
  mutate(arm_id = case_when(link > 0 ~ row_arm[pmax(link, 1)],
                            !is.na(dual_link) ~ unname(dual_arm_of_j[as.character(dual_link)]),
                            TRUE ~ paste0("B", j)),
         trial = case_when(link > 0 ~ row_trial[pmax(link, 1)],
                           !is.na(dual_link) ~ unname(dual_trial_of_j[as.character(dual_link)]),
                           TRUE ~ paste0("pbo_", trial_id)),
         year = coalesce(as.numeric(substr(trial_start, 1, 4)), b_year))
for (r in seq_len(nrow(pt))) {
  x <- pt[r, ]
  add_arm(x$arm_id, x$trial, "pyrethroid", x$pyr_net_label, x$pyr_pyrethroid, x$n1, x$d1_24h, x$d1_72h,
          source = paste0("PBO trial: ", x$trial_id))
}
trials[["pbo"]] <- pt %>% filter(str_starts(trial, "pbo_")) %>% group_by(trial) %>%
  summarise(site = first(site_label), year = mean(year), .groups = "drop")
bioassays[["pbo"]] <- pt %>% filter(!is.na(N_b)) %>%
  transmute(trial, insecticide = insecticide_of(b_insecticide), N = N_b, D = D_b, source = paste0("PBO: ", trial_id))
pa <- read_csv(file.path(D, "pbo/data_pbo_arms.csv"), show_col_types = FALSE)
pbo_arm_of_j <- set_names(pt$arm_id, pt$j); pbo_trial_of_j <- set_names(pt$trial, pt$j)
for (r in seq_len(nrow(pa))) {
  x <- pa[r, ]
  add_arm(paste0("Q", x$k), pbo_trial_of_j[[as.character(x$j)]], "pbo", x$pbo_product, x$pbo_pyrethroid, x$n2,
          x$d2_24h, x$d2_72h, comparator = pbo_arm_of_j[[as.character(x$j)]], source = paste0("PBO arm ", x$k))
}

# merge repeated arms: every record of one arm must agree on n and on each timepoint it prints
arms_raw <- bind_rows(arms)
conflicts <- arms_raw %>% group_by(arm_id) %>%
  summarise(n_values = n_distinct(n), d24_values = n_distinct(na.omit(d24)), d72_values = n_distinct(na.omit(d72)),
            sources = paste(unique(source), collapse = " | "), .groups = "drop") %>%
  filter(n_values > 1 | d24_values > 1 | d72_values > 1)
if (nrow(conflicts) > 0) { cat("ARM CONFLICTS:\n"); print(conflicts, width = 250) }
arms <- arms_raw %>% group_by(arm_id) %>%
  summarise(trial = first(trial), type = first(type), product = first(product), pyrethroid = first(na.omit(pyrethroid)),
            n = first(n), d24 = first(na.omit(c(d24, NA))), d72 = first(na.omit(c(d72, NA))),
            comparator = first(comparator), records = n(), sources = paste(unique(source), collapse = " | "),
            .groups = "drop")
bioassays <- bind_rows(bioassays) %>% filter(!is.na(insecticide), !is.na(N)) %>%
  distinct(trial, insecticide, N, D, .keep_all = TRUE) %>% left_join(rho, by = "insecticide")
# trials with no date printed: publication year (from the trial name) minus 2, flagged
trials <- bind_rows(trials) %>% group_by(trial) %>% summarise(site = first(site), year = mean(year, na.rm = TRUE), .groups = "drop") %>%
  mutate(year_imputed = is.na(year),
         year = coalesce(year, as.numeric(str_extract(trial, "(19|20)[0-9]{2}")) - 2))
print(trials %>% filter(year_imputed))

cat("arms:", nrow(arms), "by type:", paste(names(table(arms$type)), table(arms$type), collapse = ", "), "\n")
cat("arms with both timepoints:", sum(!is.na(arms$d24) & !is.na(arms$d72)), "; 24 h only:", sum(!is.na(arms$d24) & is.na(arms$d72)),
    "; 72 h only:", sum(is.na(arms$d24) & !is.na(arms$d72)), "\n")
cat("trials:", nrow(trials), "; sites:", n_distinct(trials$site), "; bioassays:", nrow(bioassays), "\n")
cat("bioassays per trial and insecticide > 1:\n"); print(bioassays %>% count(trial, insecticide) %>% filter(n > 1))
stopifnot(all(arms$trial %in% trials$trial), all(bioassays$trial %in% trials$trial), !any(is.na(arms$pyrethroid)),
          all(na.omit(arms$comparator) %in% arms$arm_id), !any(is.na(trials$year)))
write_csv(arms, file.path(out, "arms.csv")); write_csv(bioassays, file.path(out, "bioassays.csv"))
write_csv(trials, file.path(out, "trials.csv")); write_csv(conflicts, file.path(out, "arm_conflicts.csv"))
