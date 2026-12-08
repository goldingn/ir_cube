# The data of the hut-trial model (#75), one stage per call, in order, from the
# repository root:
#   Rscript R/prep_hut_data.R tables            the hut-trial data tables, from
#                                               the extraction and decisions
#   Rscript R/prep_hut_data.R nearby            the nearby IR cube bioassays of
#                                               the hut sites (after tables)
#   Rscript R/prep_hut_data.R model_data        the model data of the final fit
#                                               and the k-form fits
#   Rscript R/prep_hut_data.R product_weights
#       the survey weights of the products within net types (a tracked input of
#       the others: data/raw/hut_trials/survey_product_weights.csv)
# Inputs in data/raw/hut_trials/ (EX the extraction tables, DE the decisions);
# built tables in TAB, temporary/hut_model/model_data/tables/ (TAB holds
# licensed records: it stays out of git).
source("R/hut_model_functions.R")
suppressMessages(library(tidyverse))
stage <- commandArgs(TRUE)[1]
stopifnot(stage %in% c("tables", "nearby", "model_data", "product_weights"))
EX <- "data/raw/hut_trials/extraction"
DE <- "data/raw/hut_trials/decisions"
TAB <- file.path(HUT_TMP, "model_data", "tables")
pyrethroids <- c(
  "permethrin",
  "deltamethrin",
  "alpha-cypermethrin",
  "lambda-cyhalothrin"
)

# ---- data tables -------------------------------------------------------------
# The hut-trial data tables: one table of trials, one of hut arms (each physical
# arm once, with its 24 h and/or 72 h dead) and one of the trials' own bioassays
# (each test once), from the extraction tables in
# data/raw/hut_trials/extraction/ and the decisions in
# data/raw/hut_trials/decisions/; with each arm's feeding and entering counts
# and experiment block, each treated arm's product, and each trial's hut design
# and dominant species. Writes temporary/hut_model/model_data/tables/:
# trials.csv, arms.csv, bioassays.csv, product_key.csv, product_index.csv, which
# the model_data stage, the checks and the figures read.
# Needs R/functions.R (infer_sample_size()) and
# outputs/bioassay_rho_hierarchical.csv (the IR cube's bioassay overdispersion
# rho per insecticide, written by R/fig_illustrate_bioassay_variability.R; not
# in git).
#
# Sources (extraction/):
#   data_pyr.csv                pyrethroid-only arms and their trial bioassays:
#                               Churcher et al. 2024's 51 rows of the Nash et
#                               al. 2021 database, and newer trials
#   data_dual_trials.csv        dual-AI trials (the pyrethroid-only comparator
#                               arm of each), data_dual_arms.csv the dual-AI
#                               arms; dual_ai_eht_comparisons.csv trial dates
#                               and the comparators' 24 h counts
#   data_pbo_trials.csv         PBO trials (comparator arms), data_pbo_arms.csv
#                               the PBO arms
#   data_untreated_arms.csv     untreated arms; data_aged_arms.csv field-aged
#                               treated arms
#   data_bioassays_all.csv      every trial bioassay read from its source;
#                               digitised.csv figure-only bioassays
#   time_points_primary.csv, time_points_churcher.csv
#       24 h and 72 h hut counts read from the papers
# Decisions (decisions/): fulltext_*.csv (the full-text check of every source:
# values set, rows added), bioassay_audit.csv (bioassays on conditioned
# samples).
#
# Rules, in the order applied:
#  Arms
#   - a hut arm enters once: arms repeated across sources (Churcher's rows
#     repeated per bioassay insecticide, comparators shared between data sets)
#     are merged, keeping every time point printed; each arm carries its net's
#     pyrethroid
#   - Churcher's unpublished dual-AI rows: Interceptor G2 against Interceptor
#     (both alpha-cypermethrin), year 2017, each its own site
#   - Nash trial 34 is Nash trial 15 entered twice: its arms that match trial
#     15's (type, product, n) are dropped, the others move to trial 15; Nash
#     trial 36 (cow-baited) is dropped
#   - known errors: Bayili 2017 dual-AI arm (488 = 78% x 626 is the 24 h count;
#     72 h 80%, WHOPES 2017 Table 2.3); Tungu 2021 trial 1 Interceptor 72 h dead
#     34 (Table 2)
#   - 24 h / 72 h counts: dual_w13 and dual_w15 dropped (Churcher rows 19, 21:
#     Martin 2024a's mosquitoes, already in dual_w26, dual_w27); Camara 2018
#     (dual_w1) 24 h and 72 h read from Fig. 3; N'Guessan 2016 (Nash trial 13)
#     24 h = deaths at collection (S1 Table) for U13, P20; new 24 h counts for
#     arms without one; Sovegnon 2024 trial 1 (dual_w10) 72 h counts dropped
#     (holding die-off: untreated 2/325 dead by 24 h, 167/325 by 72 h), 24 h
#     kept
#   - the full-text check: values set (fulltext_set.csv) and arms added
#     (fulltext_new_arms.csv)
#  Trials
#   - year: the trial start year, else the publication year minus 2
#     (year_imputed); N'Guessan 2016 2014 (WHOPES 2017); the full-text check's
#     corrections; trials with neither arms nor bioassays dropped
#   - trials that share a bioassay test form one population, named after its
#     first trial (alphabetically), which carries the test; except Hughes 2020's
#     2018 test, which serves only the 2017 trial, and the Syme 2023b/2025 and
#     Agbevo 2024 tests, which serve dual_w20 or dual_w21 by period
#  Bioassays (WHO tube tests of the trials' own populations)
#   - every row of data_bioassays_all.csv and digitised.csv, with these
#     exceptions: bottle tests; Nash trials 34, 36; Oruni 2024's May 2023 tests
#     (3 months before the hut trial); Hughes 2020 on the 2016 trial (above);
#     tests on conditioned samples (bioassay_audit.csv verdict
#     remove_conditioned: survivors of hut or net exposure)
#   - a test serving several trials of one population enters once
#   - An. coluzzii and An. gambiae s.s. tests of one test occasion pooled (N and
#     D summed)
#   - where the source prints no result (flag not_in_source: Nash trial 33), the
#     compiled value (data_pyr.csv)
#   - where the source prints the % but not the number tested (flag
#     N_not_printed, a stated range included; for a digitised test the % read
#     from the figure): N = infer_sample_size(%) as the IR cube data preparation
#     (R/functions.R), D = round(N x % / 100)
#   - the full-text check's tests (fulltext_new_bioassays.csv), species pooled
#     as above: a test pooled with an existing row takes its place, the others
#     are appended
#   - rho: the IR cube's overdispersion of the test's insecticide
if (stage == "tables") {
  source("R/functions.R") # infer_sample_size()
  rd <- function(dir, f) read_csv(file.path(dir, f), show_col_types = FALSE)
  round_half_up <- function(x) floor(x + 0.5 + 1e-9)

  insecticide_of <- function(x) {
    case_when(
      str_detect(x, regex("alpha", TRUE)) ~ "alpha-cypermethrin",
      str_detect(x, regex("lambda", TRUE)) ~ "lambda-cyhalothrin",
      str_detect(x, regex("delta", TRUE)) ~ "deltamethrin",
      str_detect(x, regex("permethrin", TRUE)) ~ "permethrin",
      TRUE ~ NA_character_
    )
  }
  net_pyrethroid <- function(x) {
    case_when(
      str_detect(x, regex("olyset", TRUE)) ~ "permethrin",
      str_detect(
        x,
        regex("permanet|dawaplus|yorkool|panda|tsara", TRUE)
      ) ~ "deltamethrin",
      str_detect(
        x,
        regex(
          "interceptor|duranet|magnet|royal sentry|veeralin|vector guard",
          TRUE
        )
      ) ~ "alpha-cypermethrin",
      TRUE ~ NA_character_
    )
  }

  # -------------------------------------------------------------- compiled arms
  # one row per arm and source (an arm repeated across sources is merged below)
  arm_columns <- function(x) {
    select(x, arm_id, trial, type, product, pyrethroid, n, d24, d72, source)
  }
  # pyrethroid-only rows: an arm is a (trial, net, n, dead) combination
  pyr <- rd(EX, "data_pyr.csv") %>%
    filter(source != "source") %>%
    mutate(
      tp = coalesce(hut_timepoint_h, 24),
      arm_key = paste(trial, net, N_h, D_h),
      arm_id = paste0("P", match(arm_key, arm_key))
    )
  pyr_arms <- pyr %>%
    distinct(arm_id, .keep_all = TRUE) %>%
    transmute(
      arm_id,
      trial,
      type = "pyrethroid",
      product = net,
      pyrethroid = net_pyrethroid(net),
      n = N_h,
      d24 = if_else(tp == 24, D_h, NA),
      d72 = if_else(tp == 72, D_h, NA),
      source = paste0(source, ": ", trial)
    )
  trials <- list(pyr = pyr %>% distinct(trial, site = site_label, year))
  row_arm <- pyr$arm_id
  row_trial <- pyr$trial
  # dual-AI trials: a comparator linked to a pyrethroid-only row is that row's
  # arm; the others are new arms of the trial
  comp <- rd(EX, "dual_ai_eht_comparisons.csv") %>%
    select(
      comparison_id,
      trial_start,
      trial_year_approx,
      pyr_n,
      pyr_dead_24h,
      pyr_dead_72h
    )
  dt <- rd(EX, "data_dual_trials.csv") %>%
    left_join(comp, by = "comparison_id") %>%
    mutate(
      tp = coalesce(pyr_tp, 72),
      trial = if_else(link > 0, row_trial[pmax(link, 1)], paste0("dual_w", wi)),
      year = coalesce(
        as.numeric(substr(trial_start, 1, 4)),
        trial_year_approx,
        b_year,
        2017
      ),
      site = if_else(
        is.na(trial_id) & source == "Churcher 26",
        paste0("churcher_dual_", churcher_row),
        site_label
      ),
      product = coalesce(pyr_product, "Interceptor (assumed)"),
      arm_id = if_else(link > 0, row_arm[pmax(link, 1)], paste0("D", j))
    )
  dual_comparators <- dt %>%
    mutate(
      type = "pyrethroid",
      pyrethroid = net_pyrethroid(product),
      n = n1,
      d24 = case_when(
        tp == 24 ~ d1,
        !is.na(pyr_dead_24h) & coalesce(pyr_n, -1) == n1 ~ pyr_dead_24h
      ),
      d72 = if_else(tp == 72, d1, NA),
      source = paste0(
        "dual-AI ",
        source,
        ": ",
        coalesce(trial_id, paste("row", churcher_row))
      )
    ) %>%
    arm_columns()
  trials[["dual"]] <- dt %>%
    filter(link == 0) %>%
    group_by(trial) %>%
    summarise(site = first(site), year = mean(year), .groups = "drop")
  da <- rd(EX, "data_dual_arms.csv") %>%
    mutate(
      product = coalesce(dual_product, "Interceptor G2 (assumed)"),
      pyrethroid = if_else(
        str_detect(product, regex("permanet", TRUE)),
        "deltamethrin",
        "alpha-cypermethrin"
      )
    )
  dual_arms <- da %>%
    mutate(
      arm_id = paste0("A", k),
      trial = dt$trial[match(j, dt$j)],
      type = "dual",
      n = n2,
      d24 = NA,
      d72 = d2,
      source = paste0("dual-AI arm ", k)
    ) %>%
    arm_columns()
  # PBO trials: a comparator linked to a pyrethroid-only row or a dual-AI trial
  # is that arm; the others are new
  pt <- rd(EX, "data_pbo_trials.csv") %>%
    mutate(
      arm_id = case_when(
        link > 0 ~ row_arm[pmax(link, 1)],
        !is.na(dual_link) ~ dt$arm_id[match(dual_link, dt$j)],
        TRUE ~ paste0("B", j)
      ),
      trial = case_when(
        link > 0 ~ row_trial[pmax(link, 1)],
        !is.na(dual_link) ~ dt$trial[match(dual_link, dt$j)],
        TRUE ~ paste0("pbo_", trial_id)
      ),
      year = coalesce(as.numeric(substr(trial_start, 1, 4)), b_year)
    )
  pbo_comparators <- pt %>%
    mutate(
      type = "pyrethroid",
      product = pyr_net_label,
      pyrethroid = pyr_pyrethroid,
      n = n1,
      d24 = d1_24h,
      d72 = d1_72h,
      source = paste0("PBO trial: ", trial_id)
    ) %>%
    arm_columns()
  trials[["pbo"]] <- pt %>%
    filter(str_starts(trial, "pbo_")) %>%
    group_by(trial) %>%
    summarise(site = first(site_label), year = mean(year), .groups = "drop")
  pbo_arms <- rd(EX, "data_pbo_arms.csv") %>%
    mutate(
      arm_id = paste0("Q", k),
      trial = pt$trial[match(j, pt$j)],
      type = "pbo",
      product = pbo_product,
      pyrethroid = pbo_pyrethroid,
      n = n2,
      d24 = d2_24h,
      d72 = d2_72h,
      source = paste0("PBO arm ", k)
    ) %>%
    arm_columns()
  # merge repeated arms: every record of one arm must agree on n and on each
  # time point it prints
  arms_raw <- bind_rows(
    pyr_arms,
    dual_comparators,
    dual_arms,
    pbo_comparators,
    pbo_arms
  )
  stopifnot(!anyNA(arms_raw$trial))
  stopifnot(
    arms_raw %>%
      group_by(arm_id) %>%
      summarise(
        ok = n_distinct(n) == 1 &
          n_distinct(na.omit(d24)) <= 1 &
          n_distinct(na.omit(d72)) <= 1
      ) %>%
      pull(ok) %>%
      all()
  )
  arms <- arms_raw %>%
    group_by(arm_id) %>%
    summarise(
      trial = first(trial),
      type = first(type),
      product = first(product),
      pyrethroid = first(na.omit(pyrethroid)),
      n = first(n),
      d24 = first(na.omit(c(d24, NA))),
      d72 = first(na.omit(c(d72, NA))),
      sources = paste(unique(source), collapse = " | "),
      .groups = "drop"
    )
  # field-aged treated arms and untreated arms
  aged <- rd(EX, "data_aged_arms.csv")
  untreated <- rd(EX, "data_untreated_arms.csv")
  arms <- bind_rows(
    arms %>% mutate(age_years = 0),
    aged %>%
      transmute(
        arm_id,
        trial,
        type,
        product,
        pyrethroid,
        n,
        d24,
        d72,
        age_years = months / 12,
        sources = source
      ),
    untreated %>%
      transmute(
        arm_id,
        trial,
        type = "untreated",
        product,
        pyrethroid = NA_character_,
        n,
        d24,
        d72,
        age_years = 0,
        sources = source
      )
  )
  # trials with no date printed: publication year (from the trial name) minus 2
  trials <- bind_rows(trials) %>%
    group_by(trial) %>%
    summarise(
      site = first(site),
      year = mean(year, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(
      year_imputed = is.na(year),
      year = coalesce(
        year,
        as.numeric(str_extract(trial, "(19|20)[0-9]{2}")) - 2
      )
    )

  # -------------------------------------------------------------- arm decisions
  # Nash trial 34 = Nash trial 15 (Cove 2015): trial 34's arms with trial 15's
  # type, product and n are duplicates (counts derived from the WHOPES 2017
  # report's rounded %; trial 15's are Ngufor 2017's printed counts)
  a34 <- arms %>%
    filter(trial == "Nash trial 34") %>%
    left_join(
      arms %>%
        filter(trial == "Nash trial 15") %>%
        select(type, product, n, arm15 = arm_id),
      by = c("type", "product", "n"),
      relationship = "one-to-one"
    )
  arms <- arms %>%
    filter(
      !arm_id %in% a34$arm_id[!is.na(a34$arm15)],
      trial != "Nash trial 36"
    ) %>%
    mutate(trial = if_else(arm_id %in% a34$arm_id, "Nash trial 15", trial))
  trials <- trials %>% filter(!trial %in% c("Nash trial 34", "Nash trial 36"))
  # Bayili 2017 dual-AI arm: 488 = 78% (abstract) x 626 (Table 1) is the 24 h
  # count; WHOPES 2017 Table 2.3: 80% at 72 h
  k_bayili <- da %>% filter(key == "bayili2017")
  i <- which(arms$sources == paste("dual-AI arm", k_bayili$k))
  stopifnot(
    nrow(k_bayili) == 1,
    length(i) == 1,
    arms$n[i] == 626,
    is.na(arms$d24[i]),
    arms$d72[i] == 488
  )
  arms$d24[i] <- 488
  arms$d72[i] <- round_half_up(0.80 * 626)
  # Tungu 2021 trial 1 Interceptor: 72 h dead 34 (Table 2)
  i <- which(
    arms$type == "pyrethroid" & str_detect(arms$sources, "tungu2021_T1")
  )
  stopifnot(length(i) == 1, arms$d72[i] == 35)
  arms$d72[i] <- 34
  # N'Guessan 2016: Oct 2014 - Jan 2015 (WHOPES 2017 report)
  t13 <- unique(arms$trial[str_detect(
    arms$sources,
    regex("nguessan2016|N'Guessan 2016", ignore_case = TRUE)
  )])
  stopifnot(length(t13) == 1, trials$year[trials$trial == t13] == 2012)
  trials <- trials %>%
    mutate(
      year = if_else(trial == t13, 2014, year),
      year_imputed = if_else(trial == t13, FALSE, year_imputed)
    )
  # 24 h / 72 h counts read from the papers (time_points_*.csv, by arm)
  tp <- bind_rows(
    rd(EX, "time_points_primary.csv") %>%
      select(trial, arm_id, n, d_immediate, d24, d72),
    rd(EX, "time_points_churcher.csv") %>% select(trial, arm_id, n, d24, d72)
  ) %>%
    filter(!is.na(arm_id)) %>%
    rename(tp_trial = trial, tp_n = n, tp_d24 = d24, tp_d72 = d72)
  stopifnot(!anyDuplicated(tp$arm_id))
  arms <- arms %>%
    filter(!trial %in% c("dual_w13", "dual_w15")) %>%
    left_join(tp, by = "arm_id")
  chk <- arms %>%
    filter(
      !is.na(tp_n),
      trial != "dual_w1",
      !(trial == "Nash trial 13" & arm_id %in% c("U13", "P20"))
    )
  stopifnot(
    arms$n[!is.na(arms$tp_n)] == arms$tp_n[!is.na(arms$tp_n)],
    identical(chk$d72, chk$tp_d72),
    is.na(chk$d24) | coalesce(chk$d24 == chk$tp_d24, FALSE)
  )
  arms <- arms %>%
    mutate(
      d24 = case_when(
        is.na(tp_n) ~ d24,
        trial == "dual_w1" ~ tp_d24, # Camara 2018 Fig. 3
        # N'Guessan 2016 S1 Table
        trial == "Nash trial 13" & arm_id %in% c("U13", "P20") ~ d_immediate,
        TRUE ~ coalesce(d24, tp_d24)
      ),
      d72 = case_when(
        trial == "dual_w10" ~ NA_real_, # Sovegnon 2024 trial 1
        !is.na(tp_n) & trial == "dual_w1" ~ tp_d72,
        TRUE ~ d72
      )
    )
  arms <- arms %>%
    select(arm_id, trial, type, product, pyrethroid, n, d24, d72, age_years)
  # full-text check: values set, arms added (appended in order)
  set <- rd(DE, "fulltext_set.csv")
  for (r in seq_len(nrow(set))) {
    s <- set[r, ]
    if (s$table == "arms") {
      i <- which(arms$arm_id == s$key)
      stopifnot(
        length(i) == 1,
        identical(
          coalesce(as.character(arms[[s$field]][i]), "NA"),
          coalesce(s$old, "NA")
        )
      )
      arms[[s$field]][i] <- as.numeric(s$new)
    } else if (s$table == "trials") {
      i <- which(trials$trial == s$key)
      stopifnot(length(i) == 1, as.character(trials[[s$field]][i]) == s$old)
      trials[[s$field]][i] <- if (s$field == "year_imputed") {
        as.logical(s$new)
      } else {
        as.numeric(s$new)
      }
    } # (bioassays: flags only)
  }
  arms <- bind_rows(
    arms,
    rd(DE, "fulltext_new_arms.csv") %>% select(all_of(names(arms)))
  )

  # ------------------------------------------------------------------ bioassays
  # the full-text check's tests: extraction rows; the first row of a test that
  # replaces an existing one is that row
  nb <- rd(DE, "fulltext_new_bioassays.csv") %>%
    mutate(rows = map(str_split(extraction_rows, "\\+"), as.integer))
  added_rows <- setdiff(
    unlist(nb$rows),
    map_int(nb$rows[!is.na(nb$replaces)], 1)
  )
  bio <- bind_rows(
    rd(EX, "data_bioassays_all.csv") %>%
      mutate(
        from = paste("bioassays_all row", row_number()),
        pct = pct_printed
      ) %>%
      filter(!row_number() %in% added_rows),
    rd(EX, "digitised.csv") %>%
      mutate(from = paste("digitised row", row_number()), pct = pct_used)
  ) %>%
    mutate(ord = row_number(), flags = coalesce(flags, ""))
  # conditioned samples (bioassay audit)
  cond <- rd(DE, "bioassay_audit.csv") %>%
    filter(verdict == "remove_conditioned")
  stopifnot(
    sum(
      paste(bio$trial, bio$insecticide, bio$paper_id) %in%
        paste(cond$trial, cond$insecticide, cond$paper_id)
    ) ==
      nrow(cond)
  )
  bio <- bio %>%
    filter(
      !str_detect(flags, "bottle_test"),
      !trial %in% c("Nash trial 34", "Nash trial 36"),
      !(paper_id == "oruni2024" &
        coalesce(str_starts(period, "May 2023"), FALSE)),
      trial != "hughes2020_Tengrela_2016wild",
      !paste(trial, insecticide, paper_id) %in%
        paste(cond$trial, cond$insecticide, cond$paper_id)
    )
  # no result printed: the compiled value
  nis <- str_detect(bio$flags, "not_in_source") &
    !str_detect(bio$flags, "N_not_printed")
  compiled <- pyr %>%
    transmute(key = paste(trial, insecticide_of(bioassay)), N_b, D_b) %>%
    distinct()
  m <- match(paste(bio$trial, bio$insecticide)[nis], compiled$key)
  stopifnot(
    sum(nis) == 2,
    !anyNA(m),
    !anyDuplicated(compiled$key[compiled$key %in% compiled$key[m]])
  )
  bio$N[nis] <- compiled$N_b[m]
  bio$D[nis] <- compiled$D_b[m]
  # populations: trials sharing a test
  pairs <- bind_rows(
    tibble(
      a = bio$trial,
      b = str_match(bio$flags, "shared_test\\(([^)]+)\\)")[, 2]
    ),
    tibble(a = bio$trial, b = str_split(coalesce(bio$serves, ""), ";")) %>%
      unnest(b)
  ) %>%
    filter(!is.na(b), b != "", a != b) %>%
    filter(
      b != "hughes2020_Tengrela_2016wild",
      !(a %in% c("dual_w20", "dual_w21") & b %in% c("dual_w20", "dual_w21"))
    ) %>%
    transmute(lo = pmin(a, b), hi = pmax(a, b)) %>%
    distinct(a = lo, b = hi)
  # a population is a connected group of trials, named by its first trial
  group <- igraph::components(igraph::graph_from_data_frame(
    pairs,
    directed = FALSE,
    vertices = trials["trial"]
  ))$membership
  pop <- set_names(ave(names(group), group, FUN = min), names(group))
  # a test serving several trials of a population enters once
  bio <- bio %>%
    mutate(population = unname(pop[trial])) %>%
    arrange(trial) %>%
    group_by(population, paper_id, insecticide, species, N, D, period) %>%
    filter(row_number() == 1) %>%
    ungroup() %>%
    arrange(ord)
  stopifnot(bio$trial == bio$population)
  # sibling species pooled per test occasion
  pool <- function(x) {
    x %>%
      summarise(
        ord = min(ord),
        from = paste(from, collapse = " + "),
        N = sum(N),
        D = sum(D),
        .groups = "drop"
      )
  }
  sp <- str_detect(bio$flags, "species_split")
  bio <- bind_rows(
    bio %>% filter(!sp),
    bio %>%
      filter(sp) %>%
      group_by(population, trial, insecticide, paper_id, period) %>%
      pool()
  ) %>%
    arrange(ord)
  # number tested not printed
  np <- coalesce(str_detect(bio$flags, "N_not_printed"), FALSE)
  stopifnot(is.na(bio$N[np]), !is.na(bio$pct[np]))
  bio <- bio %>%
    mutate(
      N = if_else(np, infer_sample_size(pct), N),
      D = if_else(np, round(N * pct / 100), D)
    )
  # full-text check's tests: N and D summed over their extraction rows
  ext <- rd(EX, "data_bioassays_all.csv") %>% mutate(row = row_number())
  for (r in seq_len(nrow(nb))) {
    e <- ext[nb$rows[[r]], ]
    stopifnot(e$trial == nb$trial[r], e$insecticide == nb$insecticide[r])
    new <- tibble(
      trial = nb$trial[r],
      insecticide = nb$insecticide[r],
      N = sum(e$N),
      D = sum(e$D),
      paper_id = e$paper_id[1],
      from = paste("bioassays_all row", e$row, collapse = " + ")
    )
    if (is.na(nb$replaces[r])) {
      bio <- bind_rows(bio, new)
    } else {
      i <- which(bio$from == paste("bioassays_all row", e$row[1]))
      stopifnot(length(i) == 1)
      bio[i, names(new)] <- new
    }
  }
  rho <- read_csv(
    "outputs/bioassay_rho_hierarchical.csv",
    show_col_types = FALSE
  ) %>%
    transmute(insecticide = tolower(insecticide_type), rho)
  bioassays <- bio %>%
    left_join(rho, by = "insecticide") %>%
    transmute(
      trial,
      insecticide,
      N = as.integer(N),
      D = as.integer(D),
      rho,
      paper_id,
      source_rows = from
    )

  # ---------------------------------------------------------------- feeding and
  # entering per arm, from the hut-outcome extraction
  # (extraction/feeding/group_<k>_arms.csv; arms of unpublished trials have
  # none): mosquitoes collected and hut-nights (entering), blood-fed (alive +
  # dead) and its denominator (feeding). Fagbohoun 2026 S2 Table: A29 and A30
  # swapped, as their mortality (the full-text check). Not used for feeding or
  # entering (kept in mortality): U12 (Mosha 2008's control is an untreated bed
  # sheet, not a net, so not the untreated-net reference); B44, Q57 (Yewhalaw
  # 2022: the per-hut fed % may be human-blood-fed only, 19 fed against 26 in
  # the text). Experiment block: the trial, except trials pooling separate
  # experiments with their own untreated controls, nights and seasons
  # (decisions/experiment_blocks.csv); the block carries the untreated feeding
  # and entry.
  beh_cols <- c("n_collected", "hut_nights", "fed_total", "fed_denominator")
  beh <- map_dfr(
    list.files(
      file.path(EX, "feeding"),
      "^group_[1-7]_arms\\.csv$",
      full.names = TRUE
    ),
    ~ read_csv(.x, col_types = cols(.default = "c"))
  ) %>%
    select(arm_id, all_of(beh_cols)) %>%
    mutate(across(all_of(beh_cols), as.numeric))
  stopifnot(
    !anyDuplicated(beh$arm_id),
    all(beh$arm_id %in% arms$arm_id),
    beh$n_collected[beh$arm_id == "A29"] == 166
  )
  beh[match(c("A29", "A30"), beh$arm_id), beh_cols] <- beh[
    match(c("A30", "A29"), beh$arm_id),
    beh_cols
  ]
  beh[beh$arm_id %in% c("U12", "B44", "Q57"), beh_cols] <- NA
  blocks <- rd(DE, "experiment_blocks.csv")
  stopifnot(all(blocks$arm_id %in% arms$arm_id))
  arms <- arms %>%
    left_join(beh, by = "arm_id") %>%
    mutate(block = coalesce(blocks$block[match(arm_id, blocks$arm_id)], trial))

  # ------------------------------------------------------------------- products
  # each treated arm's product name mapped to one product: manufacturer and arm
  # notes stripped (text in brackets after the name, ", unwashed", " unwashed",
  # ", new, ...", " alone (no IRS)", " LN", " LLIN"); "Interceptor (G1)" and
  # "Interceptor (assumed)" are Interceptor; "Olyset" is Olyset Net;
  # "Veeralin"/"VEERALIN" one product. Brand versions stay separate (PermaNet vs
  # PermaNet 2.0, Royal Sentry vs Royal Sentry 2.0, DawaPlus 2.0 / 3.0 / 4.0):
  # different formulations. product_index.csv numbers the products (the order of
  # the fit's product effects).
  key <- arms %>%
    filter(type != "untreated") %>%
    transmute(
      arm_id,
      type,
      product_raw = product,
      product = product_raw %>%
        str_replace("^Interceptor \\((G1|assumed)\\)$", "Interceptor") %>%
        str_replace("^Interceptor G2 \\(assumed\\)$", "Interceptor G2") %>%
        str_remove(" alone \\(no IRS\\)$") %>%
        str_remove(",.*$") %>%
        str_remove(" unwashed$") %>%
        str_remove(" \\(.*$") %>%
        str_remove(" (LN|LLIN)$") %>%
        str_replace("^VEERALIN$", "Veeralin") %>%
        str_replace("^Olyset$", "Olyset Net")
    )
  idx <- rd("data/raw/hut_trials", "product_index.csv")
  stopifnot(
    all(key$product %in% idx$product),
    key %>% distinct(product, type) %>% count(product) %>% pull(n) == 1
  )

  # ---------------------------------------------------------- trials and checks
  trials <- bind_rows(
    trials %>% mutate(population = unname(pop[trial])),
    rd(DE, "fulltext_new_trials.csv") %>%
      select(trial, site, year, year_imputed, population)
  ) %>%
    filter(trial %in% c(arms$trial, bioassays$trial)) %>%
    left_join(
      rd(DE, "hut_design.csv") %>% select(trial, hut_design),
      by = "trial"
    ) %>%
    left_join(
      rd(EX, "trial_species.csv") %>% select(trial, dominant_species),
      by = "trial"
    )
  stopifnot(
    all(bioassays$trial %in% trials$trial),
    all(arms$trial %in% trials$trial),
    !anyNA(bioassays$rho),
    all(bioassays$D <= bioassays$N),
    all(bioassays$D >= 0),
    bioassays$trial == trials$population[match(bioassays$trial, trials$trial)],
    all(
      (trials %>% group_by(population) %>% summarise(s = n_distinct(site)))$s ==
        1
    ),
    !anyDuplicated(arms$arm_id),
    all(!is.na(arms$d24) | !is.na(arms$d72)),
    all(arms$d72 >= arms$d24, na.rm = TRUE),
    all(arms$n >= pmax(arms$d24, arms$d72, na.rm = TRUE)),
    all(arms$type %in% c("untreated", "pyrethroid", "pbo", "dual")),
    all(!is.na(arms$pyrethroid) | arms$type == "untreated")
  )
  write_csv(trials, file.path(TAB, "trials.csv"))
  write_csv(arms, file.path(TAB, "arms.csv"))
  write_csv(bioassays, file.path(TAB, "bioassays.csv"))
  write_csv(key, file.path(TAB, "product_key.csv"))
  write_csv(idx, file.path(TAB, "product_index.csv"))
  cat(
    "trials",
    nrow(trials),
    "populations",
    n_distinct(trials$population),
    "sites",
    n_distinct(trials$site),
    "| arms",
    nrow(arms),
    "| bioassays",
    nrow(bioassays),
    "\n"
  )
  print(count(arms, type, aged = age_years > 0))
}

# ---- nearby bioassays --------------------------------------------------------
# Nearby IR cube bioassays of the located hut sites: the pyrethroid WHO tube
# tests of the IR cube's modelled bioassay set within 25 km of a hut site and
# within 3 years of a hut population at that site. Writes
# temporary/hut_model/model_data/tables/nearby.csv (one row per bioassay, with
# its site group), which the model_data stage reads.
# Source: the IR cube's prepared bioassay data
# (data/clean/all_gambiae_complex_data.RDS, written by R/prep_bioassays.R from
# the licensed MTM, IR Mapper and Vector Atlas data, and
# data/clean/raster_mask.tif; not in git), subset as the IR cube model subsets
# it (R/bioassay_subset.R: An. gambiae complex, the modal concentration of each
# insecticide, years from 1995, cells inside the mask), restricted to
# permethrin, deltamethrin, alpha-cypermethrin and lambda-cyhalothrin. The
# output holds licensed records: it stays out of git.
# Records never used (by rid, the record's row in that pyrethroid subset;
# decisions/ is data/raw/hut_trials/decisions/):
#   decisions/nearby_own_matches.csv  copies of the trials' own bioassays
#                                     (decision "removed": same place, year,
#                                     insecticide and counts, or the same source
#                                     paper; near matches decided by hand)
#   decisions/nearby_exclusions.csv   copies of trial bioassays and other tests
#                                     of the same paper on the same population
# Each bioassay goes to the nearest located site (ties: all tied sites, equal
# weights; distances to 0.01 km); it is kept only if within 3 years of some hut
# population at its site(s).
if (stage == "nearby") {
  suppressMessages(library(terra))
  source("R/functions.R")
  source("R/bioassay_subset.R")
  IRC <- "data/clean"
  KM <- 25
  WINDOW <- 3

  cube <- subset_modelled_bioassays(
    readRDS(file.path(IRC, "all_gambiae_complex_data.RDS")),
    rast(file.path(IRC, "raster_mask.tif"))
  ) %>%
    mutate(insecticide = tolower(insecticide_type)) %>%
    filter(insecticide %in% pyrethroids) %>%
    transmute(
      rid = row_number(),
      database,
      record_id,
      study,
      latitude,
      longitude,
      cell,
      year,
      insecticide,
      N = mosquito_number,
      D = died
    )
  stopifnot(
    !anyNA(cube$N),
    !anyNA(cube$D),
    all(cube$D <= cube$N),
    all(cube$N > 0)
  )
  # records never used; their recorded year and counts guard against a change in
  # the IR cube data
  own <- read_csv(
    file.path(DE, "nearby_own_matches.csv"),
    show_col_types = FALSE
  ) %>%
    filter(decision == "removed") %>%
    distinct(rid, year = c_year, N = c_N, D = c_D)
  excl <- read_csv(
    file.path(DE, "nearby_exclusions.csv"),
    show_col_types = FALSE
  ) %>%
    select(rid, year, N, D)
  drop <- bind_rows(own, excl)
  stopifnot(identical(
    as.data.frame(
      cube[drop$rid, c("year", "N", "D")] %>%
        mutate(across(everything(), as.numeric))
    ),
    as.data.frame(
      drop %>% select(year, N, D) %>% mutate(across(everything(), as.numeric))
    )
  ))
  cube <- cube %>% filter(!rid %in% drop$rid)

  # nearest located site within KM (great-circle distance on sf's s2 sphere,
  # rounded to 0.01 km)
  sites <- read_csv(file.path(EX, "sites.csv"), show_col_types = FALSE) %>%
    filter(!is.na(latitude))
  points <- function(lon, lat) {
    sf::st_as_sf(tibble(lon, lat), coords = c("lon", "lat"), crs = 4326)
  }
  att <- sites %>%
    select(site, s_lat = latitude, s_lon = longitude) %>%
    cross_join(cube %>% select(rid, latitude, longitude)) %>%
    mutate(
      m = sf::st_distance(
        points(s_lon, s_lat),
        points(longitude, latitude),
        by_element = TRUE
      ),
      km = round(as.numeric(m) / 1000, 2)
    ) %>%
    filter(km <= KM) %>%
    group_by(rid) %>%
    filter(km == min(km)) %>%
    summarise(
      sites = list(sort(unique(site))),
      km = first(km),
      .groups = "drop"
    )
  # within WINDOW years of a hut population at its site(s) (a population's year:
  # the mean of its trials' years)
  pops <- read_csv(file.path(TAB, "trials.csv"), show_col_types = FALSE) %>%
    group_by(population) %>%
    summarise(year = mean(year), site = first(site), .groups = "drop") %>%
    filter(site %in% sites$site)
  nb <- cube %>% inner_join(att, by = "rid")
  nb <- nb[
    map2_lgl(nb$sites, nb$year, function(s, y) {
      any(abs(pops$year[pops$site %in% s] - y) <= WINDOW)
    }),
  ] %>%
    mutate(site_group = map_chr(sites, paste, collapse = ";")) %>%
    select(
      rid,
      database,
      record_id,
      study,
      cell,
      year,
      insecticide,
      N,
      D,
      km,
      site_group
    )
  write_csv(nb, file.path(TAB, "nearby.csv"))
  cat(
    "nearby bioassays",
    nrow(nb),
    "| cells",
    n_distinct(nb$cell),
    "| site groups",
    n_distinct(nb$site_group),
    "\n"
  )
}

# ---- model data --------------------------------------------------------------
# Model data of the final fit (FIT) and of the five k-form comparison fits
# (KFORM_FITS), from the tables of the tables stage and the nearby stage. Writes
# temporary/hut_model/model_data/<fit>.rds (fields:
# doc/hut_model_data_fields.md).
# The k-form fits are mortality only: PBO arms carry no likelihood
# (pbo_likelihood 0) and they have no feeding and entering fields; their k form
# is k_form.
if (stage == "model_data") {
  rd <- function(f) read_csv(file.path(TAB, f), show_col_types = FALSE)
  trials <- rd("trials.csv")
  arms <- rd("arms.csv")
  bio <- rd("bioassays.csv")
  nb <- rd("nearby.csv")
  key <- rd("product_key.csv")
  idx <- rd("product_index.csv")

  # ----------------------------------------------------------------- hut trials
  # populations: trials sharing a bioassay test; latent pairs: (population,
  # pyrethroid) of every treated arm's net and every bioassay
  sites <- unique(trials$site)
  pops <- trials %>%
    group_by(population) %>%
    summarise(year = mean(year), site = first(site), .groups = "drop")
  pop_of <- function(tr) trials$population[match(tr, trials$trial)]
  treated <- arms$type != "untreated"
  lat <- bind_rows(
    arms %>%
      filter(treated) %>%
      distinct(population = pop_of(trial), pyrethroid),
    bio %>% distinct(population = pop_of(trial), pyrethroid = insecticide)
  ) %>%
    distinct() %>%
    arrange(population, pyrethroid)
  lat_id <- function(tr, py) {
    match(paste(pop_of(tr), py), paste(lat$population, lat$pyrethroid))
  }
  # bioassay regions by site country (unlocated Churcher compilation sites:
  # none, the mean of the regions); Ethiopia's site level and slope fixed at 0,
  # as the Churcher sites' slope
  regions <- c(
    "West of Ghana",
    "East of Ghana",
    "Cameroon",
    "East Africa",
    "Ethiopia"
  )
  region_of_country <- c(
    Cotedivoire = "West of Ghana",
    BurkinaFaso = "West of Ghana",
    Benin = "East of Ghana",
    Togo = "East of Ghana",
    Nigeria = "East of Ghana",
    Cameroon = "Cameroon",
    Tanzania = "East Africa",
    Uganda = "East Africa",
    Kenya = "East Africa",
    Ethopia = "Ethiopia"
  )
  region <- unname(region_of_country[sub(".*_", "", sites)])
  region[str_detect(sites, "^churcher_")] <- NA
  stopifnot(!any(is.na(region) & !str_detect(sites, "^churcher_")))
  # sites x regions: one-hot, or 1 / R in each region at the unlocated sites
  region_s <- 1 * outer(match(region, regions), seq_along(regions), "==")
  region_s[is.na(region), ] <- 1 / length(regions)
  # East African sites (Ethiopia, Tanzania, Uganda, Kenya), and the two
  # anonymous Churcher compilation sites whose huts Churcher et al. 2024
  # (appendix 1, Fig S7B) plot as East African (rows 20 and 22: dual_w14,
  # dual_w16)
  east_s <- as.integer(
    str_detect(sites, "_(Tanzania|Uganda|Ethopia|Ethiopia|Kenya)$") |
      sites %in% c("churcher_dual_20", "churcher_dual_22")
  )
  d <- list(
    T = nrow(trials),
    S = length(sites),
    site_t = match(trials$site, sites),
    era_t = as.integer(trials$year < 2015),
    fun_t = as.integer(
      coalesce(trials$dominant_species, "unknown") == "funestus_group"
    ),
    east_s = east_s,
    P = nrow(pops),
    year_p = (pops$year - 2015) / 10,
    site_p = match(pops$site, sites),
    I = length(pyrethroids),
    ref_i = match("deltamethrin", pyrethroids),
    R = length(regions),
    region_s = region_s,
    free_a = as.integer(region != "Ethiopia" | is.na(region)),
    free_b = as.integer(!is.na(region) & region != "Ethiopia"),
    pop_l = match(lat$population, pops$population),
    pyr_l = match(lat$pyrethroid, pyrethroids),
    lat_b = lat_id(bio$trial, bio$insecticide),
    N_b = bio$N,
    X_b = bio$N - bio$D,
    rho_b = bio$rho
  )

  # ----------------------------------------------------------- nearby bioassays
  groups <- unique(nb$site_group)
  W <- t(sapply(groups, function(g) {
    s <- str_split(g, ";")[[1]]
    w <- numeric(length(sites))
    w[match(s, sites)] <- 1 / length(s)
    w
  }))
  locs <- unique(nb$cell)
  rho_tbl <- bio %>% distinct(insecticide, rho)
  stopifnot(
    !anyDuplicated(rho_tbl$insecticide),
    all(nb$insecticide %in% rho_tbl$insecticide),
    all(unlist(str_split(groups, ";")) %in% sites)
  )
  d <- c(
    d,
    list(
      NLOC = length(locs),
      W_g = matrix(W, nrow = length(groups)),
      grp_n = match(nb$site_group, groups),
      loc_n = match(nb$cell, locs),
      pyr_n = match(nb$insecticide, pyrethroids),
      t_n = (nb$year - 2015) / 10,
      N_n = as.integer(nb$N),
      X_n = as.integer(nb$N - nb$D),
      rho_n = rho_tbl$rho[match(nb$insecticide, rho_tbl$insecticide)]
    )
  )

  # ------------------------------------------------------------------- hut arms
  prod_a <- coalesce(
    idx$p[match(key$product[match(arms$arm_id, key$arm_id)], idx$product)],
    0L
  )
  stopifnot(all((prod_a == 0) == !treated))
  d <- c(
    d,
    list(
      A = nrow(arms),
      type_a = match(arms$type, c("untreated", "pyrethroid", "pbo", "dual")) -
        1L,
      trial_a = match(arms$trial, trials$trial),
      lat_a = if_else(treated, lat_id(arms$trial, arms$pyrethroid), 0L),
      age_a = arms$age_years,
      n_a = arms$n,
      has24 = as.integer(!is.na(arms$d24)),
      has72 = as.integer(!is.na(arms$d72)),
      x24 = as.integer(coalesce(arms$n - arms$d24, 0)),
      x72 = as.integer(coalesce(arms$n - arms$d72, 0)),
      NP = nrow(idx),
      prod_a = as.integer(prod_a)
    )
  )
  stopifnot(
    !anyNA(d$lat_a),
    !anyNA(d$lat_b),
    all(d$x24[d$has24 & d$has72] >= d$x72[d$has24 & d$has72])
  )

  # --------------------------------------------------------------------- k form
  # spline k form: 12 cubic B-splines on clamped knots over [0, 1]. Churcher et
  # al. 2024's curves (k form churcher_fixed): their medians of the
  # pyrethroid-only log-logistic a, b and the dual-AI logistic alpha_1, alpha_2
  NBS <- 12L
  ch <- read_csv(
    "data/raw/hut_trials/churcher_scenario.csv",
    show_col_types = FALSE
  )
  d <- c(
    d,
    list(
      NBS = NBS,
      knots_s = spline_knots(NBS),
      chf_v = unname(unlist(ch[
        1,
        c("churcher_a", "churcher_b", "alpha_1", "alpha_2")
      ]))
    )
  )

  # ---------------------------------------------------------------- feeding and
  # entering feeding: arms with a blood-fed count and its denominator; entering:
  # arms with the number collected and hut-nights, in experiment blocks with at
  # least two such arms (the comparison is within block). Hut design of each
  # feeding observation: West African, or East African with Ifakara (all three
  # Ifakara-hut trials are at one site, Lupiro, so a separate Ifakara level
  # would be identified by one site and confounded with its site effect)
  x <- arms %>% mutate(a = row_number(), b = as.integer(factor(block)))
  fe <- x %>%
    filter(!is.na(fed_total), !is.na(fed_denominator), fed_denominator > 0) %>%
    transmute(
      a,
      trial,
      b,
      y = as.integer(fed_total),
      n = as.integer(fed_denominator)
    )
  de <- x %>%
    filter(!is.na(n_collected), !is.na(hut_nights), hut_nights > 0) %>%
    group_by(block) %>%
    filter(n() >= 2) %>%
    ungroup() %>%
    transmute(a, b, y = as.integer(n_collected), off = log(hut_nights))
  stopifnot(all(fe$y <= fe$n))
  hut_lv <- c("West African", "East African")
  hut_f <- match(
    str_replace(
      trials$hut_design[match(fe$trial, trials$trial)],
      "^Ifakara$",
      "East African"
    ),
    hut_lv
  )
  stopifnot(!anyNA(hut_f))
  feeding_entering <- list(
    NBK = max(x$b),
    NF = nrow(fe),
    a_f = fe$a,
    blk_f = fe$b,
    n_f = fe$n,
    y_f = fe$y,
    NH = length(hut_lv),
    hut_f = hut_f,
    ND = nrow(de),
    a_d = de$a,
    blk_d = de$b,
    y_d = de$y,
    off_d = de$off
  )

  # ------------------------------------------------------------------- the fits
  # k_form: the k form, a name of KFORM_FITS (spline, linear, churcher_fixed,
  # churcher_refit, nash_logistic)
  fit_data <- function(k_form, final) {
    c(
      d,
      list(k_form = k_form, pbo_likelihood = if (final) 1 else 0),
      if (final) feeding_entering
    )
  }
  save <- function(x, fit) {
    f <- file.path(HUT_TMP, "model_data", paste0(fit, ".rds"))
    unlink(f)
    saveRDS(x, f)
  } # a link at f is replaced, not written through
  save(fit_data("spline", TRUE), FIT)
  for (k in names(KFORM_FITS)) {
    save(fit_data(k, FALSE), KFORM_FITS[[k]])
  }
  cat(
    "T",
    d$T,
    "S",
    d$S,
    "P",
    d$P,
    "L",
    nrow(lat),
    "NB",
    nrow(bio),
    "NN",
    nrow(nb),
    "A",
    d$A,
    "| feeding",
    nrow(fe),
    "entering",
    nrow(de),
    "blocks",
    feeding_entering$NBK,
    "\n"
  )
}

# ---- survey product weights --------------------------------------------------
# Net product weights within each net type, from the DHS/MIS household survey
# nets of 2017-2022 (the window and data of R/calculate_ingredient_fractions.R),
# pooled over countries and years. Writes
# data/raw/hut_trials/survey_product_weights.csv.
# Reads data/raw/nets_by_ingredients_20240625.csv (not in git).
# Rules, in order:
#   1. brand -> family (regex on the brand name); unknown or generic brands are
#      dropped (missing at random);
#   2. net type from the recorded active ingredient(s), unless the family has a
#      single type (then that type); an ingredient recorded as ambiguous ("A or
#      A, B") or not recorded ("LLIN") gives no type;
#   3. family + type -> product (the hut data's product names,
#      product_index.csv, where the product is in the hut data; otherwise the
#      family name);
#   4. nets of a family with no type are split over that family's products in
#      proportion to its typed nets (dropped if the family has none);
#   5. weights: each product's share of its net type's nets. Pyriproxyfen
#      dual-AI nets (Royal Guard) are reported but not part of the chlorfenapyr
#      dual-AI type of the hut model.
if (stage == "product_weights") {
  OUT <- "data/raw/hut_trials"
  IDX <- file.path(OUT, "product_index.csv")

  nets <- read_csv(
    "data/raw/nets_by_ingredients_20240625.csv",
    show_col_types = FALSE
  ) %>%
    filter(
      between(year, 2017, 2022),
      net_type %in% c("ITN", "LLIN", "contradiction")
    ) %>%
    group_by(brand = brand_reclass, ai = active_ingredient) %>%
    summarise(n = sum(count), .groups = "drop")

  # 1. families (first match wins)
  families <- c(
    "permanet" = "PermaNet",
    "olyset" = "Olyset",
    "dura ?net" = "DuraNet",
    "interceptor|basf" = "Interceptor",
    "dawa" = "DawaPlus",
    "yorkool" = "Yorkool",
    "magnet" = "MAGNet",
    "royal sentry" = "Royal Sentry",
    "royal guard" = "Royal Guard",
    "veeralin" = "Veeralin",
    "tsara" = "Tsara",
    "safenet" = "SafeNet",
    "net ?protect" = "Netprotect",
    "tana" = "Tana Net",
    "panda" = "Panda Net",
    "serena" = "Serena",
    "yahe" = "Yahe",
    "iconlife" = "Iconlife",
    "yamei" = "Yamei",
    "miranet" = "MiraNet",
    "royal security" = "Royal Security",
    "life ?net" = "Lifenet",
    "safi" = "Safi Net",
    "tuza" = "Tuza Net"
  )
  family_of <- function(b) {
    b <- str_to_lower(b)
    hit <- map_chr(b, \(x) {
      m <- names(families)[str_detect(x, names(families))]
      if (length(m)) families[[m[1]]] else NA
    })
    hit
  }
  # 2. type from the ingredients
  type_of <- function(ai) {
    case_when(
      str_detect(ai, " or ") | ai %in% c("LLIN", "ITN") ~ NA_character_,
      str_detect(ai, "Chlorfenapyr") ~ "Dual-AI",
      str_detect(ai, "Pyriproxyfen") ~ "Dual-AI (pyriproxyfen)",
      str_detect(ai, "PBO") ~ "PBO",
      TRUE ~ "Pyrethroid-only"
    )
  }
  single_type <- c(Veeralin = "PBO", `Royal Guard` = "Dual-AI (pyriproxyfen)")
  # 3. family + type -> product; explicit versions in the brand name win
  product_of <- function(family, type, brand) {
    case_when(
      str_detect(brand, "2\\.0") &
        family == "Royal Sentry" ~ "Royal Sentry 2.0",
      family == "PermaNet" & type == "Pyrethroid-only" ~ "PermaNet 2.0",
      family == "PermaNet" & type == "PBO" ~ "PermaNet 3.0",
      family == "PermaNet" & type == "Dual-AI" ~ "PermaNet Dual",
      family == "Olyset" & type == "Pyrethroid-only" ~ "Olyset Net",
      family == "Olyset" & type == "PBO" ~ "Olyset Plus",
      family == "DuraNet" & type == "PBO" ~ "DuraNet Plus",
      family == "Interceptor" & type == "Dual-AI" ~ "Interceptor G2",
      family == "DawaPlus" & type == "Pyrethroid-only" ~ "DawaPlus 2.0",
      family == "DawaPlus" & type == "PBO" ~ "DawaPlus 3.0",
      family == "Tsara" & type == "PBO" ~ "Tsara Boost",
      family == "Lifenet" & type == "Pyrethroid-only" ~ "LifeNet",
      TRUE ~ family
    )
  }

  x <- nets %>%
    mutate(
      family = family_of(brand),
      type = coalesce(single_type[family], type_of(ai)),
      product = if_else(
        is.na(type),
        NA_character_,
        product_of(family, type, brand)
      )
    )
  typed <- x %>%
    filter(!is.na(family), !is.na(type)) %>%
    group_by(family, type, product) %>%
    summarise(n_typed = sum(n), .groups = "drop")
  # 4. split the untyped nets of each family by its typed shares
  untyped <- x %>%
    filter(!is.na(family), is.na(type)) %>%
    group_by(family) %>%
    summarise(n_untyped = sum(n), .groups = "drop")
  w <- typed %>%
    left_join(untyped, by = "family") %>%
    group_by(family) %>%
    mutate(n = n_typed + coalesce(n_untyped, 0) * n_typed / sum(n_typed)) %>%
    ungroup() %>%
    group_by(type) %>%
    mutate(weight = n / sum(n)) %>%
    ungroup() %>%
    mutate(
      in_huts = product %in% read_csv(IDX, show_col_types = FALSE)$product
    ) %>%
    arrange(type, -weight) %>%
    select(type, product, family, in_huts, n_typed, n, weight)

  write_csv(w, file.path(OUT, "survey_product_weights.csv"))

  cat(
    "nets 2017-2022:",
    sum(nets$n),
    "; unknown brand (dropped):",
    sum(x$n[is.na(x$family)]),
    "; family with no typed nets (dropped):",
    sum(untyped$n_untyped[!untyped$family %in% typed$family]),
    "\n"
  )
  options(width = 150)
  print(w %>% mutate(weight = round(weight, 3), n = round(n)), n = 100)
}
