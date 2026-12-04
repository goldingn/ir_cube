# joint_v4 data, version 5 -> joint_v4/data_v5/ (arms.csv, bioassays.csv, trials.csv, decisions.csv), 1 Dec 2026, from
#   joint_v4/{arms,trials,bioassays}.csv                the current data (left unchanged)
#   bioassays_all/data_bioassays_all.csv                the 66 current tests re-checked against their sources + 24 new tests
#   bioassays_all/digitised/digitised.csv               23 figure-only tests
#   outputs/bioassay_rho_hierarchical.csv               rho per insecticide (as joint_v3/build_data.R)
# Rules (agreed with the reviewer, 1 Dec 2026; numbered as in decisions.csv, one row per change or rule application):
#   1 every row of both bioassay files; 2 the re-checked N and D, the current values where the source prints none;
#   3 no bottle tests; 4 (removed 4 Dec 2026, see below); 5 a test enters
#   once, and the trials it serves form one population, its tests attached to the first trial alphabetically; except
#   (5a) Hughes 2020's 2018 test serves only the 2017 trial, (5b) Syme 2023b/2025 and Agbevo 2024 tests serve dual_w20
#   or dual_w21 by period, no shared population; 6 An. coluzzii and An. gambiae s.s. pooled; 7 Nash trial 34 is Nash
#   trial 15 entered twice: dropped; 8 Nash trial 36 (cow-baited) dropped; 9 Oruni 2024: Nov 2023 tests only;
#   10 several tests of one insecticide: those inside the trial's period, each its own row; 11 Asale 2014 Table 1
#   lambda-cyhalothrin (Nash trial 3); 12 rho per insecticide; 13 known errors (Bayili 2017 dual-AI arm, Tungu 2021
#   trial 1 Interceptor 72 h, N'Guessan 2016 year); 14 untreated arms unchanged; 15 trials with neither arms nor
#   bioassays removed. Anything else: rule "agent decision".
# 4 Dec 2026 (Nick): rule 4 (N from a stated range = lower bound x replicates) and the extraction's N = 50 default are
# gone. A test whose source prints a % but not the number tested (extraction flag N_not_printed, a stated range included)
# keeps N, D = NA here; the number tested is imputed in the model data, in bioassay_audit/data_v7
# (bioassay_audit/impute_n.R: the IR cube's infer_sample_size(), D = round(N x % / 100), flag N_imputed). data_v5/ and
# data_v6/ on disk were built before this change (with rule 4 and the N = 50 default) and are kept as they were fitted.
# test_id is the review page's bioassay id (review_artifact/DB_LAYOUT.md), '+' joining tests pooled into one row.
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
suppressMessages(library(tidyverse))
D <- HUT
v4 <- file.path(D, "joint_v4")
out <- file.path(v4, "data_v5")
dir.create(out, showWarnings = FALSE)
round_half_up <- function(x) floor(x + 0.5 + 1e-9)
abbr <- c(permethrin = "per", deltamethrin = "del", "alpha-cypermethrin" = "alp", "lambda-cyhalothrin" = "lam")
review_id <- function(trial, ins, N, D) {
  paste0("BA-", str_replace_all(trial, "[^A-Za-z0-9_.-]", "_"), "-", unname(abbr[ins]), "-", N, "-", D)
}
nd <- function(ins, N, D) paste0(ins, " ", N, "/", D)
decisions <- list()
log_change <- function(table, key, change, old_value, new_value, rule, note) {
  decisions[[length(decisions) + 1]] <<- tibble(table, key, change, old_value = as.character(old_value),
                                                new_value = as.character(new_value), rule = as.character(rule), note)
}

arms0 <- read_csv(file.path(v4, "arms.csv"), show_col_types = FALSE)
trials0 <- read_csv(file.path(v4, "trials.csv"), show_col_types = FALSE)
bio0 <- read_csv(file.path(v4, "bioassays.csv"), show_col_types = FALSE) %>%
  mutate(cur_id = review_id(trial, insecticide, N, D))
stopifnot(!anyDuplicated(bio0$cur_id))

# ------------------------------------------------------------------------------------------------ bioassays
# source rows (rule 1); a current test is matched by its current values ('EXISTING: ...' in the notes where they differ)
all <- read_csv(file.path(D, "bioassays_all/data_bioassays_all.csv"), show_col_types = FALSE) %>%
  mutate(k = row_number(), from = paste("bioassays_all row", k), flags = coalesce(flags, ""))
ex <- str_match(all$notes, "EXISTING: ([a-z-]+) N (\\d+), D (\\d+)")
# a new test with N not printed keeps the id it was given on 1 Dec (when N was entered as 50), from this script's earlier
# output (bioassays.csv, or decisions.csv for a test not added), so the review page's marks and data_v6/data_v7's test_ids
# stay attached (ids are stable across value changes)
src_row <- "(bioassays_all|digitised) row \\d+"
id_kept <- bind_rows(
  read_csv(file.path(out, "bioassays.csv"), show_col_types = FALSE) %>%
    separate_rows(source, test_id, sep = " \\+ |\\+") %>%
    transmute(from = str_extract(source, src_row), kept_id = test_id),
  read_csv(file.path(out, "decisions.csv"), show_col_types = FALSE) %>%
    filter(table == "bioassays", str_starts(key, "BA-"), !str_detect(key, "\\+")) %>%
    transmute(from = str_extract(note, src_row), kept_id = key)) %>%
  filter(!is.na(from)) %>% distinct()
stopifnot(!anyDuplicated(id_kept$from))
all <- all %>%
  left_join(id_kept, by = "from") %>%
  mutate(cur_id = if_else(existing, review_id(trial, coalesce(ex[, 2], insecticide), coalesce(as.numeric(ex[, 3]), N),
                                              coalesce(as.numeric(ex[, 4]), D)), NA_character_),
         test_id = coalesce(cur_id, if_else(is.na(N), kept_id, review_id(trial, insecticide, N, D)))) %>%
  select(-kept_id)
stopifnot(!is.na(all$test_id))
stopifnot(sum(all$existing) == nrow(bio0), setequal(na.omit(all$cur_id), bio0$cur_id), !anyDuplicated(all$test_id))
dig <- read_csv(file.path(D, "bioassays_all/digitised/digitised.csv"), show_col_types = FALSE) %>%
  mutate(k = row_number(), from = paste("digitised row", k), flags = coalesce(flags, ""), existing = FALSE,
         counts_source = figure) %>%
  left_join(id_kept, by = "from") %>%
  mutate(test_id = if_else(is.na(N), kept_id, paste0(review_id(trial, insecticide, N, D), "-dig", k))) %>%
  select(-kept_id)
stopifnot(!is.na(dig$test_id), !anyDuplicated(c(all$test_id, dig$test_id)),
          dig$D == round_half_up(dig$pct_used * dig$N / 100) | is.na(dig$N))  # printed text over figure already applied (rule 10)
bio <- bind_rows(all, dig) %>%
  select(from, test_id, cur_id, trial, insecticide, N, D, species, period, paper_id, counts_source, flags, notes,
         existing, serves) %>%
  left_join(bio0 %>% select(cur_id, cur_ins = insecticide, cur_N = N, cur_D = D, cur_source = source), by = "cur_id") %>%
  mutate(ord = row_number())

drop_tests <- function(x, drop, rule, note) {
  d <- x[drop, ]
  log_change("bioassays", d$test_id, if_else(d$existing, "dropped", "not added"),
             if_else(d$existing, nd(d$cur_ins, d$cur_N, d$cur_D), NA_character_), NA, rule,
             paste0(note, "; source ", nd(d$insecticide, d$N, d$D), " (", d$from, ")"))
  x[!drop, ]
}
bio <- drop_tests(bio, str_detect(bio$flags, "bottle_test"), "3", "bottle test (WHO or CDC bottle), not a WHO tube test")
bio <- drop_tests(bio, bio$trial == "Nash trial 34", "7",
                  "Nash trial 34 is Nash trial 15 (Cove 2015, Ngufor 2017) entered twice; trial 15 keeps this test")
bio <- drop_tests(bio, bio$trial == "Nash trial 36", "8", "Nash trial 36 dropped: cow-baited (WHOPES 2017 report, Mabogini)")
bio <- drop_tests(bio, bio$paper_id == "oruni2024" & str_starts(bio$period, "May 2023"), "9",
                  "Oruni 2024 May 2023 collection, 3 months before the hut trial (26 Aug - 18 Nov 2023)")
bio <- drop_tests(bio, bio$trial == "hughes2020_Tengrela_2016wild", "5a",
                  "Hughes 2020's one test (larvae collected 2018) serves only hughes2020_Tengrela_2017wild, the trial nearest the year tested")

# rule 2: the re-checked values; the current values where the source prints none (flag not_in_source). A test with a printed
# % but no printed N (N_not_printed) keeps N, D = NA (imputed in data_v7)
not_printed <- str_detect(bio$flags, "N_not_printed")
bio <- bio %>% mutate(kept_current = (is.na(N) | is.na(D)) & !not_printed)
stopifnot(is.na(bio$N[not_printed]), is.na(bio$D[not_printed]))
stopifnot(all(bio$existing[bio$kept_current]), str_detect(bio$flags[bio$kept_current], "not_in_source"),
          bio$insecticide[bio$existing] == bio$cur_ins[bio$existing])
kc <- bio %>% filter(kept_current)
log_change("bioassays", kc$test_id, "current value kept: the source prints none", nd(kc$cur_ins, kc$cur_N, kc$cur_D),
           nd(kc$cur_ins, kc$cur_N, kc$cur_D), "2", paste0(kc$cur_source, "; ", kc$from, ": ", kc$counts_source))
bio <- bio %>% mutate(N = if_else(kept_current, cur_N, N), D = if_else(kept_current, cur_D, D),
                      flags = if_else(kept_current, paste0(flags, ";v5_current_value_kept"), flags))
ch <- bio %>% filter(existing, !kept_current, !is.na(N), N != cur_N | D != cur_D)
log_change("bioassays", ch$test_id, "N, D from the re-checked source", nd(ch$cur_ins, ch$cur_N, ch$cur_D),
           nd(ch$insecticide, ch$N, ch$D), "2", paste0(str_remove(ch$notes, "^EXISTING: [^.]*\\. "), " (", ch$from, ")"))
np <- bio %>% filter(existing, str_detect(flags, "N_not_printed"))
log_change("bioassays", np$test_id, "N not printed: N, D = NA (imputed in data_v7)", nd(np$cur_ins, np$cur_N, np$cur_D),
           nd(np$insecticide, NA, NA), "2", paste0(str_remove(np$notes, "^EXISTING: [^.]*\\. "), " (", np$from, ")"))

# (rule 4, N from a stated range, removed 4 Dec 2026: a stated range counts as N not printed; see the header)

# rule 5: trials that share a test form one population (exceptions 5a, 5b)
pairs <- bind_rows(tibble(a = bio$trial, b = str_match(bio$flags, "shared_test\\(([^)]+)\\)")[, 2]),
                   tibble(a = bio$trial, b = str_split(coalesce(bio$serves, ""), ";")) %>% unnest(b)) %>%
  filter(!is.na(b), b != "", a != b) %>%
  filter(b != "hughes2020_Tengrela_2016wild",                                         # 5a
         !(a %in% c("dual_w20", "dual_w21") & b %in% c("dual_w20", "dual_w21"))) %>%   # 5b
  transmute(lo = pmin(a, b), hi = pmax(a, b)) %>% distinct(a = lo, b = hi)
stopifnot(setequal(paste(pairs$a, pairs$b), c("Nash trial 17 Nash trial 18", "dual_w10 dual_w19")))
pop <- set_names(trials0$trial, trials0$trial)
repeat {
  old <- pop
  for (i in seq_len(nrow(pairs))) {
    ids <- pop[c(pairs$a[i], pairs$b[i])]
    pop[pop %in% ids] <- min(ids)
  }
  if (identical(old, pop)) break
}
members <- function(p) paste(names(pop)[pop == p], collapse = ", ")
b5 <- bio %>% filter(paper_id %in% c("syme2023b", "syme2025") | str_detect(coalesce(serves, ""), "dual_w21"))
why5b <- c(
  "bioassays_all row 63" = paste("Syme 2023b trial 2 (May-Oct 2022) = Agbevo 2024's 24-month round test; kept on dual_w20 as extracted:",
                                 "2022 lies inside dual_w20's pooled Agbevo 2024 rounds (May 2021 - Jul 2023) and inside dual_w21's",
                                 "assumed 2022 round, so the period does not clearly say otherwise"),
  "bioassays_all row 65" = "Syme 2025 (May-Jul 2023), dual_w21's own source; also Agbevo 2024's 36-month test (dual_w20), not entered there",
  "bioassays_all row 66" = "Syme 2025 (May-Jul 2023), dual_w21's own source; also Agbevo 2024's 36-month test (dual_w20), not entered there",
  "digitised row 5" = "Agbevo 2024 24-month round (Apr-Jun 2022), dual_w20's own source; serves dual_w21's assumed 2022 round too, not entered there")
stopifnot(setequal(b5$from, names(why5b)))
log_change("bioassays", b5$test_id, "attached once, by period; no shared population",
           if_else(b5$existing, nd(b5$cur_ins, b5$cur_N, b5$cur_D), NA_character_), paste0(b5$trial, ": ", nd(b5$insecticide, b5$N, b5$D)),
           "5b", unname(why5b[b5$from]))
bio <- bio %>% mutate(population = unname(pop[trial])) %>%
  arrange(trial) %>%
  group_by(population, paper_id, insecticide, species, N, D, period) %>%
  mutate(copy_of = if_else(row_number() > 1, first(test_id), NA_character_), g = cur_group_id()) %>%
  ungroup() %>% arrange(ord)
cp <- bio %>% filter(!is.na(copy_of))
log_change("bioassays", cp$test_id, paste("entered once: same test as", cp$copy_of),
           if_else(cp$existing, nd(cp$cur_ins, cp$cur_N, cp$cur_D), NA_character_), paste("kept as", cp$copy_of), "5",
           paste0("population ", cp$population, " (", map_chr(cp$population, members), "); ", cp$from))
# a current test dropped as a copy is now the kept copy (dual_w19's deltamethrin 44/25 -> dual_w10's)
bio <- bio %>% filter(is.na(copy_of))
carry <- cp %>% filter(existing, !g %in% bio$g[bio$existing]) %>% select(g, existing, cur_id, cur_ins, cur_N, cur_D, cur_source)
bio <- bio %>% rows_update(carry, by = "g")
stopifnot(bio$trial == bio$population)

# rule 6: sibling species pooled per (population, insecticide, test occasion)
sp <- str_detect(bio$flags, "species_split")
pooled <- bio %>% filter(sp) %>%
  group_by(population, trial, insecticide, paper_id, period) %>%
  summarise(ord = min(ord), from = paste(from, collapse = " + "), test_id = paste(test_id, collapse = "+"),
            old = if (any(existing)) paste(paste0(nd(cur_ins, cur_N, cur_D), " (", cur_id, ")")[existing], collapse = " + ") else NA_character_,
            components = paste0(str_extract(species, "^An\\. [a-z.]+( s\\.s\\.)?"), " ", N, "/", D, collapse = " + "),
            N = sum(N), D = sum(D), existing = any(existing), kept_current = FALSE, cur_source = NA_character_,
            counts_source = first(counts_source), notes = first(notes), serves = NA_character_,
            flags = paste(c(unique(unlist(str_split(flags, ";"))), "v5_species_pooled"), collapse = ";"),
            .groups = "drop")
log_change("bioassays", pooled$test_id, "An. coluzzii and An. gambiae s.s. pooled (N and D summed)", pooled$old,
           nd(pooled$insecticide, pooled$N, pooled$D), "6",
           paste0(pooled$components, "; population ", pooled$population, " (", map_chr(pooled$population, members), "); ", pooled$from))
bio <- bind_rows(bio %>% filter(!sp), pooled) %>% arrange(ord)

# rules 9, 10: tests kept by period
r9 <- bio %>% filter(paper_id == "oruni2024")
stopifnot(nrow(r9) == 3, str_starts(r9$period, "Nov 2023"))
log_change("bioassays", r9$test_id, "kept: Nov 2023 collection, inside the hut trial", NA, nd(r9$insecticide, r9$N, r9$D), "9",
           paste0(r9$period, " (", r9$from, ")"))
multi <- bio %>% group_by(trial, insecticide) %>% filter(n() > 1, n_distinct(period) > 1) %>% ungroup()
stopifnot(setequal(unique(multi$trial), c("dual_w20", "dual_w30", "dual_w31")))
log_change("bioassays", multi$test_id, "kept as its own row: one of several tests of this insecticide inside the trial's period",
           if_else(multi$existing, nd(multi$cur_ins, multi$cur_N, multi$cur_D), NA_character_),
           paste0(multi$trial, ": ", nd(multi$insecticide, multi$N, multi$D)), "10", paste0(multi$period, " (", multi$from, ")"))

# rule 11: Asale 2014 (Nash trial 3) lambda-cyhalothrin, Table 1 (read from review_artifact/pdf/asale2014.pdf)
r11 <- bio %>% filter(trial == "Nash trial 3", insecticide == "lambda-cyhalothrin")
stopifnot(nrow(r11) == 1, r11$paper_id == "asale2014", r11$N == 80, r11$D == 29)
log_change("bioassays", r11$test_id, "added: the reviewer's missing lambda-cyhalothrin record (Asale 2014 Table 1)", NA,
           nd(r11$insecticide, r11$N, r11$D), "11",
           paste("Asale et al. 2014 Table 1, row 'Lambdacylothrin (0.05%)', An. arabiensis tested: No. tested 80, No. dead 29",
                 "(36.25%); WHO tube, F0 adults from larvae at Osso Bille (the hut village), study Aug-Nov 2011; control 0/40.",
                 "Nash trial 3 is Asale 2014's hut trial (GGDam_Ethopia, 2011); N printed, so no default needed", paste0("(", r11$from, ")")))

# rule 1: the other new rows
nw <- bio %>% filter(!existing, test_id != r11$test_id)
log_change("bioassays", nw$test_id, "added", NA, nd(nw$insecticide, nw$N, nw$D), "1",
           paste0(nw$paper_id, "; flags: ", nw$flags, " (", nw$from, ")"))

# rule 12: rho per insecticide
rho <- read_csv("outputs/bioassay_rho_hierarchical.csv", show_col_types = FALSE) %>%
  transmute(insecticide = tolower(insecticide_type), rho)
bioassays <- bio %>% left_join(rho, by = "insecticide") %>%
  transmute(trial, insecticide, N = as.integer(N), D = as.integer(D),
            source = if_else(kept_current, paste0(cur_source, " (current value; not printed in ", paper_id, ", ", from, ")"),
                             paste0(from, ": ", paper_id)),
            rho, test_id, paper_id, flags = str_remove(flags, "^;"))

# ------------------------------------------------------------------------------------------------ arms
arms <- arms0
# rule 7: Nash trial 34's arms are trial 15's when type, product and n agree (counts derived from the WHOPES 2017 report's %)
a34 <- arms %>% filter(trial == "Nash trial 34") %>%
  left_join(arms %>% filter(trial == "Nash trial 15") %>% select(type, product, n, arm15 = arm_id, d24_15 = d24, d72_15 = d72),
            by = c("type", "product", "n"), relationship = "one-to-one")
dup <- a34 %>% filter(!is.na(arm15))
log_change("arms", dup$arm_id, paste("dropped: duplicate of", dup$arm15),
           paste0(dup$product, " n ", dup$n, ", d24 ", dup$d24, ", d72 ", dup$d72),
           paste0(dup$arm15, ": n ", dup$n, ", d24 ", dup$d24_15, ", d72 ", dup$d72_15), "7",
           paste("Nash trial 34 = Nash trial 15 (Cove 2015); same type, product and n; trial 34's counts are the WHOPES 2017",
                 "report's rounded % x n, trial 15's are Ngufor 2017's printed counts, kept"))
log_change("arms", paste(dup$arm_id, collapse = "; "), "judged duplicates of Nash trial 15's arms", NA, paste(dup$arm15, collapse = "; "),
           "agent decision", "duplicate = same type, product and n in the same hut trial; 24 h counts differ (19 vs 20, 6 vs 8) only by derivation")
mv <- a34 %>% filter(is.na(arm15))
log_change("arms", mv$arm_id, "moved to Nash trial 15: not a duplicate", "Nash trial 34", "Nash trial 15", "7", mv$sources)
arms <- arms %>% filter(!arm_id %in% dup$arm_id) %>% mutate(trial = if_else(arm_id %in% mv$arm_id, "Nash trial 15", trial))
# rule 8
a36 <- arms %>% filter(trial == "Nash trial 36")
log_change("arms", a36$arm_id, "dropped", paste0(a36$product, " n ", a36$n, ", d24 ", a36$d24, ", d72 ", a36$d72), NA, "8",
           "Nash trial 36 dropped: cow-baited (WHOPES 2017 report, Mabogini)")
arms <- arms %>% filter(trial != "Nash trial 36")
# rule 13a: Bayili 2017 dual-AI arm (joint_v2 dual-AI arm k of bayili2017): 488 = 78% x 626 at 24 h; 72 h = 80% (WHOPES 2017 Table 2.3)
k_bayili <- read_csv(file.path(D, "joint_v2/data_dual_arms.csv"), show_col_types = FALSE) %>% filter(key == "bayili2017")
i <- which(arms$sources == paste("dual-AI arm", k_bayili$k))
stopifnot(nrow(k_bayili) == 1, length(i) == 1, arms$n[i] == 626, is.na(arms$d24[i]), arms$d72[i] == 488)
log_change("arms", arms$arm_id[i], c("d24 set", "d72 set"), c(NA, 488), c(488, round_half_up(0.80 * 626)), "13a",
           c("488 = 78% x 626 (abstract) is the 24 h count, entered as 72 h",
             "WHOPES 2017 report Table 2.3: 80% at 72 h; round(0.80 x 626) = 501"))
arms$d24[i] <- 488
arms$d72[i] <- round_half_up(0.80 * 626)
# rule 13b: Tungu 2021 trial 1 Interceptor, 72 h dead 34 in the paper (Table 2)
i <- which(arms$type == "pyrethroid" & str_detect(arms$sources, "tungu2021_T1"))
stopifnot(length(i) == 1, arms$d72[i] == 35)
log_change("arms", arms$arm_id[i], "d72 corrected", 35, 34, "13b", "Tungu 2021 trial 1 Interceptor 72 h dead: 34 in the paper (35 in the data)")
arms$d72[i] <- 34

# ------------------------------------------------------------------------------------------------ trials
trials <- trials0
for (t in c("Nash trial 34", "Nash trial 36")) {
  log_change("trials", t, "dropped", paste(trials$site[trials$trial == t], trials$year[trials$trial == t]), NA,
             if (t == "Nash trial 34") "7" else "8",
             if (t == "Nash trial 34") "same hut trial as Nash trial 15 (Cove 2015)" else "cow-baited (WHOPES 2017 report, Mabogini)")
}
trials <- trials %>% filter(!trial %in% c("Nash trial 34", "Nash trial 36"))
# rule 13c: N'Guessan 2016 (found by its arms' sources): Oct 2014 - Jan 2015 per the WHOPES 2017 report
t13 <- unique(arms$trial[str_detect(arms$sources, regex("nguessan2016|N'Guessan 2016", ignore_case = TRUE))])
stopifnot(length(t13) == 1, trials$year[trials$trial == t13] == 2012)
log_change("trials", t13, "year corrected", "2012 (Nash's estimate; year_imputed FALSE)", "2014 (year_imputed FALSE)", "13c",
           "WHOPES 2017 report dates the N'Guessan 2016 trial Oct 2014 - Jan 2015")
trials <- trials %>% mutate(year = if_else(trial == t13, 2014, year), year_imputed = if_else(trial == t13, FALSE, year_imputed))
# rule 15
empty <- setdiff(trials$trial, c(arms$trial, bioassays$trial))
log_change("trials", empty, "dropped: no arms and no bioassays", NA, NA, "15", NA_character_)
trials <- trials %>% filter(!trial %in% empty) %>% mutate(population = unname(pop[trial]))
shared <- trials %>% group_by(population) %>% filter(n() > 1) %>% ungroup()
log_change("trials", shared$trial, "population", NA, shared$population, "5",
           paste0("one test entered once; population ", shared$population, " (", map_chr(shared$population, members), ")"))
log_change("trials", "hughes2020_Tengrela_2016wild", "no bioassay (own population)", "deltamethrin 149/3 (shared with 2017wild)",
           NA, "5a", "Hughes 2020's 2018 test is attached only to hughes2020_Tengrela_2017wild")
log_change(c("trials", "bioassays", "bioassays"), c("population", "test_id", "source, flags"),
           c("population id = the population's first trial (alphabetical), the trial its bioassays carry",
             "test_id = the review page's bioassay id (stable across value changes); '+' joins pooled tests; '-dig<k>' = digitised row k",
             "source = the source file and row (or the current source, where its value is kept); flags = the source flags plus v5_ tags"),
           NA, NA, "agent decision", "format only")

# ------------------------------------------------------------------------------------------------ checks and output
stopifnot(
  all(bioassays$trial %in% trials$trial), all(arms$trial %in% trials$trial),
  all(trials$trial %in% c(arms$trial, bioassays$trial)),
  all(bioassays$D <= bioassays$N, na.rm = TRUE), all(bioassays$D >= 0, na.rm = TRUE), !any(is.na(bioassays$rho)),
  is.na(bioassays$N) == str_detect(bioassays$flags, "N_not_printed"), is.na(bioassays$D) == is.na(bioassays$N),
  bioassays$trial == trials$population[match(bioassays$trial, trials$trial)],     # attached to the population's first trial
  !anyDuplicated(unlist(str_split(bioassays$test_id, "\\+"))),                     # no test entered twice
  !anyDuplicated(bio %>% select(population, paper_id, insecticide, N, D, period)),  # nor twice within a population
  all((trials %>% group_by(population) %>% summarise(s = n_distinct(site)))$s == 1),
  # arms, as joint_v4/build_data.R
  !anyDuplicated(arms$arm_id), all(!is.na(arms$d24) | !is.na(arms$d72)), all(arms$d72 >= arms$d24, na.rm = TRUE),
  all(arms$n >= pmax(arms$d24, arms$d72, na.rm = TRUE)), all(arms$type %in% c("untreated", "pyrethroid", "pbo", "dual")),
  all(!is.na(arms$pyrethroid) | arms$type == "untreated"),
  # rule 14: untreated arms unchanged apart from the dropped trials
  isTRUE(all.equal(as.data.frame(arms %>% filter(type == "untreated")),
                   as.data.frame(arms0 %>% filter(type == "untreated", !trial %in% c("Nash trial 34", "Nash trial 36"))))))
decisions <- bind_rows(decisions)
write_csv(arms, file.path(out, "arms.csv"))
write_csv(bioassays, file.path(out, "bioassays.csv"))
write_csv(trials, file.path(out, "trials.csv"))
write_csv(decisions, file.path(out, "decisions.csv"), na = "")

cat("trials:", nrow(trials), "; populations:", n_distinct(trials$population), "; sites:", n_distinct(trials$site), "\n")
print(trials %>% group_by(population) %>% filter(n() > 1) %>% summarise(trials = paste(trial, collapse = ", ")))
cat("bioassays:", nrow(bioassays), "(current", nrow(bio0), ")\n")
print(full_join(bio0 %>% count(insecticide, name = "current"), bioassays %>% count(insecticide, name = "v5"), by = "insecticide"))
cat("trials with a bioassay:", n_distinct(bioassays$trial), "; trials (populations) without:",
    paste(setdiff(trials$population, bioassays$trial), collapse = ", "), "\n")
cat("arms:", nrow(arms), "(current", nrow(arms0), ")\n")
print(arms %>% count(type, aged = age_years > 0))
print(decisions %>% count(table, rule))
