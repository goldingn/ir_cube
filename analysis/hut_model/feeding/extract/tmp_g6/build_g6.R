# Group 6 hut-outcome extraction: kibondo2022, lissenden2025, oruni2026.
# Kibondo and Lissenden counts are summed from the papers' published per-hut-night datasets
# (Additional file 3 xlsx, Additional file 2 csv). Oruni prints only %: counts derived from %.
suppressMessages({library(tidyverse); library(readxl)})
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
base <- HUT_CHECKS
out <- file.path(HUT, "feeding/extract")
map <- read_csv(file.path(HUT, "feeding/data/arm_paper_map.csv"), show_col_types = FALSE) %>%
  filter(group == 6)

cols <- c("arm_id","trial","paper_id","location","species","n_collected","n_v7_match","hut_nights","nights_flag",
          "entry_pct_printed","deterrence_pct_printed","fed_alive","fed_dead","fed_total","fed_denominator",
          "fed_pct_printed","fed_flag","fed_includes_dead","bfi_pct_printed","pp_pct_printed","exited",
          "exit_denominator","exit_pct_printed","exit_flag","exit_definition","d24_printed","d72_printed",
          "mort_consistency","quote_fed","quote_entry","quote_exit","notes")

# ---------------- Kibondo 2022 ----------------
kx <- file.path(base, "dual_ai/va/lit/supp/kibondo2022/13071_2022_5207_MOESM3_ESM.xlsx")
hut <- read_excel(kx, "Hut")
main <- hut %>% filter(specie == "arabiensis") %>%
  group_by(nettype, timeperiod) %>%
  summarise(rows = n(), total = sum(total), M = sum(M), fed = sum(fed), fedalive = sum(fedalive),
            feddead = sum(feddead), exit = sum(exit), inhut = sum(inhut), innet = sum(innet), .groups = "drop")
m72 <- main %>% filter(timeperiod == 72)
m24 <- main %>% filter(timeperiod == 24) %>% select(nettype, M24 = M, total24 = total)
m12 <- main %>% filter(timeperiod == 12) %>% select(nettype, fed12 = fed, fa12 = fedalive, fd12 = feddead)
kmain <- m72 %>% left_join(m24, by = "nettype") %>% left_join(m12, by = "nettype") %>%
  mutate(arm_id = recode(nettype, "Control" = "U59", "Unw Inter" = "D29", "Unw InterG2" = "A31")) %>%
  filter(arm_id %in% c("U59", "D29", "A31")) %>%
  mutate(bfi = recode(arm_id, U59 = NA_real_, D29 = 96.3, A31 = 95.9))

kq_fed <- "Mosquitoes were sorted and scored by location as dead fed, dead unfed, alive fed and alive unfed (p6)"
kq_exit_main <- "dead and resting mosquitoes were collected from inside the nets and exit traps using mouth aspirators, and from the floor, walls and roof of the hut using Prokopack aspirators (p6); dataset columns exit/inhut/innet"
k_main_rows <- kmain %>% transmute(
  arm_id, paper_id = "kibondo2022",
  location = "Additional file 3 (13071_2022_5207_MOESM3_ESM.xlsx) sheet 'Hut', specie 'arabiensis', timeperiod 72 rows summed by arm; BFI: Additional file 1 Table 2 (hut column)",
  species = "An. arabiensis (dataset 'arabiensis'; wild free-flying, pyrethroid-resistant)",
  n_collected = total, hut_nights = rows, nights_flag = "derived_design",
  entry_pct_printed = NA, deterrence_pct_printed = NA,
  fed_alive = fedalive, fed_dead = feddead, fed_total = fed, fed_denominator = total, fed_pct_printed = NA,
  fed_flag = "count", fed_includes_dead = "yes", bfi_pct_printed = bfi, pp_pct_printed = NA,
  exited = exit, exit_denominator = total, exit_pct_printed = NA, exit_flag = "count",
  exit_definition = "dataset column 'exit' = collected in the two window exit traps (Ifakara hut; 10-cm eaves with baffles on 3 sides, so eave escape is not trapped)",
  d24_printed = M24, d72_printed = M,
  quote_fed = kq_fed, quote_entry = "Table 1: Deterrence and induced exophily 'Not reported'", quote_exit = kq_exit_main,
  notes = paste0("Main trial Feb-Mar 2021, unwashed nets. Counts from the paper's per-hut-night dataset (Additional file 3), 72-h rows: ",
                 "fed_alive/fed_dead are fed status x alive/dead at 72 h (at the 12-h rows: fed ", fed12, " = ", fa12, " alive + ", fd12, " dead). ",
                 "Fed totals differ slightly between timeperiod rows of the dataset (entry noise); 72-h rows used throughout, matching data_v7 n. ",
                 "24-h rows total ", total24, " (d24 taken from them). Compartments at 72-h rows: exit traps ", exit, ", in hut ", inhut, ", in net ", innet, ". ",
                 "hut_nights = ", rows, " dataset rows (2 huts per arm x 25 nights). ",
                 if_else(is.na(bfi), "No BFI for the untreated arm. ",
                         "bfi_pct_printed is the paper's 'BF inhibition' = arithmetic mean per hut-night of % UNFED (methods: 'total number of unfed mosquitoes divided by total mosquito recapture per hut night'), NOT inhibition relative to the untreated arm. "),
                 "Paper prints no arm-level counts or % fed; Fig. 3 hut bars show the same means."))

design <- function(sheet, ht = "Exit traps") {
  read_excel(kx, sheet) %>% filter(hut_type == ht, specie != "culex") %>%
    group_by(specie, nettype) %>%
    summarise(rows = n(), n = sum(tot72hr), fed = sum(fed72), fa = sum(fedalive72), fd = sum(feddead72),
              dead = sum(dead72), .groups = "drop")
}
d1 <- design("Hut Design_5Nights-Clothcovered") %>% mutate(exp = 1)
d2 <- design("Hut Design_25 Nights") %>% mutate(exp = 2)
kdes <- bind_rows(d1, d2) %>%
  mutate(arm_id = case_when(
    exp == 1 & specie == "arabiensis" & nettype == "Control" ~ "U60",
    exp == 1 & specie == "arabiensis" & nettype == "Unw Inter" ~ "D30",
    exp == 1 & specie == "arabiensis" & nettype == "Unw InterG2" ~ "A32",
    exp == 2 & specie == "arabiensis" & nettype == "Control" ~ "U61",
    exp == 2 & specie == "arabiensis" & nettype == "Unw Inter" ~ "D31",
    exp == 2 & specie == "arabiensis" & nettype == "Unw InterG2" ~ "A33",
    exp == 2 & specie == "funestus" & nettype == "Control" ~ "U62",
    exp == 2 & specie == "funestus" & nettype == "Unw Inter" ~ "D32",
    exp == 2 & specie == "funestus" & nettype == "Unw InterG2" ~ "A34")) %>%
  filter(!is.na(arm_id))
k_des_rows <- kdes %>% transmute(
  arm_id, paper_id = "kibondo2022",
  location = if_else(exp == 1,
    "Additional file 3 sheet 'Hut Design_5Nights-Clothcovered', hut_type 'Exit traps', 72-h columns summed by arm",
    "Additional file 3 sheet 'Hut Design_25 Nights', hut_type 'Exit traps', 72-h columns summed by arm"),
  species = if_else(specie == "funestus", "An. funestus (dataset 'funestus'; not reported in the paper)",
                    "An. arabiensis (dataset 'arabiensis')"),
  n_collected = n, hut_nights = rows, nights_flag = "derived_design",
  entry_pct_printed = NA, deterrence_pct_printed = NA,
  fed_alive = fa, fed_dead = fd, fed_total = fed, fed_denominator = n, fed_pct_printed = NA,
  fed_flag = "count", fed_includes_dead = "yes", bfi_pct_printed = NA, pp_pct_printed = NA,
  exited = NA, exit_denominator = NA, exit_pct_printed = NA, exit_flag = "not_reported",
  exit_definition = "huts with window exit traps, but the design datasets record no compartment (no exit count)",
  d24_printed = NA, d72_printed = dead,
  quote_fed = "columns unfedalive72, fedalive72, unfeddead72, feddead72, fed72 (dataset); paper: 'Each morning mosquitoes were sorted, scored and held for 72 h' (p6)",
  quote_entry = NA, quote_exit = NA,
  notes = paste0("Hut-design experiment ", exp, if_else(exp == 1, " (5 nights, Jul 2021; other 5 huts had cloth-covered windows)",
                 " (25 nights, Aug 2021, 5x5 Latin square; other 5 huts had netting-covered windows)"),
                 ", exit-trap huts only. fed_alive/fed_dead at 72 h. hut_nights = ", rows,
                 " dataset rows (1 exit-trap hut per arm per night). Fig. 4 BFI pools unwashed and washed nets and the paper's 'BFI' is mean % unfed, so no per-arm BFI recorded. ",
                 "Paper prints no per-arm counts for these designs."))
kib <- bind_rows(k_main_rows, k_des_rows)

# ---------------- Lissenden 2025 ----------------
ld <- read_csv(file.path(base, "dual_ai/va/lit/supp/lissenden2025/12936_2025_5264_MOESM2_ESM.csv"), show_col_types = FALSE)
lis <- ld %>% filter(study %in% c("CSRS IG2", "NIMR IG2"), treatment %in% c("fully treated", "untreated")) %>%
  group_by(study, ITNAI) %>%
  summarise(rows = n(), days = n_distinct(day), n = sum(total), fed = sum(tot_blf), d24 = sum(dead_24),
            d72 = sum(dead_72), .groups = "drop") %>%
  mutate(arm_id = case_when(study == "CSRS IG2" & ITNAI == "Interceptor G2" ~ "A35",
                            study == "CSRS IG2" & ITNAI == "Interceptor LN" ~ "D33",
                            study == "CSRS IG2" & ITNAI == "untreated" ~ "U63",
                            study == "NIMR IG2" & ITNAI == "Interceptor G2" ~ "A36",
                            study == "NIMR IG2" & ITNAI == "Interceptor LN" ~ "D34",
                            study == "NIMR IG2" & ITNAI == "untreated" ~ "U64"),
         fig3 = arm_id %in% c("A35", "A36"),
         fed_pct = case_when(arm_id == "A35" ~ 39.4, arm_id == "A36" ~ 48.3),
         nights = if_else(study == "CSRS IG2", 144L, 108L))
lis_rows <- lis %>% transmute(
  arm_id, paper_id = "lissenden2025",
  location = if_else(fig3,
    paste0("Fig. 3 (BF% (n/N), M72% (n/N), study '", study, "'); Additional file 2 (12936_2025_5264_MOESM2_ESM.csv) summed by study x arm"),
    paste0("Additional file 2 (12936_2025_5264_MOESM2_ESM.csv) summed (study '", study, "', ITNAI '", ITNAI, "', ",
           if_else(ITNAI == "untreated", "treatment 'untreated'", "treatment 'fully treated'"), ")")),
  species = "An. gambiae s.l. (morphological ID; dataset label 'An. gambiae')",
  n_collected = n, hut_nights = nights, nights_flag = "derived_design",
  entry_pct_printed = NA, deterrence_pct_printed = NA,
  fed_alive = NA, fed_dead = NA, fed_total = fed, fed_denominator = n, fed_pct_printed = fed_pct,
  fed_flag = "count", fed_includes_dead = "yes", bfi_pct_printed = NA, pp_pct_printed = NA,
  exited = NA, exit_denominator = NA, exit_pct_printed = NA, exit_flag = "not_reported",
  exit_definition = if_else(study == "CSRS IG2", "veranda collected (West African huts) but not reported by compartment",
                            "veranda and window traps collected (East African huts) but not reported by compartment"),
  d24_printed = d24, d72_printed = d72,
  quote_fed = if_else(fig3, paste0("Fig. 3 '", study, "' Full BF% (n/N): ", fed_pct, " (", fed, "/", n, ")"),
                      "dataset column tot_blf; 'Mosquitoes were recorded by location as dead or alive and non-blood fed or blood-fed' (p5)"),
  quote_entry = NA,
  quote_exit = "'Mosquitoes were collected daily from inside the nets, inside the huts, inside the veranda, and inside the window traps (East African huts only)' (p5)",
  notes = paste0(study, if_else(study == "CSRS IG2", " (Tiassale, Cote d'Ivoire, Sep 2021-Mar 2022)", " (Misungwi, Tanzania, Oct 2021-Mar 2022)"),
                 ", unwashed holed nets. Fed and mortality summed from the paper's per-night dataset (tot_blf; no alive/dead split of fed). ",
                 "fed_includes_dead = yes because the paper's BF% denominator is all collected (Fig. 3 n/N with N = arm total). ",
                 "hut_nights = Table 1 collection nights (", nights, ") x 1 hut per arm per night (6 arms rotated by Latin square); dataset has ",
                 rows, " rows / ", days, " day codes for this arm",
                 if_else(study == "CSRS IG2", " (day codes 601 and 607 appear twice, second entries mostly zero)", ""), ". ",
                 if_else(study == "NIMR IG2", "Gravid/semi-gravid excluded from the NIMR dataset only (13%, N = 5184). Dataset Location column reads 'CSRS' for this NIMR trial (label error). ", ""),
                 "No compilation entry for this trial."))

# ---------------- Oruni 2026 ----------------
o <- tribble(
  ~arm_id, ~sp, ~n, ~det, ~exo, ~bfr, ~bfi, ~pp, ~mort, ~pie_fa, ~pie_fd, ~pie_ud, ~pie_ua, ~net,
  "U71", "fun", 343, NA,   24.2, 73.2, NA,    NA,    13.4, 66, 7,  6,  21, "Control",
  "D41", "fun", 211, 38.5, 29.9, 47.4, 35.24, 60.16, 25.6, 43, 4,  18, 35, "Interceptor",
  "A43", "fun", 177, 48.4, 39.5, 39.0, 46.73, 72.51, 70.6, 12, 27, 43, 18, "Interceptor G2",
  "Q38", "fun", 187, 45.5, 46.0, 38.0, 48.12, 71.71, 31.0, 30, 7,  24, 39, "PermaNet 3.0",
  "Q39", "fun", 166, 51.6, 53.0, 23.5, 67.89, 84.46, 36.1, 21, 2,  34, 43, "Olyset Plus",
  "U72", "gam", 86,  NA,   31.4, 62.8, NA,    NA,    23.3, 58, 5,  19, 19, "Control",
  "D42", "gam", 44,  48.8, 43.2, 45.5, 27.61, 62.96, 25.0, 43, 2,  23, 32, "Interceptor",
  "A44", "gam", 38,  55.8, 34.2, 44.7, 28.75, 68.52, 63.2, 24, 21, 42, 13, "Interceptor G2",
  "Q40", "gam", 44,  48.8, 52.3, 29.5, 52.95, 75.93, 61.4, 18, 11, 50, 20, "PermaNet 3.0",
  "Q41", "gam", 40,  53.5, 62.5, 7.5,  88.06, 94.44, 50.0, 0,  8,  42, 50, "Olyset Plus")
der <- function(p, n) round(p * n / 100)
oru_rows <- o %>% left_join(map %>% select(arm_id, d24, d72), by = "arm_id") %>% transmute(
  arm_id, paper_id = "oruni2026",
  location = if_else(sp == "fun", "Table 2 (An. funestus) p6; Fig. 3A pie labels p8 (fed alive/dead split)",
                     "Table 3 (An. gambiae) p7; Fig. 4A pie labels p9 (fed alive/dead split)"),
  species = if_else(sp == "fun", "An. funestus s.l. (morphological ID)", "An. gambiae s.l. (morphological ID)"),
  n_collected = n, hut_nights = 36, nights_flag = "derived_design",
  entry_pct_printed = NA, deterrence_pct_printed = det,
  fed_alive = der(pie_fa, n), fed_dead = der(pie_fd, n), fed_total = der(bfr, n), fed_denominator = n,
  fed_pct_printed = bfr, fed_flag = "derived_pct", fed_includes_dead = "yes",
  bfi_pct_printed = bfi, pp_pct_printed = pp,
  exited = der(exo, n), exit_denominator = n, exit_pct_printed = exo, exit_flag = "derived_pct",
  exit_definition = "Exophily = 100 x Ev/Et, Ev = number in veranda (exit) trap, Et = number inside hut and veranda (= total collected)",
  d24_printed = if_else(is.na(d24), NA_real_, der(mort, n)), d72_printed = if_else(is.na(d72), NA_real_, der(mort, n)),
  quote_fed = paste0("Table ", if_else(sp == "fun", "2", "3"), " Blood feeding rate (%) ", bfr,
                     "; BFR = (N fed) x 100 / total N collected; Fig. ", if_else(sp == "fun", "3A", "4A"),
                     " pie: fed alive ", pie_fa, "%, fed dead ", pie_fd, "%, unfed dead ", pie_ud, "%, unfed alive ", pie_ua, "%"),
  quote_entry = if_else(is.na(det), "Deterrence '-' for control", paste0("Deterrence (%) ", det, " = 100 x (Du - Dt)/Du, totals collected")),
  quote_exit = paste0("Exophily (%) ", exo),
  notes = paste0(net, ", unwashed, holed. Only % printed: fed_total = round(BFR% x n/100); exited = round(exophily% x n/100); ",
                 "fed_alive/fed_dead = round(pie % x n/100) from the integer % labels printed on Fig. ", if_else(sp == "fun", "3A", "4A"),
                 " (blood-feeding status at 24 h after collection; dead at 24/72 h), so fed_alive + fed_dead = ",
                 der(pie_fa, n) + der(pie_fd, n), " vs fed_total ", der(bfr, n), ". ",
                 "Pie dead % (", pie_fd + pie_ud, ") vs Table overall mortality ", mort, "%. ",
                 "hut_nights = 36 nights x 1 hut per arm (6 arms in 6 huts, Latin square). ",
                 "Mortality: only overall mortality % printed (", mort, "%); count derived as round(% x n/100), holding ",
                 case_when(net == "Control" ~ "'24 h-72 h' (Table 1)", net == "Interceptor G2" ~ "72 h", TRUE ~ "24 h"), ". ",
                 if_else(is.na(bfi), "", paste0("Entry rate defined in methods but not printed per arm. ")),
                 "No compilation entry for this trial."))

# ---------------- combine, check against data_v7 ----------------
arms <- bind_rows(kib, lis_rows, oru_rows) %>%
  left_join(map %>% select(arm_id, trial, n, d24, d72), by = "arm_id") %>%
  mutate(n_v7_match = if_else(n_collected == n, "yes", paste0("no: data_v7 n = ", n)),
         same24 = (is.na(d24) & is.na(d24_printed)) | coalesce(d24_printed == d24, FALSE),
         same72 = (is.na(d72) & is.na(d72_printed)) | coalesce(d72_printed == d72, FALSE),
         mort_consistency = case_when(
           same24 & same72 & paper_id == "oruni2026" ~ "ok (counts derived from printed overall mortality %)",
           same24 & same72 ~ "ok",
           TRUE ~ paste0("diff: printed d24 ", d24_printed, " d72 ", d72_printed, " vs data_v7 d24 ", d24, " d72 ", d72))) %>%
  select(all_of(cols)) %>%
  arrange(match(arm_id, map$arm_id))
write_csv(arms, file.path(out, "group_6_arms.csv"), na = "NA")

# ---------------- trials ----------------
trials <- tribble(
  ~trial, ~paper_id, ~hut_design, ~n_huts, ~n_nights, ~sleepers_per_hut, ~rotation, ~collection, ~holding, ~species, ~quote, ~location, ~notes,
  "dual_w22", "kibondo2022", "Ifakara experimental huts (10-cm eaves with 10-cm baffles on 3 sides, two window exit traps)", 10, 55, 1,
  "Main trial: two simultaneous partially randomised 5x5 Latin squares (Williams design), nets rotated weekly (5 nights then 1 night airing), sleepers rotated nightly; design experiments: balanced 5x5 Latin square with 5 huts per condition",
  "Each morning, from inside nets and exit traps (mouth aspirator) and floor, walls, roof (Prokopack); sleepers 19:00-06:00; scored by location as dead/alive x fed/unfed",
  "72 h (27 +/- 5 C, 10% sugar); main-trial dataset also has 12/24/48 h rows",
  "An. arabiensis (wild, pyrethroid-resistant; >99.9% of An. gambiae complex at site)",
  "'The study was conducted for 5 rounds over 25 nights using two huts per treatment per night' (p6); 'For the first experiment, conducted over 5 nights, windows were completely covered with white cloth... For the remaining 25 nights, 5 huts had windows blocked with netting... and five huts had exit traps as per main trial' (p6)",
  "Methods p6; Additional file 3",
  "Lupiro, Ulanga, Tanzania. n_nights = 25 (main, Feb-Mar 2021, 2 huts/arm/night = 50 hut-nights per arm) + 5 (hut-design experiment 1, Jul 2021, 1 exit-trap hut/arm/night) + 25 (experiment 2, Aug 2021, 1 exit-trap hut/arm/night). Ten male volunteers for 10 huts. Paper reports deterrence and induced exophily as 'Not reported' (Table 1).",
  "dual_w23", "kibondo2022", "Ifakara experimental huts with window exit traps (hut-design experiment 2)", 5, 25, 1,
  "Balanced 5x5 Latin square, 5 exit-trap huts (other 5 huts had netting-covered windows)",
  "Each morning: sorted and scored dead/alive x fed/unfed (no compartment recorded in dataset)", "72 h",
  "An. funestus (dataset only; not reported in the paper)",
  "'Like the main experimental hut trial, the design was a fully balanced 5 x 5 Latin square with five huts per condition (window exit traps vs. netting windows)' (p6)",
  "Methods p6; Additional file 3 sheet 'Hut Design_25 Nights'",
  "Same huts and nights as the dual_w22 design-2 arms (Aug 2021); An. funestus counts are small (12-22 per arm).",
  "dual_w24", "lissenden2025", "West African huts (verandah)", 6, 144, NA,
  "Net treatments and hosts randomly allocated and rotated by Latin square; 6 treatments",
  "Daily from inside nets, inside huts, veranda; recorded dead/alive x fed/unfed by location", "72 h (10% sugar)",
  "An. gambiae s.l. (morphological ID)",
  "'Mosquitoes were collected daily from inside the nets, inside the huts, inside the veranda, and inside the window traps (East African huts only)' (p5); Table 1 CSRS Tiassale IG2 Sep-21 to Mar-22, 144 collection nights",
  "Table 1 p3; Table 3 p4; Methods p5; Additional file 2",
  "CSRS IG2 trial, Tiassale, Cote d'Ivoire. Human hosts; sleepers per hut not printed. 6 huts (dataset Hutnumber 61-66). Dataset has 150 day codes (152 rows per arm) vs 144 printed nights. Compartment counts not published.",
  "dual_w25", "lissenden2025", "East African huts (veranda + window traps)", NA, 108, NA,
  "Net treatments and hosts randomly allocated and rotated by Latin square; 6 treatments",
  "Daily from inside nets, inside huts, veranda and window traps; recorded dead/alive x fed/unfed by location", "72 h (10% sugar)",
  "An. gambiae s.l. (morphological ID)",
  "Table 1 NIMR Mwanza Misungwi IG2 Oct-21 to Mar-22, 108 collection nights; 'This resulted in 13% excluded (N = 5184), from the NIMR IG2 dataset only' (p5)",
  "Table 1 p3; Table 3 p4; Methods p5; Additional file 2",
  "NIMR IG2 trial, Misungwi, Tanzania. Human hosts; sleepers and hut count not printed (6 treatments; dataset has one row per arm per night, 108). Gravid/semi-gravid excluded. Compartment counts not published.",
  "dual_w28", "oruni2026", "West African-style huts (WHO), veranda trap at back separated by curtain; window slits 2 cm", 6, 36, 1,
  "Latin square: nets rotated weekly (each net 6 nights per hut), sleepers rotated nightly",
  "Every morning from inside nets, room (floor, walls, ceiling) and veranda exit trap, by compartment; categorised dead/alive, fed/unfed; sleepers 20:00-05:00 GMT",
  "24 h (Interceptor, PermaNet 3.0, Olyset Plus, Royal Guard), 72 h (Interceptor G2), control '24 h-72 h'",
  "An. funestus s.l. (morphological ID)",
  "'The experimental hut trial was carried out following a 36-nights protocol' (p3); 'Six adult male volunteers were selected to sleep in each hut' (p3)",
  "Methods p3-4; Table 1 p3; Table 2 p6", "Kigandalo B, Mayuge, Uganda, Aug-Nov 2023 (after 3-week hut-effect test). 6 arms incl. Royal Guard (not in group). Only % printed; no per-arm counts other than total females caught.",
  "dual_w29", "oruni2026", "West African-style huts (WHO), veranda trap at back separated by curtain; window slits 2 cm", 6, 36, 1,
  "Latin square: nets rotated weekly (each net 6 nights per hut), sleepers rotated nightly",
  "Every morning from inside nets, room (floor, walls, ceiling) and veranda exit trap, by compartment; categorised dead/alive, fed/unfed",
  "24 h (Interceptor, PermaNet 3.0, Olyset Plus, Royal Guard), 72 h (Interceptor G2), control '24 h-72 h'",
  "An. gambiae s.l. (morphological ID)",
  "'The experimental hut trial was carried out following a 36-nights protocol' (p3)",
  "Methods p3-4; Table 1 p3; Table 3 p7", "Same trial as dual_w28, An. gambiae counts (small: 38-86 per arm).")
write_csv(trials, file.path(out, "group_6_trials.csv"), na = "NA")

# ---------------- checks ----------------
a <- read_csv(file.path(out, "group_6_arms.csv"), show_col_types = FALSE)
stopifnot(nrow(a) == nrow(map), setequal(a$arm_id, map$arm_id), !anyDuplicated(a$arm_id),
          identical(names(a), cols),
          all(is.na(a$fed_total) | a$fed_total <= a$fed_denominator),
          all(is.na(a$exited) | a$exited <= a$exit_denominator),
          all(a$fed_flag %in% c("count", "derived_pct", "digitised", "not_reported")),
          all(a$exit_flag %in% c("count", "derived_pct", "digitised", "not_reported")),
          all(a$nights_flag %in% c("printed", "derived_design", "not_reported")),
          all(a$fed_includes_dead %in% c("yes", "no", "unclear")))
print(a %>% select(arm_id, n_collected, n_v7_match, hut_nights, fed_alive, fed_dead, fed_total, fed_pct_printed, fed_flag,
                   exited, exit_flag, d24_printed, d72_printed, mort_consistency), n = 40, width = 250)
