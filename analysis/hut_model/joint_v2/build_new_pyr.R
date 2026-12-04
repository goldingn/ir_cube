# New rows for the pyrethroid-only part (new_pyr_rows.csv), from extract/<key>_arms.csv and
# _bioassays.csv. Rules, as Churcher's 51 rows: pyrethroid-only factory-treated nets (LLINs),
# unwashed, human-baited West or East African huts (no Ifakara huts), wild free-flying mosquitoes,
# hut mortality at 24 h (72 h only where that is all the paper gives, flagged); one row per arm, each
# with the trial's bioassay (Churcher's convention: arms of one trial share its bioassay). The bioassay
# is the trial's own: WHO tube at the diagnostic dose, no synergist, on the hut arm's species group,
# with the net's pyrethroid where tested. Where the paper prints only % mortality, dead = % x n; where
# it prints no n, n = the paper's stated approximate n, else 50 (Nash 2021's default).
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
suppressMessages(library(tidyverse))
V <- file.path(HUT, "joint_v2")
rd <- function(k, what) read_csv(file.path(V, "extract", paste0(k, "_", what, ".csv")), col_types = cols(.default = col_character()))
num <- function(x) as.numeric(x)
# one line per new row: arm (key, trial_id, net_label) and bioassay (insecticide, species pattern, which
# row if several), site label (Churcher's where the station is theirs), hut denominator override
spec <- tribble(
  ~key, ~trial_id, ~net_label, ~site_label, ~year, ~b_ins, ~b_row, ~b_n_assumed, ~N_h_use, ~flags,
  "oumbouke2019b", "oumbouke2019b_Mbe_2014", "MAGNet LN 0w", "Mbe_Cotedivoire", 2014, "alpha-cypermethrin", 1, NA, NA,
    "hut dead and bioassay dead derived from printed %; Oumbouke 2019a reports 32% (n 104) for the same test, site and year, this paper 68%",
  "bayili2019", "bayili2019_VK_2016", "Unwashed DawaPlus 2.0", "VDK_BurkinaFaso", 2016, "deltamethrin", 1, NA, NA,
    "bioassay: Table 1 (98 tested, 6%, dead derived); the S4 sheet gives 92 tested, 0 dead for deltamethrin",
  "hughes2020", "hughes2020_Tengrela_2016wild", "PermaNet 2.0", "Tengrela_BurkinaFaso", 2016, "deltamethrin", 1, NA, 167,
    "hut: 167 of 169 with known fate (printed % and CI need 167), dead derived from %; bioassay collected 2018, 2 years after",
  "hughes2020", "hughes2020_Tengrela_2017wild", "PermaNet 2.0", "Tengrela_BurkinaFaso", 2017, "deltamethrin", 1, NA, 140,
    "hut: 140 of 144 with known fate (printed % and CI need 140), dead derived from %; bioassay collected 2018 (same test as the 2016 run)",
  "kweka2019", "kweka2019_MAGNet", "MagNet LN (unwashed)", "Zeneti_Tanzania", NA, "permethrin", 1, NA, NA,
    "An. funestus; bioassay dead derived from %; trial year not printed",
  "kweka2019", "kweka2019_MAGNet", "DuraNet LN (unwashed)", "Zeneti_Tanzania", NA, "permethrin", 1, NA, NA,
    "An. funestus; bioassay dead derived from %; the same arm (288/12) is printed in Tungu 2021 (Veeralin trial), used once",
  "kweka2019", "kweka2019_MAGNet", "Interceptor (unwashed)", "Zeneti_Tanzania", NA, "permethrin", 1, NA, NA,
    "An. funestus; bioassay dead derived from %",
  "syme2021", "syme2021_cove_2018", "DuraNet", "Cove_Benin", 2018, "alpha-cypermethrin", 1, NA, NA,
    "hut mortality at 72 h (24 h not reported)",
  "ngufor2022", "ngufor2022_cove_2017", "Olyset Net", "Cove_Benin", 2017, "permethrin", 1, NA, NA,
    "holding time not stated, taken as 24 h",
  "nounagnon2025", "nounagnon2025_cove_2022", "Royal Sentry 2.0", "Cove_Benin", 2022, "alpha-cypermethrin", 1, NA, NA, "",
  "agbevo2025", "agbevo2025_Cove", "DuraNet unwashed", "Cove_Benin", 2018, "alpha-cypermethrin", 1, 100, NA,
    "bioassay: % from Results text only (Fig. 2), n 'approximately 100' per the Methods",
  "agbevo2025", "agbevo2025_Mibellon", "DuraNet unwashed", "Mibellon_Cameroon", 2018, "alpha-cypermethrin", 1, 100, NA,
    "An. funestus; bioassay: % from Results text only (Fig. 2), n 'approximately 100'",
  "agbevo2025", "agbevo2025_Mbe", "DuraNet unwashed", "Mbe_Cotedivoire", 2018, "permethrin", 1, 100, NA,
    "bioassay: permethrin 'about 15%' from Results text (alpha-cypermethrin not printed), n 'approximately 100'; text and Fig. 2 disagree")
rows <- pmap_dfr(spec, function(key, trial_id, net_label, site_label, year, b_ins, b_row, b_n_assumed, N_h_use, flags) {
  a <- rd(key, "arms") %>% filter(.data$trial_id == !!trial_id, .data$net_label == !!net_label)
  stopifnot(nrow(a) == 1, a$net_class == "pyrethroid-only", a$wash_status == "unwashed", a$host == "human",
            !str_detect(a$hut_design, "Ifakara"))
  tp <- if (!is.na(a$n_dead_24h)) 24 else 72
  b <- rd(key, "bioassays") %>% filter(str_detect(coalesce(.data$trial_id, .env$trial_id), fixed(.env$trial_id)), insecticide == b_ins,
                                       coalesce(dose_multiplier, "1") == "1", is.na(synergist) | synergist == "",
                                       str_detect(test, "WHO"),
                                       str_detect(species, "funestus") == str_detect(a$species, "funestus"))
  b <- b[b_row, ]
  n_b <- coalesce(num(b$n_tested), b_n_assumed)
  tibble(key, row_c = NA_integer_, trial = trial_id, site_label, year, net = a$net_product, species = a$species,
         N_h = coalesce(N_h_use, num(a$n_total)), D_h = num(if (tp == 24) a$n_dead_24h else a$n_dead_72h), hut_timepoint_h = tp,
         N_b = n_b, D_b = coalesce(num(b$n_dead), floor(num(b$pct_mortality) * n_b / 100 + 0.5)),
         bioassay = paste(b$test, b$insecticide, b$concentration, b$species, b$stage_generation),
         bioassay_n_default = is.na(num(b$n_tested)), flags = flags,
         hut_source = a$counts_source, bioassay_source = b$counts_source, doi = a$doi)
})
print(rows %>% filter(if_any(c(N_h, D_h, N_b, D_b), is.na)) %>% select(trial, net, N_h, D_h, N_b, D_b)); stopifnot(!anyNA(rows %>% select(N_h, D_h, N_b, D_b)))
write_csv(rows, file.path(V, "new_pyr_rows.csv"))
print(rows %>% select(trial, site_label, net, N_h, D_h, hut_timepoint_h, N_b, D_b, bioassay_n_default) %>% mutate(trial = str_trunc(trial, 26)))
