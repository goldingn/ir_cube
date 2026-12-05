data_v7: joint_v4/data_v6 with the bioassays on conditioned samples removed (3 Dec 2026) and the number tested imputed
where the source prints none (4 Dec 2026)
DATA ONLY: nothing was fitted. Every file is a byte copy of data_v6 except bioassays.csv, changes.csv (30 rows appended)
and this README (and nearby_exclusions.csv, new). Built by ../build_audit.py (with ../impute_n.R); per-row verdicts and
quotes in ../audit.csv.

Rule: drop a bioassay only when its tested mosquitoes were selected by another test or exposure (survivors of hut, net,
tunnel or cone exposure; adults collected from treated-net huts; offspring selected by exposure). No other reason.

DROPPED (2 rows, 1 paper)
  Nash trial 12 (Mabogini_Tanzania), Mosha 2008, An. arabiensis
    permethrin 0.75%    N 100, D 96   test_id BA-Nash_trial_12-per-100-96
    deltamethrin 0.05%  N 100, D 100  test_id BA-Nash_trial_12-del-100-100
    Abstract (Europe PMC PMID 18510817; full text paywalled): "Anopheles arabiensis survivors collected from the verandahs
    of the experimental huts and tested on 0.75%-permethrin and 0.05%-deltamethrin papers, in World Health Organization
    susceptibility kits, showed mortalities of 96% and 100%".

POPULATIONS LOSING ALL OWN BIOASSAYS
  Nash trial 12 (population "Nash trial 12"; one trial). It now falls back to the IR cube / nearby bioassays like the
  other populations without an own test.

COUNTS
  bioassays 92 -> 90. Trials 75, arms 311 unchanged.

## Number tested not printed (4 Dec 2026, Nick)
Rule: where a source prints the % mortality of a bioassay but not the number tested (a stated range such as '4
replicates of 20-25' counts as not printed), the extraction (bioassays_all/data_bioassays_all.csv) records N, D = NA,
the % in pct_printed and flag N_not_printed. Here the number tested is imputed as the IR cube data preparation does
(R/prep_bioassays.R): N = infer_sample_size(%) from the repository's R/functions.R (the number closest to 100 in
50-200 that gives a whole number dead, else 100), D = round(N x % / 100); flag N_imputed. This replaces the
extraction's N = 50 default and data_v5's rule 4 (N = lower bound x replicates for a stated range), both removed
(their tags derived_D, N_default_50, v5_N_range_lower_bound dropped on these rows). The same rule applies to the
digitised figure-only tests with no N printed or stated (bioassays_all/digitised/digitised.csv, flag N_not_printed, the %
read from the figure in pct_used; before, N = 50 by default). 30 rows (15 extracted, 15 digitised); each is a row of
changes.csv (arm_id = test_id, field N/D, old and new N/D, the reason). No other row changed.
  test_id                                   printed %   data_v6 N/D   data_v7 N/D
  BA-Nash_trial_8-per-50-22                  43.9        80/35         100/44     (range stated: batches of 20-25, >= 4)
  BA-Nash_trial_8-del-50-5                   10.6        80/8          100/11     (range stated)
  BA-Nash_trial_9-per-100-29                 29.0        50/15         100/29
  BA-Nash_trial_9-del-100-29                 28.8        50/14         125/36
  BA-Nash_trial_13-per-50-4                  8           50/4          100/8
  BA-Nash_trial_13-del-50-6                  12          50/6          100/12
  BA-Nash_trial_21-per-100-22                22          50/11         100/22
  BA-Nash_trial_26-per-50-29                 56.7        50/28         100/57
  BA-Nash_trial_35-per-50-26                 52.6        50/26         100/53
  BA-dual_w22-alp-50-29                      57          50/29         100/57
  BA-dual_w32-per-50-30                      59.55       80/48         100/60     (range stated: 4 replicates of 20-25)
  BA-dual_w32-del-50-35                      70.21       80/56         100/70     (range stated)
  BA-dual_w32-alp-50-17                      34.4        80/28         125/43     (range stated)
  BA-pbo_menze2020_mibellon_2016-per-50-24   48.88       50/24         100/49
  BA-pbo_menze2020_mibellon_2016-del-50-19   38.34       50/19         100/38
  Digitised (% read from the figure; data_v6 N = 50 by default):
  test_id                                   read %   data_v6 N/D   data_v7 N/D
  BA-dual_w30-alp-50-1-dig6                  1.09     50/1          100/1      (Sanou 2026, Tengrela 2019)
  BA-dual_w30-alp-50-1-dig7                  2.88     50/1          100/3      (2020)
  BA-dual_w30-alp-50-1-dig8                  2.70     50/1          100/3      (2021)
  BA-dual_w30-del-50-1-dig9                  1.83     50/1          100/2      (2019)
  BA-dual_w30-del-50-1-dig10                 2.62     50/1          100/3      (2020)
  BA-dual_w30-del-50-2-dig11                 4.35     50/2          100/4      (2021)
  BA-dual_w31-alp-50-2-dig12                 3.58     50/2          100/4      (Sanou 2026, Tiefora 2019)
  BA-dual_w31-alp-50-5-dig13                 9.26     50/5          100/9      (2020)
  BA-dual_w31-alp-50-4-dig14                 8.61     50/4          100/9      (2021)
  BA-dual_w31-del-50-5-dig15                 9.94     50/5          100/10     (2019)
  BA-dual_w31-del-50-7-dig16                 13.67    50/7          100/14     (2020)
  BA-dual_w31-del-50-11-dig17                21.43    50/11         100/21     (2021)
  BA-dual_w28-per-50-0-dig18                 0.00     50/0          100/0      (Oruni 2024, Nov 2023)
  BA-dual_w28-alp-50-2-dig19                 3.92     50/2          100/4      (Nov 2023)
  BA-dual_w28-del-50-1-dig20                 1.74     50/1          100/2      (Nov 2023)
  N is the number of mosquitoes tested and D the number dead 24 h after exposure (counts).
  Not changed (N not printed but entered otherwise): Nash trial 24 deltamethrin 50/50 (Nash's imputation from a statement,
  no test result printed; data_v5 rule 2 kept the current value); N stated approximately ('approximately 100': Agbevo
  2025, digitised Agbevo rows) or as single replicate numbers ('four batches of 25': Corbel 2010, Alou 2026); N from a
  compilation (Nash trials 16, 37; Adeogun 2012).

## Nearby exclusions in the Stan data (4 Dec 2026, Nick)
nearby_exclusions.csv is applied in the Stan data export (nearby_v2/common.R: nearby_for drops the listed rids when the
data folder has this file). In the 25 km +-3 y set it removes 9 records: rid 3863 (Corbel 2010), 9229, 9232, 9239,
9249, 9250, 9251 (Djegbe 2011), 9857, 9879 (Adeogun 2012).

NOT DROPPED BUT UNVERIFIED (22 rows; see ../audit.csv): the paper does not say where the tested adults came from, or no
methods could be obtained. They stay in the data.

## Nearby (IR cube) bioassay exclusions (3 Dec 2026, Nick's rule)
nearby_exclusions.csv: IR cube records never used as nearby bioassays (rid = row of joint_v4_nearby/nearby/records.csv).
Rule: a record that is a copy of a trial's own bioassay, or another test from the same paper on the same population
(same site, same species), is not independent evidence about the site and is excluded. Conditioned tests (hut
survivors: Mosha 2008, rids 518/519) are excluded under the trial-bioassay rule. Same paper but another population
(Djegbe 2011's other sites; Menze 2018's An. gambiae s.s. tests, the own rows being An. funestus) are kept.
Source: ../nearby_duplicates.csv (sweep of all 11,365 IR cube pyrethroid records). Copies already removed by
build_nearby.R are listed too, so the list stands alone if the nearby set is rebuilt on data_v7.
DECIDED (3 Dec): rid 10200, Mosha 2008a (TMIH 13:644-652, doi 10.1111/j.1365-3156.2008.02058.x), Mabogini 2006
deltamethrin 100/100 is KEPT. Methods p 645: "Standard WHO resistance tests were carried out by exposing wild caught
C. quinquefasciatus and A. arabiensis mosquitoes to insecticide test papers in WHO test kits"; Results p 646:
"Anopheles arabiensis showed 100% mortality on deltamethrin test papers in resistance tests ... (n = 100 mosquitoes
per test)". Wild-caught, origin unstated, not stated to be hut survivors: same status as the Zeneti wild-adult tests,
which are kept (exclusion needs evidence of conditioning).

## Full-text check of every source (4 Dec 2026, afternoon)
Every paper behind the review page's rows was read in full, including the nine read before only from abstracts or
compilations (PDFs supplied by Nick; copies of all papers in ~/Dropbox/github/ir_cube/data/raw/papers/, INDEX.csv there;
not in git). Values against the papers, the bioassay audit question, hut holding times and the species of the hut counts:
one row per checked value in ../fulltext_check_2026-12-04.csv (paper, item, field, ours, paper, status, action, short
quote, location). Only the agreed rules were applied:
  N not printed: BA-Nash_trial_24-del-50-50 (Tungu 2010 Results p. 6 prints 100% mortality, no N; data_v5 rule 2 had kept
    Nash's imputed 50/50 as 'no result printed'): N, D = NA in the extraction, imputed 100/100 here (changes.csv). The only
    value change; the _v7 Stan data were rebuilt and differ from before only in that test's N_b (50 -> 100).
  Conditioned-sample drop: Mosha 2008 confirmed from the Methods (p. 368: the tests were on "'24-h survivors' of An.
    arabiensis, collected from the verandah traps of huts in which untreated nets and permethrin-treated nets had been
    tested"); still dropped. N = 100 is printed (p. 370).
  Audit verdicts (../audit.csv): Adeogun 2012 and Ngufor 2016 (Sci Transl Med) unverified -> keep (reared from larvae);
    Tungu 2010 still unverified (adults "collected from huts at the start of the trial", which huts not stated).
  Adeogun 2012's 140/106 and Ngufor 2016's 100/10 are now from the papers (Table 1; Results + Methods 4 x 25): same values.
No arm, trial or other bioassay value changed. Items the rules do not settle are listed for Nick in the check's report
(action for_Nick in the CSV), not applied.

Nick's decisions on the full-text check (4 Dec 2026, evening)
--------------------------------------------------------------
Inputs: bioassay_audit/fulltext_decisions/ (set.csv: values or flags set; new_trials.csv, new_arms.csv, new_bioassays.csv:
rows added; hut_design.csv: hut designs the papers state; tchouakui2023_fig6.csv: the Fig. 6 reading). Each row carries
Nick's decision, a quote and its location; build_audit.py applies them after the imputation and logs each to changes.csv
(source starting "Nick 4 Dec (<item>)"). New rows are appended at the end of each file, so existing rows keep their order.
  - Years: Nash trial 35 2015 -> 2016 (Tungu 2021); dual_w21 2022.5 -> 2023 (Syme 2025); dual_w26/27 2021 -> 2020 (Martin
    2024a, start year); Nash trial 9 year_imputed TRUE (Kweka 2017 prints no trial dates).
  - A29/A30 (Fagbohoun 2026): S2 Table's new Interceptor G2 columns swapped: text p. 13 (59% at 6 months, 67% at 24),
    Fig. 4 and S2's own deterrence, blood-feeding and corrected-mortality values all reconcile only with A29 = 73/43, A30 = 166/112.
  - A2 d24 = 338 (N'Guessan 2016 S1 immdead, as P20/U13). Tchouakui 2023 d24 = Table S1 'Immediate Mortality' (D47 19, Q48
    43, A49 87, U75 6): Fig. 6's two series are Table S1's immediate and overall 72 h %, so no other 24 h count exists.
  - Added: B45 (N'Guessan 2010 Olyset Net 197/54), B46 (Allossogbe 2017 LifeNet 362, 33 dead back-calculated from the
    Abbott-corrected 3.56%), Syme 2023b trial 2 on dual_w20 (U77, Q63, A52, A53; 72 h), new trial pbo_alou2026_Lupiro
    (Lupiro, Tanzania, Nov-Dec 2020, Ifakara huts, An. arabiensis; B47, Q59-Q62, 24 h; no untreated arm printed; three
    Table S1 bioassays, N = 4 x 25, Feb 2021; the Methods text gives other % for the same tests).
  - Adeogun 2012 Table 1: An. arabiensis permethrin 102/102 pooled with the An. gambiae s.s. 140/106 (242/208), and a new
    deltamethrin row pooling 132/105 and 118/118 (250/223), as rule 6 (hut counts pool both species).
  - Flags only: dual_w28 Nov-23 tests (Oruni 2024 Fig. 4) text_figure_conflict -> _resolved (kept; the Methods sentence is a
    known inconsistency of the paper); dual_w1 conflict(oumbouke2019b) -> conflict_resolved (32% kept as printed).
  - Not changed (Nick): Bayili 2017 values; dual_w31's (Sanou 2026, Tiefora) 2019 bioassays, kept (resolved by Nick 4 Dec;
    the trial year is not changed: evidence with Nick). No values or flags change, so no changes.csv row.
Products: share_v1/products/product_key.R now reads this folder's arms.csv; LifeNet appended as product 21
(product_index.csv); procurement/survey_product_weights.R maps the survey's Lifenet brand to it.

## Resistance markers (5 Dec 2026)
markers.csv: frequencies of genetic markers of insecticide resistance reported in the papers behind data_v7. CONTEXT DATA
ONLY: no fit reads it, and no other data_v7 file changed. Built by ../build_markers.py (all values typed there with their
quotes; PDFs in ../../review_artifact/pdf/). The rows are also on the review page (ids = marker_id).
Rule: record every allele frequency a paper reports from its own genotyping of a field population at a data_v7 trial
site, in random samples and in samples selected by an exposure or outcome; record how the sample was selected
(sample_selection) and, for selected samples, the exposure and its totals so the population frequency can be reweighted
later. Not recorded: values a paper cites from other studies (listed in the report, not here); laboratory colonies and
laboratory hybrid crosses (Tchouakui 2023 NKOL/KIS, Oruni 2026 FANG x Mayuge, Djokotagne 2025 FANG x Mibellon/Mayuge);
gene expression (qPCR) and synergist tests; localities that are not trial sites. Where the same hut mosquitoes are split
several ways (alive/dead, fed/unfed, room/veranda), only the alive/dead split is recorded (Menze 2020, Tchouakui 2023).
sample_selection values:
  random_larvae         larvae collected at the site and reared, not exposed or not selected
  random_adult          adults not selected by exposure or outcome: indoor-resting or other field collections, an
                        untreated-hut collection with live and dead together, F1 of such adults
  bioassay_unsplit      subsample of mosquitoes that went through bioassays, alive and dead together (proportions not
                        stated); exposure does not change genotype, selection on outcome would
  bioassay_alive        survivors of a bioassay (WHO tube, bottle or cone); exposure = insecticide and concentration or net
  bioassay_dead         killed in a bioassay
  hut_alive             collected alive in a hut arm (arm_id where the arm is in arms.csv; untreated arms flagged)
  hut_dead              collected dead in a hut arm
  hut_unsplit_treated   from a treated-net hut, not split by outcome (none found)
  hut_pooled_arms       hut collections pooled over arms, treated and untreated, live and dead (Sanou 2026 Table 2)
  offspring_selected    offspring of selected mosquitoes (none found)
  other                 anything else, with a note (none used)
Columns: marker_id (GM-<paper>-<k>, stable); paper_id; paper_trials (trials the paper is linked to on the review page);
site (as trials.csv); site_trials (all trials.csv trials at that site); collection_year (as printed, with the paper's own
caveats); species (as printed; molecular form noted); marker_class (target_site, metabolic); marker (Vgsc L1014F = L995F in
An. gambiae numbering, Vgsc L1014S, Vgsc N1575Y, Ace-1 G119S, Ace-1 N485I (An. funestus), Rdl A296S, GSTe2 L119F, CYP6P9a,
CYP6P9b, CYP9K1 G454A, 4.3kb SV, 6.5kb SV); allele (the resistant allele); freq (resistant allele frequency: proportion of
alleles, 0-1; NA where only a bound is printed); freq_printed (as printed, % or proportion); freq_how (printed,
from_genotype_counts = (2 RR + RS) / (2 n), from_genotype_percent = RR% + RS%/2 with the % printed in a figure,
read_from_figure = the same from bar heights read to about 2 percentage points); n_genotyped (mosquitoes genotyped, count;
NA if not printed, never imputed); genotypes (counts, or % where marked); sample_selection (above); sample_type;
exposure (insecticide, concentration, test; or hut arm); arm_id (arms.csv id if the arm is in data_v7); outcome_group;
exposure_n_total, exposure_n_dead (mosquitoes in the exposure the genotyped ones were drawn from: tested/collected and
dead, counts; NA if not printed); exposure_pct_dead_printed (% mortality of that exposure, where only % is printed);
exposure_totals_source (where those are printed; 'same test as' a data_v7 bioassay where it is the same test);
in_pooled_row (for split rows that are also pooled in a random_adult row: that row's id; do not add both); flags
(read_from_figure, N_not_printed, sampling_unclear, bound_only, untreated_arm, fed_unfed_balanced = genotyped hut sample
drawn with equal numbers fed and unfed, pooled_from_split_rows); location; quote (exact text or table/figure cells); note.
COUNTS: 220 rows from 12 papers; random samples 81 rows (random_adult 77, random_larvae 4) from 5 papers (Toe 2018,
Ngufor 2014a untreated hut pooled, Menze 2018, Djokotagne 2025, Oruni 2024); selected samples 139 rows (hut_alive 43,
hut_dead 47, bioassay_alive 12, bioassay_dead 11, bioassay_unsplit 20, hut_pooled_arms 6); 78 selected rows (Ngufor 2014a,
Ngufor 2014b, Menze 2020 hut) have both exposure totals printed. Sites: Mayuge 64, Tiassale 42, VDK 36, Mibellon 26, Elende
25, Tengrela 13, Tiefora 9, Kolokope 2, Malanville, Pitoa, New Bussa 1 each.
