data_v7: joint_v4/data_v6 with the bioassays on conditioned samples removed (3 Dec 2026) and the number tested imputed
where the source prints none (4 Dec 2026)
DATA ONLY: nothing was fitted. Every file is a byte copy of data_v6 except bioassays.csv, changes.csv (15 rows appended)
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
(their tags derived_D, N_default_50, v5_N_range_lower_bound dropped on these rows). 15 rows; each is a row of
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
  N is the number of mosquitoes tested and D the number dead 24 h after exposure (counts).
  Not changed (N not printed but entered otherwise): Nash trial 24 deltamethrin 50/50 (Nash's imputation from a statement,
  no test result printed; data_v5 rule 2 kept the current value); the 15 digitised Sanou 2026 / Oruni 2024 rows (N = 50
  default of the digitising rule, bioassays_all/digitised); N stated approximately ('approximately 100': Agbevo 2025,
  digitised Agbevo rows) or as single replicate numbers ('four batches of 25': Corbel 2010, Alou 2026).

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
