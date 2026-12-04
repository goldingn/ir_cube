data_v7: joint_v4/data_v6 with the bioassays on conditioned samples removed (3 Dec 2026)
DATA ONLY: nothing was fitted. Every file is a byte copy of data_v6 except bioassays.csv (and this README).
Built by ../build_audit.py; per-row verdicts and quotes in ../audit.csv.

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
