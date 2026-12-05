## Churcher et al. 2024 fit bioassays against the IR cube

**Answer:** without selecting on low values, the trials' bioassays sit low against our model but almost never outside it. 33 of 34 fall inside the full model's 95% interval for a single new bioassay of their n (the one miss is Koudou 2009, below). As a group they sit in the lower half: median PIT 0.26, mean 0.34, 24 of 34 below 0.5, and the uniformity test rejects (KS p = 0.008). Stage 1 alone fits badly: 12 of 34 below its interval, median PIT 0.06.

**What I ran:**
- **Bioassays:** the 51 fitted rows are 42 distinct trial × bioassay entries. Trial 22's and trial 23's three nets each share one bioassay, and trials 17 and 18 share one.
- **Excluded from the PIT summaries:** the 5 *An. funestus* bioassays (our model covers only the *An. gambiae* complex), trial 27 (bioassay insecticide not named), and trial 34 (probable duplicate of trial 15).
- **Exact draws** for all four pyrethroids. Alpha-cypermethrin was needed for Malima 2013 and took 10 min, peaking at 5.2 GB (11:18–11:28 AWST). The prediction run took 4 min and peaked at 8.5 GB.
- I checked free memory before each R job and ran one at a time. The repo is unchanged.

**1. PIT distribution** (PIT = predictive probability of a result below the observed one; uniform if the model is calibrated):

| Deciles of PIT, 0–0.1 … 0.9–1 | Number of bioassays |
|---|---|
| Full model | 4, 10, 5, 2, 3, 3, 4, 1, 1, 1 |
| Stage 1 alone | 18, 4, 2, 2, 1, 1, 1, 0, 3, 2 |

- The low placement is West African: West-hut median 0.22 (21 of 24 below 0.5). East-hut median 0.62 (3 of 10 below 0.5).
- Caveat: the bioassays are not independent, since several come from the same stations (Vallée du Kou, Cové, Kolokopé).

**2. Compact table** below: bioassays under 30% mortality in this fit.

**3. Our data against Nash's entries:**
- **Overall:**
  - 10 bioassays are the same in both.
  - 15 differ in at least one field.
  - 17 are not in our data: 5 *An. funestus*, 3 unpublished, 2 dropped by our cleaning because the raw record has no year (Corbel's Pitoa 2008 bioassay; Ngufor 2014 Tiassalé), and the rest are in no database.
- **Where the paper shows ours is wrong:**
  - Koudou 2009 deltamethrin is recorded at 0.50% (paper: 0.05%), so the model never sees it.
  - Corbel's years are off: Malanville 2005 (paper: 2008) and Vallée du Kou 2008 (paper: 2007).
  - Malima 2008's coordinates read 5°13′S 38°39′E as decimal degrees, putting it 30 km away.
  - Kweka 2017 is dated 2017, but the paper was received in November 2015.
  - Toé 2018 at VK5 is placed 40 km north-west of VK5. Probably wrong, but the paper isn't accessible to confirm.
- **Where ours is right and Nash's is not:**
  - Ngufor 2017: the paper's Table S1 gives 8/106 and 10/103 (June–August 2015); Nash has n = 100.
  - Koudou 2011: Nash imputed n = 50; the paper implies at least 80 tested.
- **Doubtful Nash entries:**
  - Tungu 2010's "100%" is a statement that local mosquitoes are susceptible, not a reported test; our record copies the same statement.
  - Guillet 2001's "pyrethroid 100%" contradicts the abstract, which calls the population highly resistant.
  - Pennetier 2013's 22% is not in the paper's main text; 22% appears there only as control-hut exophily.
  - The unpublished Cové 2018 trial's 8% and 12% are identical to N'Guessan 2016's results.
  - Nash's estimated years for N'Guessan 2016 (2012) and Ngufor 2016 *Sci Transl Med* (2010) can't be checked.
- **Test details:** wherever the paper states them, the tests are WHO tube tests with 24 h holding. Abbott correction is stated only by Asale and Kweka (when control mortality exceeded 5%).

**Do data problems explain the unusual ones?**
- **Koudou 2009 (PIT 0.02):** the low result is real resistance. The EHT entry matches the paper; our dose error kept the model from seeing it.
- **Cové bioassays (N'Guessan PIT 0.04, Ngufor *Sci Transl Med* 0.07):** largely a question of year. Cové's published bioassays begin in 2013, and the model's Cové mortality falls about 7 points a year. A year later, N'Guessan's deltamethrin result has a 0.07 probability of being this low.
- **Kweka (PIT 0.10):** also a year question; Nash's 2013 estimate puts the model at 64–66%.
- **The rest (PIT 0.1–0.3):** Ketoh, Ngufor 2014, Toé at Tengrela, Asale and Bayili are correct in both datasets. They read low because the map is smooth and excludes site-level effects, not because of data entry.

**Compact table.** All values in %. "e" marks Nash's estimated year. * = n imputed by Nash. "Full model" = posterior mean [95% CrI]. "1-assay PI" = 95% interval for one new bioassay of that n; "In" = whether the observed value falls inside it. "Map" = in-sample map value at our record. "Station" = pooled mortality of the station's other records within 10 km and ±2 years (number of records in brackets).

| Bioassay | Year | Observed (n) | Full model | Stage 1 | 1-assay PI | PIT | In | Our data | Map | Station |
|---|---|---|---|---|---|---|---|---|---|---|
| Bayili VK7 deltamethrin | 2014 | 0.0 (113) | 13 [8–19] | 29 | 0–55 | .11 | y | not in | – | 36 (2) |
| Ketoh lambda-cyhalothrin | 2013 | 1.2 (85) | 19 [6–42] | 30 | 0–81 | .16 | y | same | 19 | – |
| Bayili VK7 permethrin | 2014 | 1.8 (114) | 13 [7–21] | 24 | 0–62 | .26 | y | not in | – | 35 (2) |
| Ngufor VK5 deltamethrin | 2011 | 2.0 (100) | 22 [14–32] | 49 | 0–72 | .11 | y | same | 22 | 36 (3) |
| Toé VK5 deltamethrin | 2014e | 2.5 (163) | 13 [8–19] | 29 | 0–61 | .26 | y | differs: site | 22 | 36 (2) |
| Toé VK5 permethrin | 2014e | 5.2 (153) | 13 [7–21] | 24 | 0–59 | .40 | y | differs: site | 22 | 13 (6) |
| Ketoh permethrin | 2013 | 7.5 (80) | 33 [18–52] | 42 | 0–88 | .14 | y | same | 33 | – |
| N'Guessan Cové permethrin | 2012e | 8.0 (50*) | 32 [18–49] | 49 | 0–88 | .18 | y | not in | – | 36 (2) |
| Ngufor 2017 Cové permethrin¹ | 2015 | 8.0 (100) | 23 [13–36] | 33 | 0–76 | .28 | y | differs: n (ours right) | 22 | 13 (6) |
| Ngufor unpublished Cové permethrin | 2018e | 8.0 (100) | 18 [9–29] | 24 | 0–71 | .36 | y | not in | – | 12 (4) |
| Koudou deltamethrin | 2009 | 10.0 (50*) | 65 [48–80] | 77 | 16–100 | .02 | **n** | differs: dose (ours wrong) | – | – |
| Ngufor 2017 Cové deltamethrin¹ | 2015 | 10.0 (100) | 37 [25–50] | 58 | 2–91 | .14 | y | differs: n (ours right) | 40 | 18 (4) |
| Ngufor *Sci Transl Med* Cové permethrin | 2010e | 10.0 (100) | 52 [33–69] | 74 | 5–96 | .07 | y | not in | – | – |
| N'Guessan Cové deltamethrin | 2012e | 12.0 (50*) | 59 [43–73] | 77 | 10–98 | .04 | y | not in | – | 8 (1) |
| Ngufor unpublished Cové deltamethrin | 2018e | 12.0 (100) | 19 [11–29] | 35 | 0–68 | .43 | y | not in | – | 18 (4) |
| Toé Tengrela permethrin | 2014e | 13.9 (101) | 24 [14–36] | 22 | 0–77 | .38 | y | same | 24 | 33 (1) |
| Ketoh deltamethrin | 2013 | 14.9 (74) | 34 [21–48] | 50 | 0–85 | .24 | y | same | 34 | 4 (1) |
| Asale deltamethrin | 2011 | 18.8 (80) | 43 [29–57] | 51 | 2–92 | .20 | y | same | 37 | 24 (4) |
| Pennetier Malanville permethrin | 2011 | 22.0 (100) | 49 [32–66] | 53 | 3–96 | .19 | y | not in | – | 54 (5) |
| Corbel VK7 deltamethrin | 2007 | 23.0 (100) | 57 [42–71] | 76 | 9–97 | .12 | y | differs: year (ours wrong) | 50 | – |
| Kweka permethrin | 2013e | 29.0 (100) | 66 [53–77] | 80 | 13–99 | .10 | y | differs: year, site | 49 | 74 (7) |
| Kweka deltamethrin | 2013e | 29.0 (100) | 64 [52–76] | 83 | 13–99 | .11 | y | differs: year, site | 49 | 71 (7) |

¹ Trial 34 (the WHOPES report of the same trial, n imputed 50) gives the same model values and match.

**Held-out (cross-validation) scores of our records**, as map prediction / PIT:
- Ngufor 2017 Cové deltamethrin: 51% / 0.06 (forecast from 2014).
- Toé Tengrela: 3% / 0.91.
- Asale: 59% / 0.09 (spatial blocks).
- Kweka: 70% / 0.09 (deltamethrin) and 47% / 0.29 (permethrin).

Files are in `/home/nick/ir_cube_checks/2026-11-30_epi_impact/irc_check/eht_check_churcher/`:
- compact_table_low.csv
- all_bioassays.csv
- pit_summary.csv
- pit_deciles.csv
- pit_by_bioassay.csv
- record_comparison_final.csv
- mismatches.csv
- raw_candidates.csv
- station_residuals.csv
- eht_rows.csv
- final_tables.R