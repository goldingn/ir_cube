## How the EHT bioassays below 30% mortality compare with the IR cube

**Bottom line.** 25 of the 27 comparable low EHT bioassays fall inside the full model's 95% interval for a single new bioassay of the EHT's n. They do not show the model is wrong. They sit in its lower tail, though: the median probability of a result this low or lower is 0.18. 25 of 27 are also below the 95% credible interval for population mortality. Stage 1 alone (the dynamical model) does much worse: only 12 of 27 fall inside its interval.

**What I ran.** I built 28 rows, one per trial × bioassay insecticide, from section 5 of the literature report and the `q5_*.csv` files. Trials 17 and 18 share one bioassay; trial 34 is kept but flagged as a probable duplicate of 15. For each "Est" year I also ran ±1 year, giving 61 site-years. The Kitau 2014 row is a ball bioassay on netting, not a discriminating-dose test, so I ran it but excluded it from the comparison.

All three pyrethroids involved use exact posterior draws:
- Permethrin was already cached.
- Deltamethrin took 20 min and peaked at 8.3 GB (10:26–10:46 AWST).
- Lambda-cyhalothrin took 10 min and peaked at 5.6 GB (10:47–10:57).
- I did not cache alpha-cypermethrin, because none of the bioassays use it.
- The prediction run took 3 min and peaked at 8.5 GB. Free memory was checked before each job, I ran one R job at a time, and the repo's git status is unchanged.

**Coordinates I looked up** (sources are in `eht_rows.csv`):
- **Tengréla:** 10°39′08″N, 4°49′28″W (Wikipedia). This matches the 30 Tengrela records in our data.
- **Lupiro:** 8.385°S, 36.670°E (Okumu et al. 2012, PLoS One 7:e30967).
- **Gilgel-Gibe:** centre of the region Asale 2014 prints.
- **Malanville:** "11°87N; 03°38E" read as decimal degrees, 11.87°N, 3.38°E.
- **Yaokoffikro:** Koffi et al. 2012 (Parasit Vectors 5:68) prints 5°1′W, 7°11′N but calls it "a suburban village of Bouaké". Tchicaya et al. 2014 puts it 35 km south of M'Bé, so I took 7°41′N as the main location. I ran the printed 7°11′N as a sensitivity check; it changes nothing material.

**How well the low EHT bioassays fit the model.**
- Within the 21 arms below 20%, the median gap is 19 points below the map; across the 6 arms at 20–30% it is 35 points (mean minus observed).
- Because these arms were picked for low mortality, some lower-tail placement is expected.
- The ±1-year variants agree: 51 of 60 variants are inside the interval.
- **The two clear misses are both at Yaokoffikro:**
  - **Darriet 1997, permethrin 1%:** 4% observed against a mean of 90% [79–96] (P = 0.0006). All the late-1990s permethrin data near Bouaké use 0.25% or 1% doses, not 0.75%. They are excluded from the model, so it has no local data there. Those records read 10–29%; the Darriet 1998 records at Yaokoffikro are 29/99 at 1% and 28/176 at 0.25%.
  - **Koudou 2009, deltamethrin:** 10% observed against 65% [48–80] (P = 0.02). The EHT's own bioassay is in our data (8/80), but is recorded at 0.50% deltamethrin where the paper says 0.05%. It is therefore excluded from the model, and it also sits at the 7°11′N coordinates.
- One more variant falls outside: N'Guessan 2016 deltamethrin, run at 2011 instead of the estimated 2012.

**Is the EHT's own bioassay already in our data?**
- **Yes, with the same counts or near-identical** (in-sample map value in brackets):
  - Ketoh ×3 (19%, 33%, 34%) and Ngufor 2014 at VK5 (22%);
  - Ngufor 2017 at Cové (22% permethrin, 37% deltamethrin);
  - Toé 2018 at Tengrela (24%) and Asale (37%);
  - Corbel 2010 (50%), Agossa (59%) and Kweka ×2 (49%). Our data date these three 2008, 2011 and 2017; the EHT tables date them 2007, 2012 and an estimated 2013.
- **No:** Bayili, Toé 2018 at VK5, N'Guessan 2016, Ngufor's Science Translational Medicine paper, Pennetier, Moore.
- **Unclear:** the unpublished trial 37. Its deltamethrin count, 12/100, is the same as Ngufor 2015's, but its permethrin count is not.
- **Held-out (cross-validation) scores** exist for 7 of these rows, shown as the held-out map prediction and PIT (the share of the predictive distribution below the observed value; low means the observation is unusually low for the model):
  - Ngufor 2017 at Cové, deltamethrin: 50% from the 2014 forecast, PIT 0.06;
  - Toé 2018 at Tengrela: 3% from the 2014 forecast, PIT 0.91 (the forecast was too low);
  - Asale: 59% in the spatial blocks, PIT 0.09;
  - Agossa: 70% in spatial interpolation, PIT 0.06;
  - Kweka: 70% (deltamethrin) and 47% (permethrin) from the 2014 forecast, PIT 0.09 and 0.29.

**Are the EHT results unusual compared with our other data at the same places and times?** I compared each with the other modelled records of the same insecticide within 10 km and ±2 years, excluding its own record.
- **Not unusual at Vallée du Kou (VK), Cové, Kolokopé and Tengrela.** Other local data are also low (Toé 2014 at VK: 1–3%; Cové 2015: 13–18%; Kolokopé: 4%), though some VK records are higher.
- **Unusual at the East African stations and Malanville.** The EHT values are far below the other local data:
  - Lower Moshi: 29%, against 71–74% (7 records);
  - Lupiro: 22%, against 72% (3 records);
  - Malanville: 22–24%, against 46–54%.

**Are there sites persistently below the map's smooth surface?** I measured this as the mean in-sample residual (observed minus map, in percentage points) of all modelled records within 10 km of each station, across all years. The percentile ranks it among West African pixels for the same insecticide.

| Station | Deltamethrin | Alpha-cypermethrin | Permethrin |
|---|---|---|---|
| Cové | −19 (10 records, 80% below the map; lowest of 226 pixels) | −18 (1st percentile) | −8 (21st percentile) |
| VK5 / VK7 | −8 / −9 (17th–19th percentile) | – | −2 / −7 |

- **Tengréla, Kolokopé and Malanville:** −3 to −8 (19th–37th percentile).
- **Yaokoffikro:** +3 to +5.
- **East Africa:**
  - Lower Moshi: +8 to +13 (88th–89th percentile, ranked against East African pixels);
  - Lupiro: +4 to +6;
  - Gilgel-Gibe: about 0.

So Cové is the one clear site that stays persistently below the smooth surface, which the model attributes to its pixel and study-year terms. VK is moderately below. The low East African EHT bioassays are one-off low readings against higher local data, not a site effect.

**Limitations.**
- Seven bioassays have n imputed as 50 (marked *).
- Nash's estimated years are uncertain, though the ±1-year variants change little.
- The rows were selected on low mortality, so the predictive probabilities lean low by construction.

**Compact table.** All values are % mortality. "In PI" is whether the observed value falls inside the full model's 95% interval for one new bioassay of that n. "Own in data" gives the in-sample map value in brackets. "Station" is the pooled mortality of the station's other records (10 km, ±2 years), with the record count in brackets. "e" marks a Nash estimated year.

| Trial (insecticide) | Year | Observed (n) | Full model [95% CrI] | Stage 1 | 1-bioassay PI | In PI | Own in data | Station |
|---|---|---|---|---|---|---|---|---|
| Bayili VK7 (deltamethrin) | 2014 | 0.0 (113) | 13 [8–19] | 29 | 0–57 | yes | no | 36 (2) |
| Bayili VK7 (permethrin) | 2014 | 1.8 (114) | 13 [7–21] | 24 | 0–66 | yes | no | 35 (2) |
| Ketoh Kolokopé (lambda-cyhalothrin) | 2013 | 1.2 (85) | 19 [6–42] | 30 | 0–78 | yes | yes (19) | – |
| Ketoh (permethrin) | 2013 | 7.5 (80) | 33 [18–52] | 41 | 0–86 | yes | yes (33) | – |
| Ketoh (deltamethrin) | 2013 | 14.9 (74) | 34 [21–48] | 50 | 0–88 | yes | yes (34) | 4 (1) |
| Ngufor 2014 VK5 (deltamethrin) | 2011 | 2.0 (100) | 22 [14–32] | 49 | 0–73 | yes | yes (22) | 36 (3) |
| Toé VK5 (deltamethrin) | 2014e | 2.5 (163) | 13 [8–19] | 29 | 0–58 | yes | no | 36 (2) |
| Toé VK5 (permethrin) | 2014e | 5.2 (153) | 13 [7–21] | 24 | 0–61 | yes | no | 13 (6) |
| Darriet Yaokoffikro (permethrin 1%) | 1997e | 4.0 (50*) | 90 [79–96] | 91 | 46–100 | **no** | no | – |
| N'Guessan Cové (permethrin) | 2012e | 8.0 (50*) | 32 [19–49] | 48 | 0–90 | yes | no | 36 (2) |
| N'Guessan Cové (deltamethrin) | 2012e | 12.0 (50*) | 59 [43–73] | 77 | 10–100 | yes (P 0.05) | no | 8 (1) |
| Ngufor unpublished Cové (permethrin) | 2018e | 8.0 (100) | 18 [9–29] | 24 | 0–72 | yes | no | 12 (4) |
| Ngufor unpublished Cové (deltamethrin) | 2018e | 12.0 (100) | 19 [11–29] | 35 | 0–73 | yes | unclear | 19 (4) |
| Ngufor 2017 Cové (permethrin)¹ | 2015 | 8.0 (100) | 23 [13–36] | 32 | 0–77 | yes | yes (22) | 13 (6) |
| Ngufor 2017 Cové (deltamethrin)¹ | 2015 | 10.0 (100) | 37 [25–50] | 58 | 1–88 | yes | yes (37) | 18 (4) |
| Koudou Yaokoffikro (deltamethrin) | 2009 | 10.0 (50*) | 65 [48–80] | 77 | 14–100 | **no** | yes, not modelled | – |
| Ngufor Science Transl Med Cové (permethrin) | 2010e | 10.0 (100) | 51 [33–69] | 73 | 3–97 | yes | no | – |
| Toé Tengrela (permethrin) | 2014e | 13.9 (101) | 24 [14–37] | 22 | 0–76 | yes | yes (24) | 33 (1) |
| Asale Gilgel-Gibe (deltamethrin) | 2011 | 18.8 (80) | 43 [29–57] | 51 | 2–92 | yes | yes (37) | 24 (4) |
| Pennetier Malanville (permethrin) | 2011 | 22.0 (100) | 49 [32–66] | 53 | 4–94 | yes | no | 54 (5) |
| Moore Lupiro (lambda-cyhalothrin) | 2015e | 22.0 (50*) | 73 [57–86] | 75 | 14–100 | yes | no | 72 (3) |
| Corbel VK7 (deltamethrin) | 2007 | 23.0 (100) | 57 [42–71] | 76 | 7–97 | yes | yes (50) | – |
| Agossa Malanville (deltamethrin) | 2012 | 23.7 (97) | 46 [30–61] | 64 | 2–93 | yes | yes (59) | 46 (3) |
| Kweka Lower Moshi (deltamethrin) | 2013e | 29.0 (100) | 64 [52–77] | 83 | 15–99 | yes | yes (49) | 71 (7) |
| Kweka Lower Moshi (permethrin) | 2013e | 29.0 (100) | 66 [53–77] | 80 | 14–100 | yes | yes (49) | 74 (7) |

¹ Trial 34, the WHOPES report and a probable duplicate of trial 15, gives the same model values.

Files are in `/home/nick/ir_cube_checks/2026-11-30_epi_impact/irc_check/eht_check/`:
- eht_summary_table.csv
- eht_comparison.csv
- eht_matches.csv
- station_residuals.csv
- eht_rows.csv
- sites.csv
- out/