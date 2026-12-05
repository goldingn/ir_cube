## Do the fitted pixel, pixel-year and study-year effects account for the Churcher 2024 bioassays?

Short answer: no, they explain little. In sample, all 22 bioassays fit, but mostly because the study-year term absorbs part of each low reading. Out of sample, adding the fitted pixel effects changes nothing, and the low shift remains.

**How I got them.** The fitted pixel (p), pixel-year (u) and study-year (sy) effects are blocks of the correction's latent vector. `fit$blocks` gives where each block sits and `fit$iid_levels` holds each level's key. The maps draw that whole vector from N(mode_j, H_j⁻¹) at each CCD point j, plus the cut-posterior shift for the paired dynamical draw, but keep only omega and xi.
- I repeated those draws exactly: same seed, draws, years (1995–2030) and CCD allocation. So omega and xi are the published draws; the reproduced map means equal the earlier ones to under 1 point.
- This time I also kept u, p and sy. These are their posterior draws, not fresh noise.
- Observation model: beta-binomial at each type's external ρ with the EHT's own n, as in the cross-validation scoring.
- Cost: four jobs, 9–20 min each, 5.5–9.3 GB peak, run one at a time (12:01–13:08 AWST).

**1. In sample (22 bioassays).** Using each record's own fitted u, p and sy, all 22 fall inside the 95% interval for a single new bioassay.
- At the same record, PIT (rank of the observed result within the predictive distribution; 0.5 is the middle) moves from a median of 0.27 with fresh noise to 0.35.
- 15 of 22 are still below 0.5. The fitted terms pull the predicted mortality only part of the way down; the full fitted mean stays 5–20 points above the observation.

**2. Out of sample (12 bioassays).** I added the fitted p of the station pixel and, where one exists, the fitted u for that pixel-year (Malanville 2011, Cové 2018). The station pixel is the nearest data pixel within 10 km (0–1.8 km here). sy is a fresh draw, as for a new study.
- Median PIT goes from 0.196 to 0.200, with 11 of 12 below 0.5 either way.
- Koudou 2009 (2% PIT) is still the only bioassay outside the interval.
- Over all 34, median PIT is 0.26 with fresh noise and 0.32 with the fitted terms. The low shift remains.

**3. The fitted values** (logit scale, posterior mean (SD); full list in iid_levels.csv):
- **p is about 0 everywhere.** At the stations it ranges from −0.14 to +0.13, with posterior SD equal to the prior σ_p (deltamethrin 0.16, permethrin 0.24–0.28). The most negative is Cové's main pixel: −0.14 (0.16) for deltamethrin from 9 records, and −0.12 (0.24) for permethrin from 10. Vallée du Kou pixels give −0.11 (0.16) from 6–8 records; Kolokopé −0.05 to −0.07 (4–6 records); Tengréla −0.08 to +0.03 (1–10 records).
- **u is about 0 with posterior SD equal to τ** (deltamethrin 0.14, permethrin 0.33). The exception is Kolokopé lambda-cyhalothrin 2013: −0.46 (0.42).
- **sy carries what deviation is absorbed.** The low studies get −0.2 to −0.43 (SD about 0.5, against a prior σ_sy of 0.66–0.83). Station averages: Cové deltamethrin −0.30 (10 study-years), Kolokopé permethrin −0.42, Yaokoffikro deltamethrin −0.29. Lower Moshi is the opposite, at +0.48.
- Because sy is study-specific, none of this carries over to a new study.

**Compact table** (the 22 bioassays below 30% mortality):
- "Fitted" is the full fitted mortality, % (mean [95% CrI]).
- "PI" is the 95% interval for one bioassay of n, in %.
- PIT runs 0–1. "Map-only" uses fresh u, p, sy; "local" uses the fitted terms.
- p, u and sy are on the logit scale; p records counts the records at that pixel.
- "In" means the observation is inside the PI; "fr" means a fresh draw.

| Bioassay | Set | Year | Observed % (n) | Map % | Fitted % | PI % | PIT map-only | PIT local | In | p (p records) | u | sy |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Ngufor Cové deltamethrin | in | 2015 | 10.0 (100) | 39 | 27 [11–49] | 0–75 | .12 | .24 | y | −.14 (9) | −.05 | −.43 |
| Ngufor Cové permethrin | in | 2015 | 8.0 (100) | 22 | 18 [6–38] | 0–64 | .30 | .34 | y | −.12 (10) | −.04 | −.12 |
| Asale deltamethrin | in | 2011 | 18.8 (80) | 37 | 33 [14–57] | 1–79 | .25 | .31 | y | .09 (11) | −.01 | −.31 |
| Ketoh deltamethrin | in | 2013 | 14.9 (74) | 34 | 29 [11–53] | 1–76 | .23 | .30 | y | −.05 (6) | −.01 | −.22 |
| Ketoh lambda-cyhalothrin | in | 2013 | 1.2 (85) | 19 | 9 [2–25] | 0–39 | .17 | .32 | y | −.07 (4) | −.46 | −.36 |
| Ketoh permethrin | in | 2013 | 7.5 (80) | 33 | 24 [8–46] | 0–65 | .16 | .23 | y | −.05 (5) | −.09 | −.41 |
| Kweka deltamethrin | in | 2017 | 29.0 (100) | 49 | 41 [18–64] | 3–86 | .26 | .35 | y | −.06 (2) | −.01 | −.27 |
| Kweka permethrin | in | 2017 | 29.0 (100) | 49 | 38 [15–65] | 3–85 | .26 | .40 | y | −.24 (2) | −.03 | −.20 |
| Toé Tengréla permethrin | in | 2014 | 13.9 (101) | 24 | 21 [7–43] | 0–63 | .39 | .46 | y | .00 (1) | −.01 | −.24 |
| Ngufor VK5 deltamethrin | in | 2011 | 2.0 (100) | 23 | 16 [5–34] | 0–59 | .12 | .22 | y | −.11 (8) | −.04 | −.39 |
| Toé VK5 deltamethrin | in | 2014 | 2.5 (163) | 22 | 18 [7–37] | 0–63 | .13 | .16 | y | −.02 (1) | −.03 | −.22 |
| Toé VK5 permethrin | in | 2014 | 5.2 (153) | 21 | 17 [5–37] | 0–59 | .24 | .30 | y | −.04 (1) | −.05 | −.24 |
| Corbel VK7 deltamethrin | in | 2008 | 23.0 (100) | 49 | 38 [17–62] | 3–84 | .19 | .29 | y | −.11 (8) | −.04 | −.32 |
| N'Guessan Cové deltamethrin | out | 2012 | 12.0 (50) | 59 | 57 [23–86] | 8–98 | .04 | .04 | y | −.03 (1) | fr | fr |
| N'Guessan Cové permethrin | out | 2012 | 8.0 (50) | 32 | 34 [9–73] | 0–88 | .18 | .18 | y | .00 (2) | fr | fr |
| Ngufor Sci Transl Med Cové permethrin | out | 2010 | 10.0 (100) | 51 | 51 [18–85] | 5–97 | .07 | .06 | y | .00 (2) | fr | fr |
| Ngufor unpublished Cové deltamethrin | out | 2018 | 12.0 (100) | 19 | 21 [5–51] | 0–69 | .43 | .44 | y | −.03 (1) | fr | fr |
| Ngufor unpublished Cové permethrin | out | 2018 | 8.0 (100) | 18 | 21 [4–53] | 0–73 | .36 | .33 | y | .00 (2) | .03 | fr |
| Pennetier Malanville permethrin | out | 2011 | 22.0 (100) | 49 | 45 [14–79] | 3–93 | .19 | .22 | y | −.01 (10) | −.21 | fr |
| Bayili VK7 deltamethrin | out | 2014 | 0.0 (113) | 13 | 13 [3–34] | 0–51 | .11 | .15 | y | −.11 (8) | fr | fr |
| Bayili VK7 permethrin | out | 2014 | 1.8 (114) | 13 | 14 [2–41] | 0–56 | .26 | .27 | y | −.08 (4) | fr | fr |
| Koudou Yaokoffikro deltamethrin | out | 2009 | 10.0 (50) | 65 | 65 [31–90] | 14–100 | .02 | .02 | **n** | .00 (8) | fr | fr |

**Caveats.**
- For the out-of-sample Cové rows, the nearest data pixel (the EHT coordinate's own) has only 1–2 records. The main Cové pixel 4 km away has p = −0.14, which would still move these rows by less than 0.15 logit.
- In sample, I used our record's pixel and year, so 2005, 2008 and 2017 replace Nash's years for Corbel and Kweka.

Files are in `/home/nick/ir_cube_checks/2026-11-30_epi_impact/irc_check/eht_check_iid/`:
- compact_table.csv
- iid_scores.csv
- iid_summary.csv
- iid_levels.csv
- targets.csv
- iid_draws.R
- iid_scores.R