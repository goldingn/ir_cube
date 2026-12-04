# joint_v4_nearby: hut-trial model with nearby bioassays (#75), 2 Dec 2026

Question: can pyrethroid bioassays from the region around each hut site pin down the sites' resistance well enough
to separate the two dual-AI scenarios, reversion-only (theta_D = 0) and superiority-only (lambda_D = 0)?

Nothing in `../joint_v4/` was changed. The hut part of the model, its data (`../joint_v4/data_v5/`), priors and
stepping-stone settings are as in joint_v4. The only addition is the nearby-bioassay component below.

## Files

| File | What it is |
|---|---|
| `joint_v4_nearby.stan` | joint_v4.stan plus the nearby-bioassay component (with no nearby data it is joint_v4.stan; checked: the no-nearby fit reproduces joint_v4's no-PBO fit exactly, same seed) |
| `common.R` | joint_v4's `stan_data()` plus `nearby_records()` (the attachment rule) and the options `nearby_km`, `nearby_window`, `loc_slope` |
| `fit.R`, `stepping_stone.R` | copies of joint_v4's, pointing here; fit.R also saves `z_c` (for the site figure) |
| `build_nearby.R` | builds `nearby/records.csv`, `nearby/distances.csv`, `nearby/own_matches.csv` |
| `sites.csv` | hut-site coordinates: source, precision, what was located, Vector Atlas cross-check |
| `own_match_decisions.csv` | hand decisions on possible copies of the trials' own bioassays |
| `plot_counts.R`, `plot_sites.R`, `evidence_nearby.R` | figures |
| `run_queue.sh`, `queue_main.txt`, `logs/` | the runs (one job at a time, 4 chains) |
| `fits/`, `ml/` | fits (free scenario) and stepping-stone results |
| `scratch/` | one-off checks (formula check, place-name lookups, timing) |

## Data rules

- **Bioassays:** the IR cube's modelled set, `modelled_bioassays()` (`~/Dropbox/github/ir_cube/R/bioassay_subset.R`):
  - sources: MTM, IR Mapper and Vector Atlas, cleaned and de-duplicated across sources;
  - An. gambiae complex, WHO tube tests (no bottle tests in the set);
  - the modal (discriminating) concentration of each insecticide: permethrin 0.75%, deltamethrin, alpha-cypermethrin
    and lambda-cyhalothrin 0.05%;
  - years 1995 on, inside the IR cube mask;
  - restricted here to those four pyrethroids;
  - 9% of these rows have an imputed number tested, kept as the IR cube keeps them.
- **Hut sites (`sites.csv`):** coordinates from the trial papers (found by an agent in local files), cross-checked
  against Vector Atlas / IR cube place names.
  - The database point was used where the paper's point is inconsistent with its own text or is only an area point:
    - Akron: the paper's 2°47′E lies 17 km east of the database point, against its own "periphery of Porto-Novo,
      near Lake Nokoué";
    - Gilgel-Gibe: the papers give only a region box; the database point is Asendabo, where the huts are;
    - Magugu: the paper's point is for "the area";
    - New Bussa: no coordinates in the local papers.
  - Tengrela: Toé 2018 / Hughes 2020 (10°40′N, 4°50′W), which the database agrees with, not Sanou 2026's misprint.
  - Mibellon: the three hut papers' valid point; the database point comes from an invalid print in another paper.
  - Excluded:
    - Yaokoffikro: three database geocodes disagree by 30–64 km;
    - the 15 unnamed Churcher et al. rows (`churcher_dual_*`): none is matched to a published trial; the only
      candidate (row 19) was rejected for both Oxborough 2013 and Martin 2024a in `../va/dual_ai_eht_comparisons.csv`.
  - East Africa = Ethiopia, Tanzania, Uganda; the rest are West and Central Africa (Cameroon included).
- **No double counting** (`build_nearby.R`, `nearby/own_matches.csv`):
  - candidates: an IR cube row with the same insecticide, within 50 km of the trial's site, and a year within 2 of
    the population's year;
  - removed: rows with the same counts, or from the same source paper;
  - near counts from another source were decided by hand (`own_match_decisions.csv`, reason per row); these include
    probable copies the rules miss, e.g. Tapsoba 2025's "Banfora" series, which follows Sanou 2026's Tiefora values
    year by year;
  - 64 IR cube rows removed, covering 53 of the 92 own bioassay rows; 25 near matches kept as other tests.
- **Attachment** (`common.R: nearby_records()`):
  1. A bioassay within the radius of one or more located hut sites goes to the nearest such site. In the trial-year
     options, only sites with a population within 1 year of the bioassay count.
  2. At that site it goes to the population closest to it in time.
  3. Ties are attached to the mean of the tied populations' effects: several populations of the same year, or
     Muheza and Zeneti, which share a station.
  4. Each bioassay enters once.
- **Location:** an IR cube grid cell (0.0417°, about 4.6 km).

## Model: the nearby-bioassay component

Nearby bioassay o, at location l, in year y_o, with pyrethroid i, attached to the set of populations G(o) (mean year
ybar):

    logit q_o = mu_bar + m_i + beta (y_o - 2015)/10 + mean_{p in G(o)} c_p + d_l [+ g_l (y_o - ybar)/10]
    X_o ~ BetaBin(N_o, q_o, rho_i)           (X = survivors, rho fixed per insecticide as the trials' own bioassays)
    d_l ~ N(0, sigma_loc^2),  sigma_loc ~ N+(0, 2^2)      (location deviation)
    g_l ~ N(0, sigma_slope^2), sigma_slope ~ N+(0, 1)     (location slope per decade; all-years options only)

- The term mu_bar + m_i + beta (y - 2015)/10 + c_p is the hut population's own latent (joint_v4), carried to the
  bioassay's year by the common trend beta. The location slope lets each location's trend differ from it.
- Nearby bioassays do NOT carry the hut site's bioassay effect r_b. The trials' own bioassays keep it, as in joint_v4.
  This is the assumption that lets nearby data pin the hut population's latent: on average, bioassays around a site
  measure the resistance that matters for the huts. If they shared r_b, they could only reduce the sampling noise of
  the site's bioassay level, which r_b already separates from the hut latent.
- Priors are weak: the scale 2 for sigma_loc matches sigma_b (bioassay deviations); the scale 1 for sigma_slope is
  one logit unit per decade.
- The density is coded in lgamma form with the constant terms precomputed (`joint_v4_nearby.stan`). It is identical
  to beta_binomial_lpmf (`scratch/check_bb.R`: difference 2e-11 over 1000 rows).
- Stepping stones temper only the hut arms (target treated), as before. The nearby bioassays are conditioning data,
  like the trials' own bioassays, so marginal likelihoods compare only within an option.

## Options (radii of 50 km or less, after Nick's change of plan)

Counts per site for all six radius x time combinations: `figures/nearby_counts.png`, `nearby/counts.csv`. Earlier
100 and 200 km options were dropped before any of their runs finished.

| Option | Bioassays | Locations | Fitted | Stepping stones |
|---|---|---|---|---|
| 10 km, trial year ±1 | 110 | 27 | no | no |
| 25 km, trial year ±1 | 210 | 48 | yes | yes |
| 50 km, trial year ±1 | 452 | 104 | yes | no |
| 10 km, all years, location slopes | 343 | 45 | no | no |
| 25 km, all years, location slopes | 883 | 122 | yes | yes |
| 50 km, all years, location slopes | 1463 | 234 | yes | yes |

Why these:
- **10 km** is too sparse to test anything: the East African dual-AI sites get 0–3 bioassays in the trial year (Lupiro
  3; Misungwi, Welamasonga and Mayuge none).
- **25 km, trial year ±1** is the most local and contemporaneous option with data. It tests the plan's cleanest
  version: no assumption about time trends.
- **25 km and 50 km, all years** add the time dimension. They are the only options that reach the East African
  dual-AI sites, e.g. Lupiro 46 and 79 bioassays, Welamasonga 4 and 24, Mayuge 23 and 38; Misungwi stays at 0–2 at
  any radius.
- **50 km, trial year ±1** was fitted, for the site figure, but not stepping-stoned. Over 25 km it adds few East
  African bioassays (95 against 82, mostly at Lower Moshi and Muheza). Compute was limited to one job at a time:
  about 1 h per stepping-stone run for the 50 km all-years option.

RESULTS SECTION TO BE FILLED IN
