# nearby_v2: stage 1, nearby bioassays for the hut sites' populations (#75), 2 Dec 2026

Question: at what radius and time window do IR cube bioassays around a hut site predict the site's own bioassays, and
how much do they sharpen each population's bioassay mortality k, especially at high mortality? Bioassays only: no hut
data (that is stage 2). Nothing outside this folder was changed.

## Files

| File | What it is |
|---|---|
| `nearby_v2.stan` | the model below (rstan 2.32) |
| `common.R` | data: sites and regions, own bioassays, the ranges, `nearby_for()` (attachment), `stan_data_for()` |
| `runpod/export_data.R` | builds the Stan data of all 210 fits on the box: `runpod/data/<range>__<fold>.rds`, `runpod/tasks.csv` |
| `runpod/pod_fit.R`, `launch.sh`, `pod_run.sh`, `watch_job.sh`, `s3.sh` | pod jobs, adapted from `../joint_v5_nearby/runpod/` (volume ir-cube-greta, `s3://x48lck7qih/nearby_v2/`) |
| `runpod/refit_list.txt` | the 41 fits refitted with longer runs and adapt_delta 0.99 (below) |
| `jobs/f1..f4`, `jobs/g1..g3` | pod jobs as run (code and logs; their fits are in `fits/`, data in `runpod/data/`) |
| `fits/` | the fits used: first pass, with the 41 refits in place of their first-pass versions |
| `analyse.R` | held-out predictions, k summaries, tables, figure (on the box) |
| `results/*.csv`, `figures/k_intervals.png` | results (below) |
| `logs/` | pods, watchers, analysis logs |

## Data

- **Own bioassays:** `../joint_v4/data_v6/bioassays.csv` at located sites: 90 of the 92 rows (the 2 at Yaokoffikro,
  unlocated, are dropped), 44 populations, 20 sites. rho fixed per insecticide (the `rho` column). Each population's
  year y(p) is its trials' year (`trials.csv`; one year per population), also for tests run in a later hut year
  (dual_w20, dual_w30, dual_w31).
- **Sites:** the 24 located sites of `../joint_v4_nearby/sites.csv` (Yaokoffikro and churcher_* skipped). Four have no
  own bioassay (Akron, Magugu, Misungwi, Welamasonga): they enter only through nearby bioassays and get no fold.
- **Nearby bioassays:** `../joint_v4_nearby/nearby/records.csv` (IR cube modelled set, four pyrethroids, own-bioassay
  copies already removed) with `distances.csv`. Attachment (`common.R: nearby_for()`), as the brief says:
  1. a record goes to the nearest located site within the radius; ties go to all tied sites with equal weights (only
     Muheza and Zeneti, which share a station: the record's site trajectory is the mean of the two);
  2. windowed ranges keep a record only if its year is within ±1 or ±3 years of some hut population (any trial at the
     site, with or without a bioassay) at its assigned site(s).
  This differs from `joint_v4_nearby`'s rule, which chose the nearest site among those with a population in the window;
  hence slightly fewer ±1 y records here (e.g. 50 km: 387 against 452).
- **Location l:** the IR cube grid cell (`cell`).
- **Regions:** West of Ghana (Côte d'Ivoire, Burkina Faso: 5 sites), East of Ghana (Benin, Togo, Nigeria: 6), Cameroon
  (3), East Africa (Tanzania, Uganda; no Kenyan site: 9), Ethiopia (1).
- **High-mortality:** a (population, pyrethroid) pair whose own tests of that pyrethroid, pooled, have mortality
  ΣD/ΣN ≥ 0.9. Seven pairs, 10 bioassays, at 3 sites: Nash trials 10, 11, 24 (Zeneti), Nash trial 12 (Mabogini),
  dual_w10 alpha-cypermethrin (Za-Kpota). Classified per pyrethroid because k is per pyrethroid; pooled over
  pyrethroids, dual_w10 (permethrin 21%, deltamethrin 61%, alpha-cypermethrin 92%) would not count.

## Model

| Index | Runs over | Example |
|---|---|---|
| s | located hut sites (24) | Lupiro |
| p | populations: mosquitoes behind one bioassay test, at site s(p), year y(p) (44 with own bioassays) | Lupiro 2019 |
| i | pyrethroids (deltamethrin, permethrin, alpha-cypermethrin, lambda-cyhalothrin) | deltamethrin |
| r | 5 regions (above) | East Africa |
| o | bioassays, own or nearby, year y(o) | a 2017 deltamethrin test 30 km from Lupiro |
| l | IR cube grid cell of a nearby bioassay | |

Site trajectory, on the logit-survival scale (k = 1 − logit⁻¹(u)):

$$
u_{s,i}(y) = \mu_{r(s)} + m_i + (\beta_{r(s)} + b_s)\,\frac{y - 2015}{10} + a_s
$$

Own bioassay o of population p:

$$
X_o \sim \mathrm{BetaBin}\big(N_o,\; q_o,\; \rho_i\big), \qquad \mathrm{logit}\, q_o = u_{s(p),i}(y(p)) + c_p
$$

Nearby bioassay o, assigned to site s(o) (the mean over tied sites), in cell l:

$$
X_o \sim \mathrm{BetaBin}\big(N_o,\; q_o,\; \rho_i\big), \qquad \mathrm{logit}\, q_o = u_{s(o),i}(y(o)) + d_l
$$

Random effects (non-centred) and priors:

$$
a_s \sim N(0, \sigma_a^2), \quad b_s \sim N(0, \sigma_g^2), \quad c_p \sim N(0, \sigma_c^2), \quad d_l \sim N(0, \sigma_d^2)
$$

$$
\mu_r \sim N(0, 2^2), \quad \beta_r \sim N(0, 2^2), \quad m_{\mathrm{delta}} = 0, \quad m_i \sim N(0, 1) \;(i \neq \mathrm{delta}), \quad \sigma_a, \sigma_c, \sigma_d \sim N^+(0, 1), \quad \sigma_g \sim N^+(0, 0.5^2)
$$

X_o = survivors (N − D), q_o = survival probability, N_o = mosquitoes tested, ρ_i = intra-class correlation fixed per
insecticide (as the own bioassays use), μ_r = regional level at 2015 (deltamethrin), β_r = regional trend per decade,
m_i = pyrethroid offset (reference deltamethrin, fixed at 0: it has the most data), a_s and b_s = site level and site
trend deviations (both 0 for the single Ethiopian site), c_p = population deviation, d_l = cell deviation. The
beta-binomial is coded in lgamma form with the q-free terms precomputed (as `joint_v5_nearby.stan`); its mean is
q_o and its ICC ρ_i. Baseline = no nearby data (σ_d then has only its prior).

## Fitting and comparison

- 10 ranges: baseline; radius 10, 25, 50 km × window ±1 y, ±3 y, all years.
- Per range: one all-data fit plus 20 leave-one-site-out folds (the sites with own bioassays). A fold drops the
  site's own bioassays only; the nearby bioassays (including the site's own nearby records) stay in.
- Held-out prediction (`analyse.R`): for each posterior draw, a new c_p ~ N(0, σ_c²) per held-out population (shared
  by its bioassays), then beta-binomial noise; 4 new c_p per draw (16 000 or 32 000 predictive draws).
  - lpd of a bioassay = log of the mean over draws of its beta-binomial probability;
  - site joint lpd = the same for the product over the site's held-out bioassays (accounts for the shared c_p);
  - 90% predictive interval of survivors = 5% and 95% quantiles of simulated counts; covered if X_o lies inside.
  - SE across sites = sqrt(n_sites × variance of the per-site sums); differences against baseline paired by site.
- Sampling: rstan, 4 chains, 1000 warmup + 1000 draws, adapt_delta 0.95, max treedepth 12, init ±0.5. Fits with any
  divergence, Rhat > 1.01, or bulk/tail ESS < 400 (41 of 210) were refitted with 2000 warmup + 2000 draws and
  adapt_delta 0.99 (sampler settings only; same model and data).

## Results (fits finished 19:02 AWST; analysis 19:03 AWST)

### Recommendation: 25 km, ±3 years

It has the best held-out elpd: +14.2 (SE 4.3) over baseline. It is ahead of every 50 km and every all-years range by
6.8–17.1 (SE 3.1–8.7). Its edge over 25 km ±1 y (+1.6, SE 4.0) and 10 km ±3 y (+3.2, SE 2.1) is within noise, so
those three are about equally good. Its 90% coverage is 0.94. The gain is broad: 17 of the 20 held-out sites improve,
and the 3 that get worse lose at most 2.0 (Elende −2.0, Lower Moshi −0.4, Mayuge −0.2). Wider pooling hurts:
- all years is worse than ±3 y at every radius;
- 50 km gives no gain over baseline (−0.9 to −2.9, SE about 7).

For the high-mortality bioassays, no range is clearly better than baseline: every difference is +5 to +7 with SE 4–7,
from only 3 sites. 25 km ±3 y narrows their k intervals by a median 16%.

### elpd and coverage (leave-one-site-out, held-out own bioassays)

`results/elpd_coverage.csv`. elpd columns are summed log predictive densities (nats) of held-out survivor counts.
"joint" = per-site joint density (shared new c_p), summed over the 20 sites. "Δ" = minus baseline, paired by site.
SE = across sites. Coverage = share of held-out bioassays whose survivors fall inside the 90% predictive interval
(unitless; 90 bioassays, 10 high-mortality). "high" = the 10 high-mortality bioassays, pointwise lpd, 3 sites. Nearby =
nearby bioassays in the fit (count; tied Muheza/Zeneti records once).

| range | nearby | elpd joint (SE) | Δ joint (SE) | coverage | elpd high (SE) | Δ high (SE) | coverage high |
|---|---|---|---|---|---|---|---|
| baseline | 0 | −317.1 (78.3) | 0 | 0.93 | −22.4 (5.8) | 0 | 0.90 |
| 10 km, ±1 y | 103 | −307.3 (76.9) | +9.8 (3.9) | 0.97 | −16.0 (4.0) | +6.3 (7.4) | 0.90 |
| 10 km, ±3 y | 181 | −306.1 (76.4) | +11.0 (4.5) | 0.94 | −16.1 (3.2) | +6.2 (6.3) | 0.90 |
| 10 km, all years | 343 | −309.7 (76.6) | +7.4 (4.9) | 0.92 | −17.1 (2.1) | +5.3 (4.8) | 0.90 |
| 25 km, ±1 y | 194 | −304.5 (76.5) | +12.6 (4.7) | 0.96 | −15.0 (2.1) | +7.3 (5.8) | 0.90 |
| **25 km, ±3 y** | 391 | **−302.9 (76.9)** | **+14.2 (4.3)** | 0.94 | −16.9 (3.7) | +5.4 (6.5) | 0.90 |
| 25 km, all years | 883 | −310.9 (78.0) | +6.2 (5.1) | 0.93 | −17.3 (2.5) | +5.1 (4.4) | 0.90 |
| 50 km, ±1 y | 387 | −318.0 (81.7) | −0.9 (6.9) | 0.91 | −17.5 (3.1) | +4.9 (5.2) | 0.90 |
| 50 km, ±3 y | 679 | −318.4 (82.8) | −1.3 (7.1) | 0.90 | −17.5 (2.8) | +4.9 (4.7) | 0.90 |
| 50 km, all years | 1463 | −320.0 (84.0) | −2.9 (7.7) | 0.90 | −15.8 (1.7) | +6.5 (4.7) | 0.90 |

The large absolute SEs come from sites with many bioassays (Covè: 22 bioassays, about −80 nats). The paired Δ SEs are
the ones that compare ranges. Pointwise elpd sums (`elpd_pw` in the csv) rank the ranges the same way. The one
high-mortality bioassay missed in every range is dual_w10 alpha-cypermethrin (170 tested, 156 dead); see Problems.

### High-mortality populations: k (median, 90% interval) and interval width relative to baseline

k = bioassay mortality (proportion). Width ratio = (k95 − k5) / baseline's (unitless). All populations: `results/k_populations.csv`.

| population (site, year) | pyrethroid | own pooled mortality | baseline k | 25 km ±3 y k | width ratio |
|---|---|---|---|---|---|
| Nash trial 10 (Zeneti, 2006) | alpha-cypermethrin | 1.00 | 0.992 (0.976–0.998) | 0.994 (0.980–0.999) | 0.84 |
| Nash trial 11 (Zeneti, 2005) | deltamethrin | 1.00 | 0.995 (0.985–0.999) | 0.997 (0.989–0.999) | 0.73 |
| Nash trial 11 (Zeneti, 2005) | permethrin | 1.00 | 0.993 (0.977–0.999) | 0.995 (0.981–0.999) | 0.86 |
| Nash trial 12 (Mabogini, 2005) | deltamethrin | 1.00 | 0.979 (0.921–0.997) | 0.966 (0.915–0.990) | 1.00 |
| Nash trial 24 (Zeneti, 2008) | deltamethrin | 1.00 | 0.985 (0.958–0.997) | 0.990 (0.969–0.997) | 0.73 |
| Nash trial 12 (Mabogini, 2005) | permethrin | 0.96 | 0.968 (0.886–0.995) | 0.944 (0.863–0.982) | 1.10 |
| dual_w10 (Za-Kpota, 2021) | alpha-cypermethrin | 0.92 | 0.622 (0.449–0.770) | 0.560 (0.421–0.688) | 0.83 |

Median width ratio, recommended range (`results/k_width_ratio.csv`): 0.92 over all 76 (population, pyrethroid) pairs;
0.84 for the 7 high-mortality pairs. The ratio rises above 1 at 50 km and with all years (e.g. 50 km all years: 1.13
all, 1.11 high).

Figure: `figures/k_intervals.png`. One row per (population, pyrethroid), ordered by baseline median. High-mortality
rows in red. Baseline (grey) against 10, 25 and 50 km (light to dark blue); left panel ±3 y, right panel all years.

### Hyperparameters (median, 90% interval; logit units; β per decade)

All ranges: `results/hyperparameters.csv`.

| parameter | baseline | 25 km ±3 y | 50 km all years |
|---|---|---|---|
| σ_a (site level) | 1.09 (0.68–1.62) | 0.85 (0.55–1.27) | 0.55 (0.37–0.83) |
| σ_g (site trend, per decade) | 0.42 (0.04–1.11) | 1.24 (0.75–1.75) | 0.75 (0.42–1.14) |
| σ_c (population) | 0.18 (0.02–0.55) | 0.26 (0.03–0.59) | 0.95 (0.70–1.28) |
| σ_d (grid cell) | prior only | 0.67 (0.50–0.87) | 0.68 (0.60–0.77) |
| β West of Ghana | 1.98 (0.63–3.18) | 1.77 (0.68–2.88) | 1.92 (1.33–2.50) |
| β East of Ghana | 0.62 (−0.48–1.66) | 1.46 (0.39–2.52) | 1.47 (0.88–2.09) |
| β Cameroon | 0.36 (−1.64–2.30) | 0.69 (−1.04–2.31) | 2.40 (1.41–3.26) |
| β East Africa | 3.45 (2.19–4.71) | 2.10 (0.93–3.24) | 2.25 (1.66–2.96) |
| β Ethiopia | −0.18 (−3.31–2.93) | 0.84 (−0.30–2.04) | 1.38 (0.53–2.29) |

### Nearby bioassays per site (count)

`results/nearby_counts.csv`. Records tied between Muheza and Zeneti are counted at both.

| site | 10 km ±1 | 10 km ±3 | 10 km all | 25 km ±1 | 25 km ±3 | 25 km all | 50 km ±1 | 50 km ±3 | 50 km all |
|---|---|---|---|---|---|---|---|---|---|
| Mbe_Cotedivoire | 1 | 5 | 9 | 1 | 5 | 9 | 35 | 40 | 51 |
| Tengrela_BurkinaFaso | 8 | 12 | 20 | 8 | 12 | 25 | 36 | 47 | 76 |
| Tiassale_Cotedivoire | 9 | 18 | 21 | 9 | 18 | 21 | 11 | 20 | 24 |
| Tiefora_BurkinaFaso | 4 | 7 | 13 | 4 | 7 | 14 | 4 | 7 | 18 |
| VDK_BurkinaFaso | 19 | 24 | 27 | 26 | 32 | 47 | 69 | 86 | 127 |
| Akron_Benin | 6 | 18 | 35 | 22 | 66 | 200 | 46 | 114 | 338 |
| Cove_Benin | 18 | 18 | 18 | 20 | 20 | 20 | 69 | 86 | 86 |
| Kolokope_Togo | 1 | 4 | 14 | 2 | 6 | 18 | 4 | 8 | 20 |
| Malanville_Benin | 9 | 13 | 41 | 9 | 13 | 45 | 9 | 13 | 45 |
| NewBussa_Nigeria | 0 | 3 | 5 | 0 | 4 | 6 | 0 | 4 | 6 |
| ZaKpota_Benin | 0 | 0 | 0 | 18 | 27 | 40 | 18 | 33 | 79 |
| Elende_Cameroon | 0 | 2 | 2 | 3 | 39 | 89 | 5 | 58 | 129 |
| Mibellon_Cameroon | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| Pitoa_Cameroon | 3 | 12 | 36 | 3 | 26 | 115 | 3 | 26 | 137 |
| LowerMoshi_Tanzania | 0 | 5 | 7 | 23 | 31 | 44 | 23 | 31 | 44 |
| Lupiro_Tanzania | 3 | 5 | 22 | 6 | 8 | 46 | 6 | 13 | 79 |
| Mabogini_Tanzania | 2 | 3 | 26 | 2 | 3 | 37 | 2 | 3 | 47 |
| Magugu_Tanzania | 7 | 9 | 15 | 7 | 12 | 21 | 7 | 12 | 21 |
| Mayuge_Uganda | 0 | 0 | 2 | 1 | 9 | 23 | 1 | 11 | 38 |
| Misungwi_Tanzania | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 2 | 2 |
| Muheza_Tanzania | 4 | 4 | 4 | 21 | 21 | 21 | 30 | 30 | 30 |
| Welamasonga_Tanzania | 0 | 0 | 0 | 0 | 3 | 4 | 0 | 4 | 24 |
| Zeneti_Tanzania | 4 | 4 | 4 | 21 | 21 | 21 | 30 | 30 | 30 |
| GGDam_Ethopia | 9 | 19 | 26 | 9 | 29 | 38 | 9 | 31 | 42 |

### Sampler diagnostics

`results/diagnostics.csv`, one row per fit.
- First pass: 54 divergences in 14 of the 21 fits of 50 km ±3 y. Rhat reached 1.022 (on σ_c or σ_a), and some bulk
  ESS fell below 400, mostly at 50 km ±1/±3 y and 25 km.
- The 41 flagged fits were refitted with 2000 + 2000 draws per chain and adapt_delta 0.99.
- Final set: every fit has Rhat ≤ 1.01 and bulk and tail ESS ≥ 406. One divergence remains (50 km ±3 y, fold
  M'bé: 1 of 8000 draws).

## Problems

1. **One c_p per population, shared across pyrethroids, cannot hold a population's pyrethroid differences.**
   - dual_w10's own tests: permethrin 21%, deltamethrin 61%, alpha-cypermethrin 92% mortality (Sovegnon 2024, pooled
     species).
   - The model allows only the common offsets m_i (about 0.3–0.5 logit). So the alpha-cypermethrin k is pulled to
     0.56–0.63 under every range, and its held-out bioassay falls outside the 90% interval every time.
   - This is the one high-mortality pair the model cannot pin down. A (population, pyrethroid) effect would fix it.
     Not changed (the brief's model).
2. **Wider pooling inflates σ_c.**
   - σ_c goes from 0.18 (baseline) and 0.26 (25 km ±3 y) to 0.95 (50 km all years). The site trajectory follows the
     many nearby bioassays, and the hut populations' own tests become larger deviations from it.
   - So at 50 km, and with all years, k intervals widen rather than narrow, and the held-out fit gets worse. This is
     what the elpd picks up: distant or old bioassays describe a different population.
3. **σ_g sits well above its prior scale.** Its N+(0, 0.5) prior meets posterior medians of about 1.2–1.3 in the
   windowed 25 and 50 km ranges, so the data want site-specific trends larger than the prior expects. Kept as briefed.
4. Sampling needed longer runs at 50 km windowed ranges (above). No non-identifiability seen. Ethiopia's a_s = b_s =
   0 is coded by masking; its z_a, z_b keep their N(0, 1) prior and are not used.

## Compute (RunPod; all cpu5c, 8 vCPU, 16 GB, EU-RO-1, $0.28/h; volume ir-cube-greta)

Availability was checked with list-cpu-types (8 vCPU, POD) before each batch: cpu5c HIGH in EU-RO-1. Pods are logged
in `logs/pods.txt`. list-pods showed none of these pods (and no others) at 19:02 AWST.

| pod | job | fits | created (AWST) | deleted (AWST) | cost |
|---|---|---|---|---|---|
| xw7xxgziwj1xps | f1 | 52 | 17:38 | 17:56 | ≈ $0.08 |
| ue6nos5zz9g40j | f2 | 53 | 17:38 | 17:56 | ≈ $0.08 |
| u1qshuoc9d6cus | f3 | 52 | 17:38 | 17:58 | ≈ $0.09 |
| n6g8me9auq1qqn | f4 | 53 | 17:38 | 17:56 | ≈ $0.08 |
| wo663jwkt9nit1 | g1 (refits) | 13 | 18:40 | 19:02 | ≈ $0.10 |
| d3mzkc73eufsat | g2 (refits) | 14 | 18:40 | 19:02 | ≈ $0.10 |
| orrye4pjqqrzjw | g3 (refits) | 14 | 18:40 | 18:59 | ≈ $0.09 |

Total about $0.64, estimated from the hourly rate (not a billing read). The box ran only:
- the compile and two test fits (17:33, before the switch to RunPod);
- the data export;
- `analyse.R`.
Each ran in a `systemd-run --scope -p MemoryMax=3G -p CPUQuota=400%` scope.
