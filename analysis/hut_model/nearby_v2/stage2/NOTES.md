# nearby_v2 stage 2: nearby bioassays in the hut model (#75), 2 Dec 2026

Question: with the nearby IR cube bioassays (25 km, ±3 years, chosen in stage 1) in the hut model, are populations'
bioassay mortality k pinned down well enough to inform net effectiveness at high k (susceptible mosquitoes),
especially for dual-AI nets? Nothing outside this folder was changed except a dated entry in `../../joint_v5/PLAN.md`.

## Model changes against the baseline (joint_v5 main, data_v6: `joint_v5/fits/v5_ell_dual0_phi_region_d6.rds`)

The hut part is unchanged: ℓ_D = 1, φ by East/West (east_s, independent of the 5 bioassay regions), linear k form,
data_v6. Only the bioassay latent changes (`joint_nb.stan` = `joint_v5.stan` with that part replaced):

| Index | Runs over | Example |
|---|---|---|
| s | hut sites in joint_v5's data (38: 24 located, Yaokoffikro, 13 Churcher compilation trials) | Lupiro |
| p | populations: trials sharing a bioassay test, site s(p), year y(p) | Lupiro 2019 |
| i | pyrethroids | deltamethrin |
| r | 5 bioassay regions by site country | East Africa |
| o | bioassays, own or nearby, year y(o) | |
| l | IR cube grid cell of a nearby bioassay | |

1. **Site trajectory** (logit survival), as stage 1:

$$
u_{s,i}(y) = \mu_{r(s)} + m_i + (\beta_{r(s)} + b_s)\,\frac{y - 2015}{10} + a_s
$$

   Regions: West of Ghana (Côte d'Ivoire, Burkina Faso), East of Ghana (Benin, Togo, Nigeria), Cameroon, East Africa
   (Tanzania, Uganda, Kenya), Ethiopia (a_s = b_s = 0).
2. **Population latent** (this k enters the hut model exactly as joint_v5's k):

$$
u_{p,i} = u_{s(p),i}(y(p)) + c_p, \qquad k_{p,i} = 1 - \mathrm{logit}^{-1}(u_{p,i})
$$

3. **Own bioassays:** logit q_o = u_{p,i}. **The site bioassay effect r_s of joint_v5 is dropped (flagged change).**
4. **Nearby bioassays** (fit 2 only): logit q_o = mean over tied sites of u_{s,i}(y(o)) + d_l, attached by stage 1's
   rule (nearest located site within 25 km, then ±3 y of a hut population there; Muheza/Zeneti ties to the mean):
   391 bioassays, 82 cells.
5. **Priors** as stage 1 (μ_r, β_r ~ N(0, 2²); m_i ~ N(0, 1), m_deltamethrin = 0; σ_a, σ_c, σ_d ~ N+(0, 1)), **except
   σ_g ~ N+(0, 1)** in place of N+(0, 0.5²) (stage 1's posterior sat well above 0.5; flagged change).
6. **Unlocated populations:** Yaokoffikro (Côte d'Ivoire) is in West of Ghana with its own a_s, b_s and no nearby
   data. The 13 Churcher compilation trials (no location, country or bioassays; one site each) take the mean of the 5
   regional μ and of the 5 β, plus their own a_s and c_p from the priors, and b_s = 0 (the brief gives them a_s and
   c_p only; with one population per site b_s would add only prior variance).
7. Untouched: the PBO share regions (East/West), every hut parameter and prior, the beta-binomial bioassay likelihood
   with ρ fixed per insecticide.

8. **e_{p,i} not adopted** (test below), so the stage-2 fits have no (population, pyrethroid) deviation.

## Files

| File | What it is |
|---|---|
| `joint_nb.stan` | the stage-2 model (joint_v5.stan with the bioassay part replaced; `use_e` option for e_{p,i}) |
| `export_data.R` | Stan data: joint_v5's `stan_data_v5` (data_v6, phi_region 1) plus regions and nearby (nearby_v2/common.R) |
| `runpod/` | `launch.sh`, `pod_fit.R` (1000 warmup + 2000 draws, 4 chains, seed 2026, adapt_delta 0.95), `pod_run.sh`, `watch_job.sh`, `s3.sh` (volume path `s3://x48lck7qih/nearby_v2_stage2/`) |
| `fits/nb0.rds`, `fits/nb25w3.rds` | fit 1 (new structure, no nearby), fit 2 (+ nearby 25 km ±3 y) |
| `e_test/` | e_{p,i} test in the stage-1 model: `nearby_v2e.stan`, `export_data.R`, `launch.sh`, `pod_fit.R`, `analyse_e.R`, `fits/`, `results/` |
| `analyse_s2.R` | tables (a), (c) and the within-trial PITs (d); run as `Rscript analyse_s2.R _d6` |
| `plot_24_72.R` | copy of joint_v5's, reading `fits/` here; figures stacked with ImageMagick as joint_v5's net figure |
| `high_k_arms.R` | high-k pyrethroid-only arms: k, curve, fitted trial exposure |
| `results/`, `figures/`, `jobs/`, `logs/` | outputs; pod jobs as run; pod and watcher logs |

## e_{p,i} test (stage-1 bioassay-only model, leave-one-site-out; finished 19:54 AWST)

`e_test/results/elpd_e.csv`. elpd = summed per-site joint log predictive density of held-out survivor counts (nats);
Δ paired by site, SE across the 20 sites; coverage = share of the 90 held-out bioassays inside their 90% predictive
interval (unitless).

| range | model | elpd joint | Δ vs same range without e (SE) | coverage | dual_w10 alpha-cyp. covered |
|---|---|---|---|---|---|
| baseline | no e | −317.1 | 0 | 0.93 | no |
| baseline | e | −318.2 | −1.1 (0.8) | 0.93 | no |
| 25 km ±3 y | no e | −302.9 | 0 | 0.94 | no |
| 25 km ±3 y | e | −303.3 | −0.4 (0.5) | 0.96 | no |

σ_e (median, 90% interval, logit) 0.19 (0.02–0.48): the data put little weight on pyrethroid-specific population
deviations. dual_w10's single tests per pyrethroid (permethrin 21%, deltamethrin 61%, alpha-cypermethrin 92% dead) are
treated as beta-binomial noise (ρ fixed per insecticide); with e, its all-data k are permethrin 0.46, deltamethrin
0.62, alpha-cypermethrin 0.60 (25 km ±3 y), barely apart. **Decision: not adopted** (elpd slightly worse, dual_w10
still missed). Fits: no divergences; max Rhat 1.01; minimum bulk/tail ESS 293 (one e fold), 403 (baseline e).

## Results (fits finished 19:48 AWST; analysis 19:50–20:00 AWST)

### Diagnostics

| fit | minutes (4 vCPU, 2 fits at once) | divergent | max Rhat | min ESS (n_eff) |
|---|---|---|---|---|
| baseline (joint_v5 `_d6`) | 5.4 | 0 | 1.005 | 1047 |
| fit 1 `nb0` | 5.3 | 0 | 1.001 | 1294 (σ_x) |
| fit 2 `nb25w3` | 6.3 | 0 | 1.003 | 1151 (σ_x) |

### The main change comes from the structure, not the nearby data: k now follows the population's own bioassays

In the baseline, k = global trend + c_p, and the site bioassay effect r_s soaks up between-site differences in the
bioassays without passing them to k. So the baseline's k is pulled to the global trend for every population: Zeneti's
populations (own tests 100% dead) had k 0.75–0.79; dual_w10 (deltamethrin 61%, alpha-cypermethrin 92%) had k 0.15–0.16;
VDK Nash trial 5 (23% dead) had k 0.71. Fit 1 drops r_s and puts the site trajectory in k, so k matches the own tests
(Zeneti 0.99, dual_w10 0.60–0.64, VDK 0.28). Fit 2's nearby data then narrow the intervals further.

### (a) k per (population, net pyrethroid) of the treated hut arms

`results/k_pairs.csv` (99 pairs; 56 with own bioassays). k = bioassay mortality (proportion), median (95% interval).
Own = pooled own-test mortality ΣD/ΣN (proportion; "–" none). Nearby = nearby bioassays at the population's site, 25 km
±3 y (count). Ratio = 95% interval width / baseline's (unitless). Rows: populations with any fit's median k ≥ 0.5.

| population (site, year) | pyrethroid | own | nearby | baseline | fit 1 | fit 2 | ratio 1 | ratio 2 |
|---|---|---|---|---|---|---|---|---|
| Nash trial 27 (Yaokoffikro, 2000) | delta | – | 0 | 0.92 (0.74–0.98) | 0.79 (0.30–0.97) | 0.76 (0.20–0.98) | 2.78 | 3.18 |
| Nash trial 10 (Zeneti, 2006) | alpha | 1.00 | 21 | 0.79 (0.55–0.94) | 0.99 (0.97–1.00) | 1.00 (0.98–1.00) | 0.07 | 0.05 |
| Nash trial 11 (Zeneti, 2005) | perm | 1.00 | 21 | 0.75 (0.50–0.93) | 0.99 (0.97–1.00) | 1.00 (0.98–1.00) | 0.06 | 0.04 |
| Nash trial 4 (Malanville, 2008) | delta | 0.85 | 13 | 0.72 (0.48–0.90) | 0.67 (0.41–0.87) | 0.80 (0.61–0.93) | 1.13 | 0.76 |
| Nash trial 12 (Mabogini, 2005) | perm | 0.96 | 3 | 0.72 (0.42–0.91) | 0.96 (0.85–1.00) | 0.94 (0.84–0.99) | 0.29 | 0.29 |
| Nash trial 24 (Zeneti, 2008) | delta | 1.00 | 21 | 0.72 (0.47–0.90) | 0.99 (0.95–1.00) | 0.99 (0.97–1.00) | 0.11 | 0.07 |
| Nash trial 5 (VDK, 2007) | delta | 0.23 | 32 | 0.71 (0.44–0.88) | 0.28 (0.08–0.53) | 0.20 (0.08–0.38) | 1.01 | 0.66 |
| Nash trial 6 (Pitoa, 2008) | delta | 0.70 | 26 | 0.69 (0.44–0.88) | 0.70 (0.36–0.94) | 0.83 (0.67–0.92) | 1.29 | 0.55 |
| pbo_nguessan2010 Akron 2008 | delta | – | 66 | 0.68 (0.37–0.88) | 0.55 (0.08–0.95) | 0.86 (0.75–0.93) | 1.73 | 0.36 |
| Nash trial 8 (Yaokoffikro, 2009) | delta | 0.10 | 0 | 0.60 (0.30–0.81) | 0.36 (0.16–0.61) | 0.38 (0.17–0.62) | 0.87 | 0.87 |
| pbo_adeogun2012 New Bussa | delta | – | 4 | 0.59 (0.34–0.82) | 0.70 (0.37–0.91) | 0.84 (0.66–0.94) | 1.11 | 0.59 |
| Nash trial 17 (VDK, 2011) | delta | 0.02 | 32 | 0.51 (0.26–0.72) | 0.16 (0.07–0.29) | 0.16 (0.09–0.26) | 0.48 | 0.38 |
| Nash trial 3 (GG Dam, 2011) | delta | 0.19 | 29 | 0.50 (0.22–0.74) | 0.31 (0.09–0.60) | 0.39 (0.23–0.57) | 0.99 | 0.67 |
| pbo_adeogun2012 New Bussa | perm | 0.76 | 4 | 0.47 (0.24–0.74) | 0.59 (0.28–0.86) | 0.75 (0.52–0.90) | 1.17 | 0.77 |
| Nash trial 9 (Lower Moshi, 2013) | delta | 0.28 | 31 | 0.44 (0.21–0.69) | 0.51 (0.26–0.75) | 0.65 (0.46–0.79) | 1.04 | 0.69 |
| pbo_whopes2012 Muheza 2012 | perm | – | 21 | 0.42 (0.21–0.73) | 0.77 (0.48–0.93) | 0.77 (0.51–0.92) | 0.86 | 0.80 |
| pbo_mahande2018 Magugu 2015 | delta | – | 12 | 0.31 (0.10–0.57) | 0.57 (0.12–0.93) | 0.75 (0.52–0.90) | 1.72 | 0.81 |
| Nash trial 26 (Muheza, 2015) | alpha | – | 21 | 0.29 (0.11–0.53) | 0.57 (0.31–0.81) | 0.65 (0.41–0.84) | 1.19 | 1.01 |
| pbo_mahande2018 Magugu 2015 | alpha | – | 12 | 0.29 (0.09–0.56) | 0.53 (0.10–0.91) | 0.69 (0.44–0.87) | 1.75 | 0.92 |
| Nash trial 35 (Muheza, 2015) | alpha | – | 21 | 0.29 (0.10–0.53) | 0.57 (0.31–0.81) | 0.65 (0.41–0.83) | 1.18 | 1.00 |
| kweka2019 MAGNet (Zeneti, 2017) | delta | – | 21 | 0.18 (0.05–0.38) | 0.48 (0.17–0.81) | 0.56 (0.28–0.82) | 1.96 | 1.63 |
| dual_w10 (Za-Kpota, 2021) | delta | 0.61 | 27 | 0.16 (0.05–0.38) | 0.64 (0.43–0.82) | 0.61 (0.45–0.76) | 1.20 | 0.93 |
| dual_w10 (Za-Kpota, 2021) | alpha | 0.92 | 27 | 0.15 (0.05–0.36) | 0.60 (0.39–0.78) | 0.54 (0.38–0.70) | 1.25 | 1.03 |
| dual_w22 (Lupiro, 2021) | alpha | 0.58 | 8 | 0.14 (0.04–0.36) | 0.42 (0.14–0.71) | 0.61 (0.39–0.80) | 1.78 | 1.30 |
| dual_w32 (Elende, 2021) | delta | 0.70 | 39 | 0.12 (0.04–0.29) | 0.51 (0.29–0.71) | 0.39 (0.22–0.58) | 1.68 | 1.43 |
| dual_w23 (Lupiro, 2021) | alpha | – | 8 | 0.10 (0.03–0.27) | 0.39 (0.12–0.73) | 0.61 (0.36–0.82) | 2.48 | 1.87 |

Median width ratio over all 99 pairs: fit 1 0.89, fit 2 0.78; with own bioassays 0.75 / 0.66; without 1.63 / 1.40
(wider than baseline, because the baseline wrongly shrank them to a global trend with a small σ_c, and now they carry
the site and regional spread). No nearby data at 25 km ±3 y: the populations at Mibellon (7 treated arms), Misungwi (2),
Yaokoffikro (3; Nash trials 8, 27) and the 13 Churcher compilation trials (27 arms; no location). Nearby pull is the larger
effect for populations without own tests (Akron 2008 interval ratio 0.36; Magugu, New Bussa).

Highest k of any **dual-AI** arm: about 0.65 (posterior mean, fit 2). No dual-AI arm has a population near k = 0.9.

### (b) 24 h / 72 h figures

`figures/net_24_72_nb0.png` (fit 1), `figures/net_24_72_nb25w3.png` (fit 2); baseline
`../../joint_v5/figures/net_24_72_v5_ell_dual0_phi_region_d6.png`. Same layout and axes (0–100% both).

- **Pyrethroid-only, high k: the curve misses the data.** Six new-net arms now sit at k ≥ 0.94 (Zeneti Nash trials
  10, 11, 24; Mabogini Nash trial 12). Their 24 h hut mortality is 63%, 74%, 82%, 93%, 95% (Zeneti) and 12% (Mabogini);
  the curve at k = 0.99 is 40% (29–53%). Five of six lie far above the band, one far below. The model holds them by
  trial exposure effects (fit 2, fitted log exposure +0.77, +1.36, +1.56 at Zeneti; −1.02 at Mabogini;
  `results/pyrethroid_arms_k_curve_exposure.csv`), which is why their within-trial PITs look fine. The high-k hut data
  disagree among themselves and do not fit the linear-in-k curve; they do not pin down the curve at high k.
- Moving k to these populations' true values lowered η1 (0.70 → 0.43) and raised η0 (0.06 → 0.10): the curve is
  flatter, and the baseline's apparent agreement at k ≈ 0.75 came from mislocated k.
- **Dual-AI: no information at high k.** All dual-AI arms have k ≤ about 0.65; the scatter at 24 h (12–92%) and 72 h
  (16–98%) is unchanged in kind. The dual-AI curve above k ≈ 0.6 is a projection from the pyrethroid-only and
  chlorfenapyr hazards, not from dual-AI data at high k.

### (c) Hut mortality of new nets at fixed k (typical exposure and background)

`results/hut_mortality_at_k.csv`. Hut mortality = proportion dead; posterior mean (95% interval). PBO West/East = the
two φ regions. Difference = dual-AI minus pyrethroid-only (proportion).

| time | net | k | baseline | fit 1 | fit 2 |
|---|---|---|---|---|---|
| 24 h | Pyrethroid-only | 0.5 | 0.33 (0.23–0.48) | 0.28 (0.21–0.37) | 0.27 (0.20–0.35) |
| 24 h | Pyrethroid-only | 0.9 | 0.49 (0.34–0.68) | 0.40 (0.28–0.52) | 0.38 (0.28–0.50) |
| 24 h | Pyrethroid-only | 0.99 | 0.52 (0.36–0.71) | 0.42 (0.30–0.55) | 0.40 (0.29–0.53) |
| 24 h | PBO, West | 0.5 | 0.53 (0.39–0.70) | 0.46 (0.35–0.57) | 0.44 (0.34–0.55) |
| 24 h | PBO, West | 0.9 | 0.68 (0.51–0.86) | 0.58 (0.43–0.73) | 0.56 (0.43–0.71) |
| 24 h | PBO, West | 0.99 | 0.71 (0.53–0.88) | 0.60 (0.44–0.76) | 0.59 (0.44–0.73) |
| 24 h | PBO, East | 0.5 | 0.57 (0.43–0.73) | 0.50 (0.38–0.63) | 0.49 (0.38–0.62) |
| 24 h | PBO, East | 0.9 | 0.69 (0.51–0.86) | 0.59 (0.43–0.74) | 0.57 (0.43–0.72) |
| 24 h | PBO, East | 0.99 | 0.71 (0.53–0.88) | 0.60 (0.45–0.76) | 0.59 (0.44–0.74) |
| 24 h | Dual-AI | 0.5 | 0.67 (0.57–0.76) | 0.67 (0.56–0.77) | 0.66 (0.55–0.76) |
| 24 h | Dual-AI | 0.9 | 0.74 (0.64–0.84) | 0.72 (0.61–0.82) | 0.71 (0.60–0.81) |
| 24 h | Dual-AI | 0.99 | 0.76 (0.65–0.86) | 0.73 (0.62–0.83) | 0.72 (0.61–0.82) |
| 24 h | Difference | 0.5 | 0.34 (0.24–0.43) | 0.38 (0.31–0.46) | 0.39 (0.32–0.46) |
| 24 h | Difference | 0.9 | 0.26 (0.15–0.35) | 0.32 (0.24–0.40) | 0.33 (0.26–0.40) |
| 24 h | Difference | 0.99 | 0.24 (0.14–0.34) | 0.31 (0.23–0.39) | 0.32 (0.25–0.39) |
| 72 h | Pyrethroid-only | 0.5 | 0.41 (0.30–0.55) | 0.36 (0.29–0.44) | 0.35 (0.28–0.42) |
| 72 h | Pyrethroid-only | 0.9 | 0.55 (0.41–0.72) | 0.46 (0.36–0.58) | 0.45 (0.35–0.56) |
| 72 h | Pyrethroid-only | 0.99 | 0.58 (0.43–0.75) | 0.49 (0.37–0.61) | 0.47 (0.36–0.59) |
| 72 h | PBO, West | 0.5 | 0.59 (0.46–0.74) | 0.52 (0.42–0.63) | 0.51 (0.41–0.61) |
| 72 h | PBO, West | 0.9 | 0.73 (0.57–0.89) | 0.63 (0.50–0.77) | 0.62 (0.49–0.75) |
| 72 h | PBO, West | 0.99 | 0.75 (0.59–0.91) | 0.65 (0.51–0.80) | 0.64 (0.51–0.78) |
| 72 h | PBO, East | 0.5 | 0.62 (0.50–0.77) | 0.57 (0.45–0.68) | 0.56 (0.45–0.67) |
| 72 h | PBO, East | 0.9 | 0.74 (0.57–0.89) | 0.64 (0.50–0.78) | 0.63 (0.50–0.76) |
| 72 h | PBO, East | 0.99 | 0.75 (0.59–0.91) | 0.65 (0.51–0.80) | 0.64 (0.51–0.78) |
| 72 h | Dual-AI | 0.5 | 0.72 (0.63–0.80) | 0.71 (0.61–0.81) | 0.71 (0.61–0.80) |
| 72 h | Dual-AI | 0.9 | 0.79 (0.69–0.88) | 0.76 (0.66–0.85) | 0.76 (0.66–0.84) |
| 72 h | Dual-AI | 0.99 | 0.80 (0.70–0.89) | 0.77 (0.67–0.86) | 0.76 (0.66–0.85) |
| 72 h | Difference | 0.5 | 0.31 (0.22–0.40) | 0.36 (0.29–0.42) | 0.36 (0.30–0.43) |
| 72 h | Difference | 0.9 | 0.24 (0.14–0.33) | 0.30 (0.22–0.37) | 0.30 (0.24–0.37) |
| 72 h | Difference | 0.99 | 0.22 (0.12–0.31) | 0.28 (0.21–0.36) | 0.29 (0.23–0.36) |

Reading: at k = 0.99 the pyrethroid-only and PBO intervals narrow by about a quarter to a third and drop by about 0.1;
dual-AI moves little (its hazard is mostly chlorfenapyr); the dual-AI advantage at high k rises from 0.22–0.24 to
0.28–0.32 and narrows. Almost all of this comes with fit 1 (the structure); fit 2's nearby data add little. These
numbers rest on the linear-in-k curve, which the high-k pyrethroid-only arms contradict (above), and on no dual-AI data
above k ≈ 0.65.

Main hut parameters, median (95% interval) (`results/parameters.csv`; hazards per unit exposure, φ unitless share,
κ hazard units, δ0 unitless, σ_c logit):

| parameter | baseline | fit 1 | fit 2 |
|---|---|---|---|
| η0 | 0.062 (0.007–0.135) | 0.108 (0.045–0.186) | 0.103 (0.044–0.180) |
| η1 | 0.695 (0.383–1.247) | 0.454 (0.234–0.762) | 0.433 (0.231–0.711) |
| η_chl | 0.739 (0.533–1.012) | 0.809 (0.572–1.143) | 0.812 (0.579–1.124) |
| φ (West) | 0.138 (0.012–0.429) | 0.197 (0.015–0.588) | 0.194 (0.016–0.571) |
| φ_E (East) | 0.428 (0.144–0.908) | 0.679 (0.243–0.982) | 0.722 (0.253–0.986) |
| ℓ_B | 1.758 (1.347–2.170) | 1.726 (1.307–2.140) | 1.744 (1.355–2.148) |
| κ | 0.062 (0.043–0.084) | 0.061 (0.042–0.084) | 0.061 (0.043–0.084) |
| δ0 | 1.015 (0.718–1.435) | 1.029 (0.726–1.458) | 1.040 (0.728–1.475) |
| σ_c | 0.399 (0.033–0.830) | 0.177 (0.010–0.596) | 0.203 (0.011–0.582) |

Bioassay part, fit 2: σ_a 0.74 (0.39–1.23), σ_g 1.69 (1.01–2.53; well inside the new N+(0, 1) prior's tail, so
the prior still matters), σ_d 0.69 (0.49–0.92); fit 1 has σ_g 0.90 (0.05–2.18), σ_d prior only.

### (d) Within-trial PITs (k, background and exposure at fitted values; dual-AI arm effects new)

`results/pit_within_trial.csv`, `figures/pit_hist_net_type.png`, `figures/pit_hist_timepoints.png`,
`figures/pit_vs_k.png`. Mean PIT (unitless; 0.5 ideal); out = share outside the central 95%.

| arms | n | baseline | fit 1 | fit 2 |
|---|---|---|---|---|
| Pyrethroid-only, last time point | 94 | 0.48 (out 0.01) | 0.48 (0.01) | 0.48 (0.03) |
| PBO | 58 | 0.52 (0.02) | 0.52 (0.02) | 0.52 (0.02) |
| Dual-AI | 48 | 0.51 (0) | 0.52 (0) | 0.51 (0) |
| Treated, both time points | 81 | 0.51 | 0.50 | 0.50 |
| Treated, 72 h only | 59 | 0.48 | 0.48 | 0.48 |
| Treated, 24 h only | 99 | 0.51 | 0.52 | 0.52 |
| Untreated, both time points | 20 | 0.35 | 0.34 | 0.35 |
| Treated, k (fit's mean) > 0.5 | 21 / 35 / 43 | 0.53 | 0.56 | 0.53 |

Nothing changes: the within-trial check conditions on each trial's fitted exposure, which absorbs the high-k misfit
(above). These PITs cannot show whether the curve fits at high k; the figure and the exposure effects do. The
untreated arms with both time points stay low (0.35: the 72 h background is too high, the known δ0 problem).

## Conclusion

- Dropping r_s (so k follows each population's own tests) is the change that matters: it moves high-mortality
  populations to k ≈ 0.99 and narrows their k intervals 10–25 fold. The nearby data narrow other populations' k by a
  further ~15% (median ratio 0.66 vs 0.75 with own tests) and help most where there are no own tests.
- With k pinned, the pyrethroid-only hut data at high k (4 trials, 2005–2008, Zeneti and Mabogini) are 12–95% dead at
  24 h, against a curve of 40%: they do not fit and they disagree with each other. The hut data do not pin down net
  effects at high k; the narrower high-k intervals in (c) come from the linear form plus η0/η1 fitted mostly at low k.
- No dual-AI trial has a population above k ≈ 0.65, so dual-AI effectiveness on susceptible mosquitoes is not
  estimated by data under any of these fits.

## Compute (RunPod, EU-RO-1, volume ir-cube-greta, `s3://x48lck7qih/nearby_v2_stage2/`)

list-cpu-types (8 vCPU, POD) showed cpu5c HIGH in EU-RO-1 at 19:15 AWST, but three cpu5c 8-vCPU creates failed ("no
longer any instances available"); cpu5c 4 vCPU ($0.14/h) created fine. `logs/pods.txt`.

| pod | job | created (AWST) | deleted (AWST) | cost |
|---|---|---|---|---|
| 4jk2lqxq102quw | h1: fits 1, 2 | 19:39 | 19:50 | ≈ $0.03 |
| x7kg8964mhtz54 | e1: e-test, 22 fits | 19:40 | 19:55 | ≈ $0.04 |
| rczu3lql7dnybp | e2: e-test, 20 fits | 19:40 | 19:55 | ≈ $0.04 |

Total ≈ $0.10 (hourly rate, not a billing read). list-pods empty at 19:56 AWST. The box ran only stanc syntax checks,
data export, analysis and plots, each in `systemd-run --user --scope -p MemoryMax=4G`.

## Follow-up: fit 2 with the log-hazard k form (pyr_form 3), 2 Dec 20:15 AWST

**Model change (flagged):** fit 2 exactly (structure + nearby 25 km ±3 y, data_v6, ℓ_D = 1, East/West φ), but the
pyrethroid hazard is joint_v5's form 3, exp(a + b Φ⁻¹(k)) 2^(−A/T_pyr), in place of (η0 + η1 k) 2^(−A/T_pyr). PBO
hazard unchanged (φ η1 (1 − k)); η0 is unused (prior only). Fit `fits/nb25w3_form3.rds` (job h3; `compare_form3.R`).
Diagnostics: 0 divergent, max Rhat 1.004, min ESS 1099 (σ_epsx), 3.8 min.

Form parameters, median (95% interval): a = −1.23 (−1.56 to −0.91) (log pyrethroid hazard at k = 0.5, unused net),
b = 0.74 (0.49–1.02) (slope per unit Φ⁻¹(k)). σ_x (site exposure) 0.56 → 0.71, σ_epsx (trial) 0.72 → 0.53.

Figure: `figures/net_24_72_nb25w3_form3.png` (as fit 2's; the x axis ends at 99%, since the hazard is infinite at
k = 1, as joint_v5's plot does for form 3).

Hut mortality of new nets, typical exposure and background (proportion; mean, 95% interval;
`results/form3_hut_mortality_at_k.csv`):

| time | net | k | fit 2 (linear) | fit 2, log hazard |
|---|---|---|---|---|
| 24 h | Pyrethroid-only | 0.5 | 0.27 (0.20–0.35) | 0.25 (0.19–0.32) |
| 24 h | Pyrethroid-only | 0.9 | 0.38 (0.28–0.50) | 0.52 (0.36–0.70) |
| 24 h | Pyrethroid-only | 0.99 | 0.40 (0.29–0.53) | 0.77 (0.54–0.96) |
| 24 h | PBO, West | 0.9 | 0.56 (0.43–0.71) | 0.71 (0.53–0.88) |
| 24 h | PBO, West | 0.99 | 0.59 (0.44–0.73) | 0.91 (0.73–0.99) |
| 24 h | PBO, East | 0.99 | 0.59 (0.44–0.74) | 0.91 (0.73–0.99) |
| 24 h | Dual-AI | 0.5 | 0.66 (0.55–0.76) | 0.61 (0.50–0.72) |
| 24 h | Dual-AI | 0.9 | 0.71 (0.60–0.81) | 0.75 (0.63–0.86) |
| 24 h | Dual-AI | 0.99 | 0.72 (0.61–0.82) | 0.88 (0.75–0.97) |
| 24 h | Dual-AI minus pyrethroid-only | 0.5 | 0.39 (0.32–0.46) | 0.36 (0.28–0.43) |
| 24 h | Dual-AI minus pyrethroid-only | 0.9 | 0.33 (0.26–0.40) | 0.23 (0.13–0.32) |
| 24 h | Dual-AI minus pyrethroid-only | 0.99 | 0.32 (0.25–0.39) | 0.10 (0.02–0.23) |
| 72 h | Pyrethroid-only | 0.99 | 0.47 (0.36–0.59) | 0.81 (0.60–0.97) |
| 72 h | Dual-AI | 0.99 | 0.76 (0.66–0.85) | 0.91 (0.79–0.99) |
| 72 h | Dual-AI minus pyrethroid-only | 0.9 | 0.30 (0.24–0.37) | 0.21 (0.12–0.30) |
| 72 h | Dual-AI minus pyrethroid-only | 0.99 | 0.29 (0.23–0.36) | 0.09 (0.01–0.21) |

(All 30 rows in the csv; at k = 0.5 the two forms agree within 0.05 for every net.)

High-k pyrethroid-only arms (`results/form3_pyrethroid_arms.csv`): observed 24 h mortality (proportion), curve at the
arm's k (typical exposure), fitted trial log exposure (site + trial).

| arm | trial (site) | observed | curve, linear | curve, log hazard | log exposure, linear | log exposure, log hazard |
|---|---|---|---|---|---|---|
| P12 | Nash trial 10 (Zeneti) | 0.93 | 0.40 | 0.84 | +1.36 | −0.02 |
| P13 | Nash trial 10 (Zeneti) | 0.82 | 0.40 | 0.84 | +1.36 | −0.02 |
| P14 | Nash trial 11 (Zeneti) | 0.63 | 0.40 | 0.85 | +0.77 | −0.62 |
| P16 | Nash trial 11 (Zeneti) | 0.74 | 0.40 | 0.85 | +0.77 | −0.62 |
| P41 | Nash trial 24 (Zeneti) | 0.95 | 0.40 | 0.80 | +1.56 | +0.33 |
| P18 | Nash trial 12 (Mabogini) | 0.12 | 0.39 | 0.57 | −1.02 | −1.46 |

**Does the curve now pass through the high-k arms?** For the five Zeneti arms (k ≈ 0.99–1.00), yes: the 24 h curve
(0.80–0.85, band about 0.55–0.96) runs through their 63–95%, and their trial exposure effects shrink from +0.8 to +1.6
to −0.6 to +0.3. For Mabogini (k 0.92, 12% dead), no: it is now further below the curve (0.57) and needs a larger
negative exposure (−1.46). The steep rise is confined to k above about 0.9, and is set by essentially these 4 trials
(2005–2008, East Africa): Zeneti pulls it up, Mabogini disagrees. Arms at k 0.8–0.85 with 83–100% mortality also sit
closer to the curve than under the linear form.

**What follows for dual-AI:** the dual-AI advantage at high k falls from 0.32 to 0.10 (24 h, k = 0.99) because
pyrethroid-only mortality rises steeply there. This is entirely the k form plus the four high-k pyrethroid-only
trials: no dual-AI arm has k above about 0.65, so dual-AI effectiveness on susceptible mosquitoes is still not
observed, and the two forms give very different answers there (0.72 vs 0.88 at 24 h, k = 0.99).

Pod: co6tqd714a6vz3, cpu3c 4 vCPU, $0.12/h (cpu5c 4 vCPU create failed on capacity although listed HIGH), created
20:06, deleted 20:13 AWST, ≈ $0.02. list-pods empty at 20:14 AWST. Stage-2 total ≈ $0.12.
