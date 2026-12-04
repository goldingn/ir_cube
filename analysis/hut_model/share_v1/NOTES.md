# share_v1: simple forms for the 24 h / 72 h split (#75), 2 Dec 2026

Base model: nearby_v2 stage 2's fit 2 (`../nearby_v2/stage2/joint_nb.stan`: joint_v5 hut part, site-trajectory
bioassay model with 5 regions, nearby bioassays 25 km ±3 y, r_s dropped; data_v6, ℓ_D = 1, East/West φ). Nothing
outside this folder was changed except a dated entry in `../joint_v5/PLAN.md`.

## Model changes (each flagged; only the share / background-split part changes)

The insecticide pulse H kills 1 − e^(−H) by 72 h, of which the share s dead by 24 h. Background: e^α by 24 h,
(1 + δ0) e^α by 72 h. `joint_share.stan` = `joint_nb.stan` with these data options:

| model | share s of insecticide kills dead by 24 h | background late factor | new parameters, priors |
|---|---|---|---|
| S0 (current) | H / (H + κ) | δ0, all trials | κ ~ N+(0, 1.5²) (unchanged) |
| S1 | π, one for all nets | δ0 | logit π ~ N(1.5, 1) |
| S2 | π_t by net type t (pyrethroid-only, PBO, dual-AI) | δ0 | logit π_t ~ N(1.5, 1) |
| S3 | logit s = logit π_t + γ·1[aged or washed] | δ0 | as S2; γ ~ N(0, 1) |
| S4a / S4b | S2 / S3 | δ0_j per trial j: log δ0_j ~ N(log δ0, σ_d0²) | σ_d0 ~ N+(0, 1) |
| S2u (added) | S2 | δ0_U for untreated arms, δ0_T for treated arms' background | δ0_T ~ δ0's prior |
| S2p (added) | S2 | δ0 | δ0 ~ N+(0, 2²) in place of N+(2, 1.5²) |

δ0 prior otherwise N(2, 1.5²) truncated at 0 (joint_v5). "Aged" = household-use age > 0 (field-aged or washed). With
κ gone (S1-S4), κ is not a parameter. Each with the log-hazard k form (pyr_form 3); with the linear form (pyr_form
0), only S0 and S3 (S1, S2, S4b linear pods never got capacity; S4a linear: see compute).

Other choices: stepping stones temper **all** hut arms, untreated included (the untreated likelihood changes under S4
and S2u), so the log ML is log p(all hut counts | own and nearby bioassays); these numbers are not comparable with
`joint_v5/ml/evidence.csv` (treated arms only, given the untreated).

## Files

| File | What |
|---|---|
| `joint_share.stan` | model (options share_form, d0_trial, d0_split, d0_prior, temper_untr) |
| `export_data.R` | Stan data `runpod/data/<model>.rds` from stage 2's nb25w3 / nb25w3_form3 data |
| `runpod/` | `launch.sh` (one model per job: fit, then stepping stones), `pod_fit.R` (1000 warmup + 2000 draws, 4 chains, adapt_delta 0.95), `pod_ss.R` (20 rungs, t_k = (k/20)³, 500 warmup + 600 draws × 4 chains), `pod_run.sh`, `s3.sh`, `watch_job.sh`; volume `s3://x48lck7qih/share_24_72/` |
| `fits/`, `ml/`, `jobs/` | fits (S0 = `../nearby_v2/stage2/fits/nb25w3{,_form3}.rds`), stepping-stone results, pod jobs as run |
| `analyse.R` | evidence, diagnostics, parameters, figures, PITs, k table (`Rscript analyse.R s3_log`) |
| `d0_drivers.R` | late deaths (24→72 h) per arm with both time points: observed vs the fit's insecticide and background parts |
| `exposure_by_reporting.R` | fitted trial exposure by time points reported |
| `results/`, `figures/`, `logs/` | outputs; `logs/pods.txt` |

## Results (fits 20:23–21:42 AWST; stepping stones to 21:59 AWST; stopped by Nick 21:53 AWST)

Nick stopped the work at 21:53 AWST (the 24/72 h split is now being worked out from the residuals of a conditional
binomial model). S2u and S2p have fits but no stepping stones. S1, S2 and S4b with the linear form were never run.

### Evidence

Log ML = stepping-stone log p(all hut counts | own and nearby bioassays) (nats); SE by the delta method (nats); Δ =
minus S0 of the same k form (nats); min ESS = smallest bulk ESS of the hut log-likelihood over the 20 rungs (draws).
No divergences in any rung; max Rhat of the log-likelihood 1.01–1.02.

| model | k form | log ML | SE | Δ vs S0 | min ESS |
|---|---|---|---|---|---|
| S0 H/(H+κ) | log hazard | −1781.0 | 0.5 | 0 | 438 |
| S1 one share | log hazard | −1789.0 | 0.6 | −8.0 | 285 |
| S2 share by type | log hazard | −1790.6 | 1.1 | −9.6 | 311 |
| S3 type + aged | log hazard | −1788.6 | 0.9 | −7.6 | 269 |
| S4a S2 + δ0 by trial | log hazard | −1788.7 | 0.7 | −7.8 | 380 |
| S4b S3 + δ0 by trial | log hazard | −1787.3 | 0.6 | −6.3 | 414 |
| S0 H/(H+κ) | linear | −1785.1 | 0.9 | 0 | 308 |
| S3 type + aged | linear | −1795.6 | 0.5 | −10.5 | 383 |
| S4a S2 + δ0 by trial | linear | −1794.6 | 0.8 | −9.5 | 347 |

Every constant-share form is 6–10 nats below S0. Log hazard is above linear by 4.1 (S0) and 7.0 (S3).

### Shares against the data (`figures/share_24h.png`, `results/share_by_type_age.csv`)

Share of 72 h deaths dead by 24 h: observed = Abbott-corrected against the trial's untreated arms, pooled over arms
with weights c72·n (unitless; arms with corrected 72 h mortality ≥ 10%); fitted = the model's share at each arm's own
corrected 72 h mortality, pooled the same way (unitless). Untreated: d24/d72 vs 1/(1 + δ0). Log-hazard fits.

| net | age | arms | observed | S0 | S1 | S2 | S3 | S4a | S4b | S2u | S2p |
|---|---|---|---|---|---|---|---|---|---|---|---|
| Untreated | new | 20 | 0.72 | 0.49 | 0.40 | 0.41 | 0.43 | 0.46 | 0.48 | 0.57 | 0.41 |
| Pyrethroid-only | new | 13 | 0.76 | 0.80 | 0.95 | 0.90 | 0.90 | 0.90 | 0.90 | 0.94 | 0.90 |
| Pyrethroid-only | aged | 10 | 0.63 | 0.70 | 0.95 | 0.90 | 0.77 | 0.90 | 0.76 | 0.94 | 0.90 |
| PBO | new | 8 | 0.93 | 0.89 | 0.95 | 0.94 | 0.94 | 0.94 | 0.94 | 0.95 | 0.94 |
| PBO | aged | 9 | 0.80 | 0.78 | 0.95 | 0.94 | 0.85 | 0.94 | 0.85 | 0.95 | 0.94 |
| Dual-AI | new | 20 | 0.91 | 0.93 | 0.95 | 0.95 | 0.95 | 0.95 | 0.95 | 0.97 | 0.95 |
| Dual-AI | aged | 11 | 0.77 | 0.82 | 0.95 | 0.95 | 0.88 | 0.95 | 0.88 | 0.97 | 0.95 |

S0 is within 0.02–0.07 of the data in every treated cell: H/(H+κ) is lower at the low pulses of pyrethroid-only
and aged nets, which is the pattern in the data (the GLM's "type + aged" effect is mostly an H effect). The constant
shares sit at 0.90–0.97 and miss pyrethroid-only nets and every aged cell except S3/S4b's aged shift. Every form
misses the untreated arms (0.40–0.57 against 0.72).

**Why the constant shares are so high: late deaths in treated arms go to the background.** For the 81 treated arms
with both time points (S2, `results/d0_drivers_s2_log.csv`): 1686 deaths between 24 and 72 h among 23 351 24 h
survivors; the fit puts 494 on the insecticide and 1188 on the background (δ0 · e^α). The same δ0 then predicts 803
late deaths in the 20 untreated arms with both time points, against 240 observed. The prior is not the cause: S2p
(δ0 ~ N+(0, 2²)) gives δ0 1.43 (1.06–1.93) vs 1.47 under the joint_v5 prior. S2u separates them: δ0_U 0.75
(0.48–1.10), δ0_T 2.15 (1.62–2.80), P(δ0_T > δ0_U) = 1, untreated 72|24 h PIT 0.27 → 0.42, but its shares rise to
0.94–0.97. The trials driving δ0_T (summed Δ log-lik, δ0_T vs δ0_U, `results/d0_drivers_s2u_log.csv`): dual_w27
(+14.0, 18 arms), dual_w19 (+10.9, 5), dual_w26 (+9.9, 18), dual_w31 (+8.8, 4), Nash trial 15 (+6.8, 2); arms A3,
G26, G38, A6, A46, D24, G24, P42 (dual-AI, PBO and pyrethroid-only, new and aged): 20–48% of 24 h survivors dying by
72 h against 1–5 expected from the insecticide. These are delayed deaths in treated arms that a constant share cannot
put on the insecticide.

Also seen (`exposure_by_reporting.R`): fitted trial log exposure is +0.28 to +0.33 in the 39 trials reporting only
24 h and −0.20 to −0.36 in the 18 reporting only 72 h, under every fit: a systematic between-group difference that
the exposure effects absorb (24 h-only pyrethroid-only arms have median mortality 27%, 72 h-only 18%).

### 24 h / 72 h figures (`figures/net_24_72_<model>.png`)

The curves barely change between forms (S3 vs S0 within 0.03 at every k, below). Where they miss data, they miss
the same way in every form: 72 h pyrethroid-only arms at k 0.1–0.35 mostly below the curve (5–20% vs 20–28%); dual-AI
72 h arms scatter 16–98% around a 60–65% curve at k < 0.4 (the open points, no own bioassays, at both extremes);
three dual-AI 24 h arms at 78–92% (k ~0.1) far above the band; Mabogini (k 0.92, 12%) far below.

### Within-trial PITs (`results/pit_within_trial.csv`, `results/pit_summary.csv`)

Mean PIT (unitless, 0.5 ideal) and share outside the central 95% (in brackets), log-hazard fits.

| arms | n | S0 | S1 | S2 | S3 | S4a | S4b | S2u | S2p |
|---|---|---|---|---|---|---|---|---|---|
| Pyrethroid-only, last time point | 107 | 0.50 (0.03) | 0.50 (0.03) | 0.50 (0.00) | 0.50 (0.03) | 0.50 (0.02) | 0.50 (0.01) | 0.49 (0.02) | 0.50 (0.03) |
| PBO, last | 69 | 0.51 (0.01) | 0.52 (0.01) | 0.52 (0.01) | 0.52 (0.01) | 0.52 (0.01) | 0.52 (0.01) | 0.51 (0.01) | 0.53 (0.01) |
| Dual-AI, last | 63 | 0.52 (0.02) | 0.52 (0) | 0.53 (0) | 0.52 (0) | 0.52 (0) | 0.52 (0) | 0.51 (0) | 0.52 (0) |
| Treated, both time points | 81 | 0.50 | 0.52 | 0.52 | 0.51 | 0.52 | 0.51 | 0.48 | 0.52 |
| Treated, 72 h only | 59 | 0.49 | 0.49 | 0.49 | 0.49 | 0.49 | 0.49 | 0.48 | 0.49 |
| Treated, 24 h only | 99 | 0.52 | 0.52 | 0.52 | 0.52 | 0.52 | 0.52 | 0.52 | 0.53 |
| Treated both, 24 h count | 81 | 0.49 | 0.48 | 0.48 | 0.48 | 0.48 | 0.48 | 0.49 | 0.48 |
| Untreated both, 72 h given 24 h | 20 | 0.35 | 0.26 | 0.27 | 0.30 | 0.27 | 0.29 | 0.42 | 0.26 |
| Untreated both, 24 h | 20 | 0.46 | 0.48 | 0.48 | 0.49 | 0.49 | 0.49 | 0.46 | 0.47 |

The treated-arm PITs cannot tell the forms apart (trial exposure and the background absorb the differences). The
untreated 72|24 h PIT is worse under every constant share than S0 (0.26–0.30 vs 0.35). S4's trial-level δ0 is
identified away from 0 (σ_d0 0.64 (0.20–1.11) in S4a, 0.66 (0.20–1.15) in S4b) but does not help the untreated arms
(0.27, 0.29): those trials' treated arms need the late deaths too.

### Hut mortality of new nets at fixed k (S3 vs S0, log hazard; `results/hut_mortality_at_k.csv`)

Proportion dead, typical exposure and background; mean (95% interval).

| time | net | k | S3 | S0 |
|---|---|---|---|---|
| 24 h | Pyrethroid-only | 0.5 / 0.9 / 0.99 | 0.26 / 0.53 / 0.76 | 0.25 / 0.52 / 0.77 |
| 24 h | PBO, West | 0.99 | 0.90 (0.75–0.96) | 0.91 (0.73–0.99) |
| 24 h | PBO, East | 0.99 | 0.90 (0.75–0.96) | 0.91 (0.73–0.99) |
| 24 h | Dual-AI | 0.5 / 0.9 / 0.99 | 0.62 / 0.76 / 0.88 | 0.61 / 0.75 / 0.88 |
| 24 h | Dual-AI minus pyrethroid-only | 0.99 | 0.12 (0.04–0.23) | 0.10 (0.02–0.23) |
| 72 h | Pyrethroid-only | 0.99 | 0.85 (0.62–0.99) | 0.81 (0.60–0.97) |
| 72 h | Dual-AI minus pyrethroid-only | 0.99 | 0.08 (0.00–0.20) | 0.09 (0.01–0.21) |

The share form does not move the net-effect estimates (differences ≤ 0.04).

### Diagnostics

All fits: 0 divergent, max Rhat ≤ 1.005, min bulk ESS 849–1243 (σ_x, σ_epsx, σ_eps0 or σ_0); 3.7–12 min on 4 vCPU.

## Conclusion

None of the simple constant shares (S1–S4) fits better than the current H/(H+κ): by log ML they are 6–10 nats worse,
and against the data they put 90–97% of insecticide deaths at 24 h where pyrethroid-only and aged nets show 63–76%.
H/(H+κ) already gives the data's pattern (lower share for weaker pulses). What none of the forms fixes is the
background: δ0 is driven by delayed deaths in treated arms (dual_w27, w19, w26, w31, Nash 15), which then over-predict
untreated late deaths by 3x. That is a model problem in the late deaths of treated arms, not a share-form choice.

## Compute (RunPod, EU-RO-1, volume ir-cube-greta, `s3://x48lck7qih/share_24_72/`)

list-cpu-types at 20:20 AWST: no EU-RO-1 at 8 vCPU; 4 vCPU cpu3c and cpu5c HIGH. Most create attempts failed on
capacity (cpu5c every time); 11 cpu3c 4-vCPU pods ($0.12/h) were created one at a time (`logs/pods.txt`). About 8.6
pod-hours, ≈ $1.03 (hourly rate, not a billing read), of which ≈ $0.26 was pods idling 11–35 min after their jobs
finished (my end watcher stalled on slow S3 listings). list-pods empty at 22:00 AWST. On the box: only stanc checks, a
fixed-parameter smoke test, data export and the analysis, each in `systemd-run --user --scope -p MemoryMax=4G`.

# Phase 2 (2 Dec, 22:10–00:30 AWST): conditional 24 h share (F models)

## Model changes (from S0, log-hazard k form, pyr_form 3)

- 72 h: m72 = 1 − exp(−(Λ0 + H)). Λ0 is now the background hazard **by 72 h** (no δ0; the alpha prior N(−2.8, 1.5)
  is kept and now applies to the 72 h background — my choice, not briefed). H: unchanged insecticide dose.
- 24 h: m24 = f·m72, logit f = β_type + γ_type·age (+ u_j in F3/F3a). No background/insecticide split, no κ, no δ0.
  β for untreated, pyrethroid-only, PBO, dual-AI; untreated has no γ.
- Likelihood: both counts: d72 ~ BB(n, m72, ρ_h), d24 | d72 ~ BB(d72, f, ρ_f); 24 h only: d24 ~ BB(n, f·m72, ρ_h);
  72 h only: d72 ~ BB(n, m72, ρ_h). Priors β ~ N(1.5, 1), γ ~ N(0, 1), ρ_f as ρ_h, σ_f ~ N+(0, 1).
- Variants: F1 one γ on the aged indicator; F2 γ by type on the aged indicator; F2a γ by type × net age in years
  (Nick's change, 22:25); F3a = F2a + trial effect u_j ~ N(0, σ_f²) on logit f, shared by all arms of trial j
  (untreated included). F3 (indicator + trial effect) was not run (replaced by F3a). F2a_pow: F2a with the power k
  form (pyr_form 4, below).
- pyr_form 4 (power, Nick 22:40): pyrethroid hazard (η0 + η1 k^γk)·2^(−A/T_pyr), PBO hazard φ η1 (1 − k^γk)·2^(−A/T_PBO),
  γk ~ lognormal(0, 1); rest as the linear form 0 (γk = 1 recovers it).
- Files: `joint_cond.stan` (options gamma_by_type, trial_f, age_lin, pyr_form 4), `export_cond.R`,
  `runpod/pod_fit_cond.R`, `runpod/pod_ss_cond.R`, `analyse_cond.R`, `arm_ll_compare.R`, `plot_forms.R`. Stepping
  stones exactly as S0/S3 (20 rungs, (k/20)³, all hut arms tempered, 500 + 600 × 4 chains, seeds 3000 + k).

## Log marginal likelihood (`results/cond_evidence.csv`, `ml/`)

| model | log ML (nats) | SE (nats) | vs S0 log hazard (nats) |
|---|---|---|---|
| S0 log hazard (H/(H+κ), δ0) | −1781.0 | 0.5 | 0 |
| F1 one γ, aged indicator | −1798.4 | 0.6 | −17.4 |
| F2 γ by type, aged indicator | −1800.6 | 0.7 | −19.6 |
| F2a γ by type × net age (years) | −1799.0 | 0.7 | −18.0 |
| F2a, power k form | −1803.0 | 0.9 | −22.0 (−4.0 vs F2a log hazard) |
| F3a F2a + trial effect on logit f | −1769.8 | 0.8 | +11.1 |

All: 0 divergent; stepping-stone min ESS 189–347; max R-hat of the log-likelihood ≤ 1.03.

Where F2a loses to S0 (`arm_ll_compare.R`, posterior-mean log-likelihood per arm, F2a − S0, total −31 nats in
sample): pyrethroid-only arms with observed mortality < 30% (−8.1, 76 arms) and > 85% (−6.8, 5 arms; Zeneti Nash
trials 10 and 24 at 93–95% 24 h mortality), dual-AI < 30% (−3.6) and > 85% (−4.7), PBO < 30% (−3.0). That is, both
ends of the dose range: S0's share H/(H+κ) rises with dose, a constant-by-type share cannot. F3a recovers it with the
trial effect (+33.5 nats in sample vs S0, spread over all types). **The fair test of the trial effect is S0 with the same
trial effect on its share (not run); F3a's gain may be the trial effect, not the conditional form.**

## Parameters (`results/cond_parameters.csv`; mean, 95% interval)

| parameter | F1 | F2 | F2a | F3a |
|---|---|---|---|---|
| share, new untreated, plogis β (proportion) | 0.66 (0.58–0.74) | 0.66 (0.57–0.74) | 0.66 (0.58–0.74) | 0.75 (0.66–0.83) |
| share, new pyrethroid-only | 0.81 (0.77–0.86) | 0.81 (0.76–0.86) | 0.81 (0.76–0.85) | 0.79 (0.71–0.85) |
| share, new PBO | 0.90 (0.86–0.93) | 0.91 (0.87–0.94) | 0.91 (0.87–0.95) | 0.89 (0.83–0.94) |
| share, new dual-AI | 0.87 (0.83–0.91) | 0.86 (0.80–0.90) | 0.86 (0.81–0.90) | 0.90 (0.86–0.94) |
| γ pyrethroid-only (logit; F1/F2 per aged arm, F2a/F3a per year) | −1.05 (−1.42 to −0.69), common | −0.93 (−1.50 to −0.37) | −0.47 (−0.74 to −0.19) | −0.26 (−0.48 to −0.04) |
| γ PBO | | −1.38 (−2.04 to −0.73) | −0.75 (−1.06 to −0.44) | −0.52 (−0.78 to −0.25) |
| γ dual-AI | | −0.72 (−1.31 to −0.12) | −0.39 (−0.67 to −0.10) | −0.43 (−0.66 to −0.19) |
| σ_f (logit) | | | | 0.98 (0.64–1.43) |
| ρ_f | 0.12 (0.09–0.17) | 0.12 (0.09–0.17) | 0.12 (0.08–0.16) | 0.04 (0.02–0.07) |
| ρ_h | 0.03 | 0.03 | 0.03 | 0.02 |
| α (log 72 h background) | −2.45 | −2.46 | −2.46 | −2.51 (−2.92 to −2.15) |

κ: n/a. Net ages of aged arms: 0.5 y (1 arm), 1 y (9), 2 y (17), 3 y (12). Power form (F2a_pow): γk 4.59 (1.81–8.23),
η0 0.14 (0.08–0.21), η1 1.80 (0.58–3.61) — strongly convex in k.

## Observed vs fitted share d24/d72 (`results/cond_share.csv`; arms with both counts and d72 > 0)

Median-arm and pooled (Σd24/Σd72) ratios, proportion; fitted = posterior mean of each arm's f (with its fitted effects).

| type, age | arms | obs median | obs pooled | F2a median | F2a pooled | F3a median | F3a pooled |
|---|---|---|---|---|---|---|---|
| untreated, new | 20 | 0.59 | 0.72 | 0.66 | 0.66 | 0.64 | 0.67 |
| pyrethroid-only, aged | 11 | 0.64 | 0.66 | 0.63 | 0.64 | 0.56 | 0.67 |
| pyrethroid-only, new | 19 | 0.72 | 0.75 | 0.81 | 0.81 | 0.68 | 0.74 |
| PBO, aged | 10 | 0.76 | 0.79 | 0.70 | 0.71 | 0.67 | 0.78 |
| PBO, new | 9 | 0.84 | 0.92 | 0.91 | 0.91 | 0.83 | 0.93 |
| dual-AI, aged | 12 | 0.75 | 0.78 | 0.74 | 0.74 | 0.72 | 0.79 |
| dual-AI, new | 20 | 0.87 | 0.90 | 0.86 | 0.86 | 0.85 | 0.90 |

Without the trial effect the new pyrethroid-only share is too high (0.81 vs 0.72–0.75); F3a matches.

## Within-trial residuals (`results/cond_pit.csv`, `cond_pit_arms.csv`)

Randomised PITs with each arm's fitted effects; mean PIT, then the proportion of arms outside 2.5–97.5% (expected 0.05).

| group | F2 | F2a | F3a |
|---|---|---|---|
| d24 given d72: pyrethroid-only, new (19 arms) | 0.31 (0.16) | 0.28 (0.16) | 0.45 (0.00) |
| d24 given d72: pyrethroid-only, aged (11) | 0.47 (0.00) | 0.46 (0.00) | 0.52 (0.00) |
| d24 given d72: PBO, new (9) | 0.31 (0.11) | 0.33 (0.11) | 0.45 (0.00) |
| d24 given d72: PBO, aged (10) | 0.46 (0.00) | 0.48 (0.00) | 0.52 (0.00) |
| d24 given d72: dual-AI, new (20) | 0.50 (0.00) | 0.48 (0.05) | 0.51 (0.05) |
| d24 given d72: dual-AI, aged (12) | 0.47 (0.08) | 0.47 (0.00) | 0.51 (0.00) |
| d24 given d72: untreated (20) | 0.42 (0.10) | 0.42 (0.10) | 0.41 (0.10) |
| untreated, exact d72 given d24 (20) | 0.57 (0.00) | 0.57 (0.00) | 0.60 (0.05) |
| last count, 24 h-only arms (99) | 0.53 (0.02) | 0.53 (0.02) | 0.52 (0.00) |
| last count, 72 h-only arms (59) | 0.50 (0.02) | 0.50 (0.02) | 0.49 (0.02) |

PIT on deaths: low = fewer 24 h deaths than fitted. F2/F2a over-predict the 24 h share of new pyrethroid-only and PBO
arms; F3a removes it. The phase-1 "untreated 72|24 PIT" (0.35) was a marginal 72 h-count PIT, not conditional; the
exact conditional one (enumeration over d72 given d24) is 0.57–0.60 here.

## 24 h-only vs 72 h-only trial exposure (`results/cond_exposure.csv`; mean fitted trial log exposure)

| trials reporting | trials | S0 | F2a | F3a |
|---|---|---|---|---|
| 24 h only | 39 | +0.28 | +0.24 | +0.27 |
| 72 h only | 18 | −0.20 | −0.20 | −0.21 |
| both | 12 | −0.13 | −0.02 | −0.05 |

The offset (about 0.45–0.5 on log exposure) is unchanged by the share form.

## Figures

- `figures/net_24_72_f{1,2,2a,3a}_log.png`: 2×2 (pyrethroid-only, dual-AI × 24 h, 72 h), typical trial.
- `figures/forms_24_72_f2a.png`: log-hazard vs power k form (both F2a), same axes, Zeneti and Mabogini marked.

Under the F forms m24 → plogis(β) as k → 1 (72 h → 1), so new pyrethroid-only 24 h mortality is capped at about 0.8
for a typical trial; the Zeneti 24 h arms at 93–95% sit above the curve (F3a's trial effects take them).

## Hut mortality, new nets (`results/cond_hut_mortality_at_k.csv`, `forms_hut_mortality_at_k.csv`; typical trial; mean, 95%)

| net | time | k | F3a log hazard | S0 log hazard |
|---|---|---|---|---|
| pyrethroid-only | 24 h | 0.5 / 0.9 / 0.99 | 0.29 / 0.60 / 0.75 (0.62–0.83) | 0.25 / 0.52 / 0.77 (0.54–0.96) |
| PBO West | 24 h | 0.5 / 0.9 / 0.99 | 0.47 / 0.80 / 0.88 | 0.41 / 0.71 / 0.91 |
| PBO East | 24 h | 0.5 / 0.9 / 0.99 | 0.52 / 0.80 / 0.88 | 0.47 / 0.72 / 0.91 |
| dual-AI | 24 h | 0.5 / 0.9 / 0.99 | 0.62 / 0.80 / 0.89 | 0.61 / 0.75 / 0.88 |
| dual − pyrethroid | 24 h | 0.5 / 0.9 / 0.99 | 0.33 / 0.20 / 0.13 (0.08–0.20) | 0.36 / 0.23 / 0.10 (0.02–0.23) |
| pyrethroid-only | 72 h | 0.5 / 0.9 / 0.99 | 0.37 / 0.76 / 0.96 (0.79–1.00) | 0.33 / 0.58 / 0.81 (0.60–0.97) |
| PBO West | 72 h | 0.5 / 0.9 / 0.99 | 0.53 / 0.89 / 0.99 | 0.48 / 0.75 / 0.93 |
| PBO East | 72 h | 0.5 / 0.9 / 0.99 | 0.58 / 0.89 / 0.99 | 0.53 / 0.76 / 0.93 |
| dual-AI | 72 h | 0.5 / 0.9 / 0.99 | 0.69 / 0.88 / 0.98 | 0.66 / 0.79 / 0.91 |
| dual − pyrethroid | 72 h | 0.5 / 0.9 / 0.99 | 0.32 / 0.12 / 0.02 (0.00–0.11) | 0.33 / 0.21 / 0.09 (0.01–0.21) |

The 72 h curves differ most at high k: pyrethroid-only at k 0.9 is 0.76 under F3a vs 0.58 under S0, and the 72 h
dual-AI advantage at k 0.9 / 0.99 is 0.12 / 0.02 vs 0.21 / 0.09. The pyrethroid k curve is steeper in the F fits
(b 0.98–1.02, a −0.99 to −1.12) than in S0 (b 0.74, a −1.23): with δ0 gone, the 72 h counts are fitted by H alone.

Log hazard vs power form (both F2a; proportions, mean):

| net | time | k 0.5 | k 0.9 | k 0.99 | k 1 |
|---|---|---|---|---|---|
| pyrethroid-only, log hazard | 24 h | 0.28 | 0.57 | 0.76 | 0.81 |
| pyrethroid-only, power | 24 h | 0.22 | 0.58 | 0.67 | 0.68 |
| dual-AI, log hazard | 24 h | 0.57 | 0.73 | 0.83 | 0.86 |
| dual-AI, power | 24 h | 0.56 | 0.74 | 0.79 | 0.79 |
| dual − pyrethroid, log hazard | 24 h | 0.30 | 0.16 | 0.08 | 0.05 (−0.02–0.12) |
| dual − pyrethroid, power | 24 h | 0.34 | 0.16 | 0.12 | 0.11 (0.01–0.25) |
| pyrethroid-only, log hazard | 72 h | 0.34 | 0.71 | 0.93 | 1.00 |
| pyrethroid-only, power | 72 h | 0.27 | 0.71 | 0.82 | 0.83 |
| dual-AI, log hazard | 72 h | 0.67 | 0.85 | 0.97 | 1.00 |
| dual-AI, power | 72 h | 0.66 | 0.86 | 0.92 | 0.92 |
| dual − pyrethroid, log hazard | 72 h | 0.32 | 0.15 | 0.03 | 0.00 |
| dual − pyrethroid, power | 72 h | 0.38 | 0.16 | 0.10 | 0.09 (0.01–0.25) |

The forms agree at k 0.9 and differ only at the top end, where there are few arms (Zeneti). The log-hazard form sends
hut mortality to 1 at k = 1 by construction; the power form levels off at about 0.83 (72 h). Log ML favours log hazard
by 4.0 nats (SE about 1.2).

## Conclusion

A share constant by type and age (F1, F2, F2a) is 17–20 nats worse than S0: S0's share rises with dose and the data
need that at both ends. Linear net age beats the aged indicator by 1.6 nats (F2a vs F2), within noise. A trial effect
on the share (σ_f ≈ 1 on logit) is strongly supported: F3a beats F2a by 29 nats and S0 by 11, and removes the share
misfit in new pyrethroid-only and PBO arms. Not tested: S0 + the same trial effect, which is the comparison that says
whether the conditional form itself helps. The 24/72 h trial exposure offset is untouched.

## Compute (phase 2)

RunPod (before Nick's stop at 22:14 AWST): list-cpu-types at 22:10 AWST: EU-RO-1 4 vCPU cpu5c ($0.14/h), cpu5g, cpu5m
listed, no 8 vCPU; most creates failed on capacity. One pod: erufonuannzrhy (F2, cpu3c 4 vCPU, $0.12/h), created
22:13, job DONE about 22:40, deleted 22:41 AWST (about $0.06). list-pods empty 22:41 AWST. No other pods created.
Box: F1 fit, F2a, F2a_pow, F3a fits and stepping stones, F1 stepping stones, one job at a time, each in
`systemd-run --user --scope -p MemoryMax=6G`, 4 chains / 4 cores; fits 4–5 min, stepping stones 22–25 min; 22:14–00:15
AWST. No OOM. Analyses in MemoryMax=4G scopes.

# Phase 3 (3 Dec, 00:19–01:20 AWST): S0 + trial effect (S0t), F3a with the power k form

## Model changes

- S0t: S0 (H/(H+κ), log-hazard k form, δ0 as S0) with a trial effect on the share: log κ_j = log κ + σ_k z_j,
  z_j ~ N(0, 1), σ_k ~ N+(0, 1), one per trial (applies to the treated arms; untreated arms have no insecticide share
  in S0). `joint_share.stan` option kappa_trial; it now also returns H_a (insecticide dose per arm).
- F3a_pow: F3a with pyr_form 4 (power k form).
- Same fit and stepping-stone settings; box, one job at a time, MemoryMax=6G scopes, 4 chains / 4 cores.

## Log marginal likelihood (nats)

| model | log ML | SE | vs S0 | vs F3a |
|---|---|---|---|---|
| S0 (H/(H+κ), δ0) | −1781.0 | 0.5 | 0 | −11.1 |
| S0t (S0 + trial effect on log κ) | −1767.5 | 0.8 | +13.5 | +2.3 |
| F3a (conditional share + trial effect, log hazard) | −1769.8 | 0.8 | +11.1 | 0 |
| F3a_pow (F3a, power k form) | −1774.2 | 0.7 | +6.8 | −4.3 |

Stepping stones: 0 divergent, min ESS 307–363, max R-hat of the log-likelihood ≤ 1.02. Fits: 0 divergent, max R-hat
≤ 1.007, min bulk ESS 825 (F3a_pow), 964 (S0t).

The fair test: with the same trial effect, S0's dose-dependent share is 2.3 nats better than the conditional share
(SE of the difference about 1.1). F3a's gain over S0 was the trial effect. The log-hazard k form beats the power form
by 4.3 nats with the trial effect in (4.0 without).

S0t parameters (mean, 95%): κ 0.088 (0.049–0.142), σ_k 0.94 (0.57–1.46) on log κ, δ0 0.71 (0.48–1.01; S0 1.05),
ρ_h 0.021 (0.016–0.027), a −1.16, b 0.77 (0.52–1.04). F3a_pow: γk 4.1 (1.6–7.5), σ_f 0.99, ρ_f 0.04.

## d24 | d72 within-trial PIT (`pit_dose.R`; `results/pit_dose.csv`, `pit_dose_slope.csv`)

Exact randomised PIT of 24 h deaths given 72 h deaths, with each arm's fitted effects (300 draws); for S0t by
enumerating the joint of the two survivor counts. Arms with both counts and d72 > 0. Mean PIT, then the proportion of
arms outside 2.5–97.5% (expected 0.05). Low = fewer 24 h deaths than fitted.

| group | arms | F2a (no trial effect) | F3a | S0t | F3a_pow |
|---|---|---|---|---|---|
| untreated | 20 | 0.41 (0.00) | 0.41 (0.10) | 0.47 (0.05) | 0.43 (0.05) |
| pyrethroid-only, new | 19 | 0.31 (0.21) | 0.46 (0.00) | 0.49 (0.00) | 0.45 (0.00) |
| pyrethroid-only, aged | 11 | 0.47 (0.00) | 0.53 (0.00) | 0.53 (0.00) | 0.51 (0.00) |
| PBO, new | 9 | 0.38 (0.11) | 0.49 (0.00) | 0.55 (0.00) | 0.51 (0.00) |
| PBO, aged | 10 | 0.48 (0.00) | 0.54 (0.00) | 0.46 (0.00) | 0.52 (0.00) |
| dual-AI, new | 20 | 0.49 (0.00) | 0.49 (0.05) | 0.48 (0.05) | 0.50 (0.05) |
| dual-AI, aged | 12 | 0.47 (0.08) | 0.51 (0.00) | 0.48 (0.00) | 0.53 (0.00) |
| within-trial H tertile: low | 28–30 | 0.40 (0.14) | 0.48 (0.00) | 0.47 (0.00) | 0.47 (0.00) |
| within-trial H tertile: mid | 20–22 | 0.45 (0.05) | 0.53 (0.00) | 0.54 (0.00) | 0.53 (0.00) |
| within-trial H tertile: high | 29–30 | 0.43 (0.03) | 0.49 (0.03) | 0.48 (0.03) | 0.49 (0.03) |

Tertiles: treated arms ranked by posterior mean log H within their trial (79 arms, 14 trials with ≥ 2 treated arms with
both counts). Within-trial slope of PIT on centred log H (PIT per unit log H): F2a 0.025 (SE 0.048), F3a −0.016 (0.043),
S0t −0.018 (0.043), F3a_pow 0.001 (0.044); Spearman −0.08 to 0.06. No dose trend in the share remains within trials
under any of them — the constant-by-type share (F3a) shows none either, so the data within trials don't
distinguish a dose-dependent share from a constant one; the 2.3 nats for S0t come from elsewhere (between-trial and
the 24 h-only arms, not traced).

## 24 h-only vs 72 h-only trial exposure (`results/exposure_dose.csv`; mean fitted trial log exposure)

| trials reporting | trials | S0 | S0t | F3a | F3a_pow |
|---|---|---|---|---|---|
| 24 h only | 39 | +0.28 | +0.30 | +0.27 | +0.34 |
| 72 h only | 18 | −0.20 | −0.23 | −0.21 | −0.28 |
| both | 12 | −0.13 | −0.07 | −0.05 | −0.12 |
| mixed | 6 | +0.17 | +0.11 | +0.11 | −0.04 |

The offset (about 0.5 on log exposure) stays with the trial effect in, in every form.

## Compute (phase 3)

Box only, no RunPod: S0t fit 00:19–00:25, stepping stones to 00:51; F3a_pow fit to 00:57, stepping stones to 01:20 AWST.
No OOM. Files: `jobs/j_s0t_log/`, `jobs/j_f3a_pow/`, `fits/s0t_log.rds`, `fits/f3a_pow.rds`, `ml/`.

# Phase 4 (3 Dec, 05:00–08:xx AWST): ratio figure, monotone spline k form (f3a_spl), hut design

## Ratio of the nets' own killing, 72 h (`plot_ratio.R`, `figures/ratio_f3a.png`)

(1 − e^(−H_dual)) / (1 − e^(−H_pyr)), new nets, typical trial, no background; posterior mean and pointwise 95%;
Churcher et al.'s chain at their medians dashed (as joint_v4/plot_scenarios.R); ratio 1 dotted. 72 h only (Nick).

| k | log hazard | power | spline | Churcher chain |
|---|---|---|---|---|
| 0.1 | 5.85 (4.27–8.17) | 4.40 (3.41–5.74) | 5.14 (3.85–6.94) | 2.47 |
| 0.5 | 2.14 (1.69–2.65) | 2.87 (1.98–3.97) | 2.57 (1.91–3.38) | 1.85 |
| 0.9 | 1.20 (1.03–1.50) | 1.25 (1.06–1.64) | 1.18 (1.00–1.63) | 1.67 |
| 0.99 | 1.03 (1.00–1.15) | 1.15 (1.01–1.50) | 1.08 (1.00–1.42) | 1.65 |
| 1 | – (curve stops at 99%) | 1.14 (1.01–1.49) | 1.07 (1.00–1.40) | 1.64 |

## Monotone penalised spline k form (pyr_form 5), F3a share

Model (flag: all choices below not specified by Nick are marked *):
- log λ_pyr(k) = s(k) = Σ_j B_j(k) c_j, cubic B-splines, 12 basis functions, clamped knots at 0 and 1, 8 uniform
  interior knots (1/9 … 8/9)*. s(0) = c_1, s(1) = c_12 (clamped). Stan function `bspline3` (Cox–de Boor) checked
  against R `splines::splineDesign` (max difference 3e-9).
- c_1 ~ N(c1_mean, 1.5), c1_mean = −2.30 = the F3a log-hazard fit's log λ at k = 0.1 (posterior means a −0.99,
  b 1.02)*; c_j = c_{j−1} + d_j, d_j = τ dz_j, dz_j ~ N+(0, 1) (non-centred*; equivalent to d_j ~ N+(0, τ)),
  τ ~ N+(0, 1). The penalty shrinks the increments to 0, i.e. towards a flat curve (no killing gain with k), not
  towards linear or the log-hazard shape.
- PBO: φ (λ_pyr(1) − λ_pyr(k)) 2^(−A/T_PBO) (φ_E in the East), ell_B kept. This reduces to the current forms for the
  linear (λ(1) − λ(k) = η1 (1 − k)) and power (η1 (1 − k^γ)) forms; NOT for the log-hazard form, whose PBO hazard is
  φ η1 (1 − k) with a separate η1 (λ(1) is infinite there).
- η0, η1 are left in the model unused (prior only)*; the log ML is unaffected (their prior integrates to 1).
- Everything else as F3a (linear net age by type, trial effect on logit share). Files: `joint_cond.stan` (data NBS,
  knots_s, c1_mean added to every data set; old copy `logs/joint_cond_before_spline.stan`), `pyr_hazard.R`,
  `export_cond.R`, `runpod/data/f3a_spl.rds`, `jobs/j_f3a_spl/`, `fits/f3a_spl.rds`.

Fit (box, 4 chains, MemoryMax=6G; 24 min, 5x the other forms): 3 divergent transitions (of 8000), max R-hat 1.006, min
bulk ESS 598 (σ_epsx). τ 0.50 (0.23–0.94). Fitted s(k) (c_j, mean and 95%):
c_1 −2.74 (−3.82 to −1.97), c_4 −1.81, c_6 −1.39, c_8 −0.70 (−1.32 to 0.03), c_10 0.39 (−0.58 to 1.57),
c_12 = s(1) 1.17 (−0.16 to 2.67): λ_pyr rises from 0.065 at k = 0 to about 3.2 (median scale) at k = 1, steepest
above k ≈ 0.7. Other: φ 0.05 (0.00–0.19), φ_E 0.14 (0.02–0.54), ell_B 1.51, η_chl 0.74, σ_f 1.02, ρ_f 0.04.
Figures: `figures/fit_f3a_spl.png`, `resistance_f3a_spl.png`, `age_f3a_spl.png`, `ratio_f3a.png` (third panel).

Log ML (stepping stones as F3a: 20 rungs, 4 × 600 draws; 94 min on the box, 05:56–07:30 AWST; 0 divergent, min ESS
436, max R-hat of the log likelihood 1.019; `ml/f3a_spl.csv`):

| model | log ML (nats) | SE | vs spline |
|---|---|---|---|
| F3a log hazard | −1769.8 | 0.81 | +3.2 (SE 1.0) |
| F3a spline | −1773.0 | 0.64 | 0 |
| F3a power | −1774.2 | 0.66 | −1.2 (SE 0.9) |

Spline vs power: +1.2 nats (weights 77% / 23% between those two, equal prior odds). The log-hazard form (now out of
the comparison set) still has the highest log ML.

## Hut design (`hut_design.R`, `resid_hut.R`; `results/hut_design_trials.csv`, `hut_design_counts.csv`, `resid_hut_*.csv`)

Assignment (77 trials): West African 42, East African 13, Ifakara 2 (dual_w22, dual_w23, Lupiro; Kibondo 2022), not
known 17. Sources: Nash 2021 database A1 column Hut (25 Nash trials); va/dual_ai_eht_arms.csv by source paper
(dual_w; Lissenden 2025 split by site: Tiassale West, Misungwi East; Kibondo 2022 Ifakara and Ifakara variants);
pbo/data_pbo_trials.csv and citn/data_citn_trials.csv by key. Flags: pbo_whopes2012olysetplus_Muheza_2012 = East
African rests on Churcher 2024's sheet (the WHOPES report does not state it); GGDam/Asendabo (Ethiopia) has Nash trial 3
East African and pbo_yewhalaw2022 West African, as extracted.
Not assigned (no design in any extraction; not guessed): 13 Churcher 2024 unpublished dual-AI rows (dual_w2, w4–w9,
w11, w12, w14, w16–w18; no site or paper), hughes2020_Tengrela_2016wild and _2017wild, syme2021_cove_2018 (the other
trials at Tengrela and Cove are West African), kweka2019_MAGNet (Zeneti; the other Zeneti trials are East African).

Arms by hut design × net type × k (posterior mean k of the arm's population, f3a_log; all ages):

| hut design | net | k 0–0.25 | 0.25–0.5 | 0.5–0.75 | 0.75–0.9 | 0.9–1 |
|---|---|---|---|---|---|---|
| West African | pyrethroid-only | 38 (26 trials) | 12 (10) | 4 (3) | 4 (4) | 0 |
| West African | PBO | 35 (17) | 10 (8) | 2 (1) | 4 (4) | 0 |
| West African | dual-AI | 25 (12) | 2 (2) | 3 (2) | 0 | 0 |
| East African | pyrethroid-only | 1 (1) | 13 (3) | 4 (4) | 1 (1) | 6 (4) |
| East African | PBO | 12 (2) | 0 | 2 (2) | 1 (1) | 1 (1) |
| East African | dual-AI | 1 (1) | 12 (2) | 2 (2) | 0 | 0 |
| Ifakara | pyrethroid-only / dual-AI | 0 | 0 | 4 (2) / 4 (2) | 0 | 0 |
| not known | pyrethroid-only / PBO / dual-AI | 9 / 0 / 6 | 11 / 1 / 8 | 0 / 1 / 0 | 0 | 0 |

Untreated arms: West African 43 (40 trials), East African 19 (13), Ifakara 4 (2), not known 6 (5).
**Confounding with k: every arm above k = 0.9 is in East African huts** (Nash trials 10, 11, 24 at Zeneti, k 0.99–1.00;
Nash trial 12 at Mabogini, 0.92). West African huts have no arm above k = 0.9 (highest 0.85). The top of every k curve
rests on East African huts only; hut design and k cannot be separated there. Hut design is also almost entirely
region (East African huts are all in East Africa; West African huts in East Africa only at Mayuge, Uganda and
Asendabo, Ethiopia), so it cannot be separated from region (and from φ_E, which is East vs West).

Residuals: arm-level mid-p quantile residuals of the 24 h and 72 h counts (marginal, beta-binomial, 500 draws) against
the typical-trial prediction (site, trial, background, exposure, dual-AI arm and share trial effects all 0; each arm at
its fitted k and age); split into trial mean (between) and deviation from it (within), as share_resid/resid_m0.R.
Figures `figures/resid_hut_f3a_{log,pow,spl}.png` (identical axes).

Between trials (mean of trial-mean residuals, 95% t interval over trials; positive = more deaths than the typical trial):

| fit | time | West African | East African | Ifakara | not known |
|---|---|---|---|---|---|
| log hazard | 24 h | 0.72 (0.34 to 1.10), 39 trials | −0.29 (−1.66 to 1.09), 13 | −1.00, 1 | −0.69 (−2.14 to 0.76), 4 |
| log hazard | 72 h | 0.65 (0.28 to 1.01), 15 | −0.86 (−2.16 to 0.44), 5 | −0.24 (−1.00 to 0.52), 2 | −0.49 (−1.37 to 0.39), 14 |
| power | 24 h | 0.64 (0.23 to 1.05) | −0.13 (−1.58 to 1.33) | −0.86 | −0.77 (−2.02 to 0.48) |
| power | 72 h | 0.49 (0.05 to 0.92) | −0.88 (−2.43 to 0.67) | −0.11 (−0.86 to 0.64) | −0.60 (−1.54 to 0.33) |
| spline | 24 h | 0.70 (0.31 to 1.08) | −0.23 (−1.64 to 1.18) | −0.80 | −0.73 (−2.10 to 0.64) |
| spline | 72 h | 0.63 (0.23 to 1.03) | −0.83 (−2.33 to 0.68) | −0.07 (−0.57 to 0.43) | −0.52 (−1.40 to 0.37) |

Within trials (mean deviation from the trial mean, SE; f3a_spl; log and power within 0.15 of these):

| net | time | West African | East African |
|---|---|---|---|
| untreated | 24 h | −0.81 (0.26), 35 arms | +0.20 (0.24), 19 |
| untreated | 72 h | −1.16 (0.35), 18 | +0.52 (0.31), 9 |
| pyrethroid-only | 24 h / 72 h | +0.19 (0.10) / −0.01 (0.19) | +0.15 (0.18) / +0.03 (0.21) |
| PBO | 24 h / 72 h | +0.18 (0.12) / +0.26 (0.17) | −0.18 (0.25) / −0.01 (0.27) |
| dual-AI | 24 h / 72 h | +0.61 (0.32) / +0.62 (0.21) | −0.31 (0.25) / −0.34 (0.20) |

Reading: West African-hut trials kill more than the typical trial overall, and within them the untreated arm kills
less and the dual-AI arms more than the model's contrast; in East African huts the contrasts go the other way (weakly).
So the treated-vs-untreated contrast, especially for dual-AI, is larger in West African huts. The within-trial
mean squares are near 1 (0.8–1.6) except Ifakara 72 h (3.7–3.9, 12 arms). Not added to the model (as asked).
Fit figures with points by hut design: `figures/fit_hut_f3a_{log,pow,spl}.png` (filled = own bioassay, open = none).

## Uncertainty display mock-up (`uncert_mock.R`, `figures/uncert_mock_f3a_spl.png`)

Pyrethroid-only 24 h panel (f3a_spl), five versions: A points; B + k 95% interval; C + Jeffreys 95% interval of
d24/n; D 2-D normal ellipses (posterior mean and covariance of (k, fitted arm 24 h mortality with all effects)), 30%
coverage (Nick asked for smaller ellipses than 50%; 30% vs 40%: 30% keeps the k < 0.3 arms apart), fill 9% grey with a faint
perimeter, no centre points; E D + raw value (pooled own bioassay, d24/n; open: no own bioassay), line ending at the
ellipse centre. Ellipses are clipped at 0 and 1 (normal approximation poor near k = 1). The panel C mock-ups
(agemock1/4) were drawn and then dropped at Nick's request; their code and files are removed.

## Main figure set (Nick, 3 Dec 2026)

`plot_net_types_cond.R` is the main plotting code; use it (args: fit names) for every hut-model fit from here on:
- `fit_<fit>.png`: fit to data, style C (k and Jeffreys intervals, data under the alpha 0.7 colour-matched ribbon).
- `popdev_<fit>.png`: population deviations, style F (30% ellipses, sample and population deviation lines, legend).
- `resistance_<fit>.png`, `age_<fit>.png`: model behaviour, proportion killed and stacked hazards (unchanged).
Plus `plot_ratio.R` -> `ratio_f3a.png`: 72 h dual-AI / pyrethroid-only killing with Churcher's medians dashed.
`uncert_mock.R` is the mock-up that chose these styles (kept for the record, not part of the set).

### Draft captions (3 Dec 2026, shortened; details in the methods text below)

**fit_<fit>.png.** Hut mortality of new nets against bioassay mortality at 24 h (A) and 72 h (B), and against net
age at 72 h (C). Lines and bands: typical trial, posterior mean and 95% credible interval. Points: trial arms, with
95% intervals; open points: populations without their own bioassays.

**popdev_<fit>.png.** Deviations of trial arms from the typical trial, new nets, 24 h (top) and 72 h (bottom).
Ellipses: 30% posterior regions of each arm's estimated bioassay and hut mortality.

**resistance_<fit>.png.** Modelled killing by new nets against bioassay mortality: proportion killed by 72 h (A) and
killing hazard by active ingredient (B).

**age_<fit>.png.** Modelled killing against net age at 50% bioassay mortality: proportion killed by 72 h (A) and
killing hazard by active ingredient (B).

**ratio_f3a.png.** Ratio of 72 h killing by new dual-AI to new pyrethroid-only nets against bioassay mortality, for
three forms of the pyrethroid–resistance relationship. Dashed: Churcher et al. (2024).

### Draft methods text for the supplement: presenting the fitted model

We show the fitted model against the data in two ways. In the fit figures, each trial arm is plotted at its observed
proportion of mosquitoes dead (24 h or 72 h after collection) and at the posterior mean of its population's
bioassay mortality, the mortality of that population in WHO discriminating-dose bioassays. Vertical lines are
Jeffreys 95% intervals of the observed proportion; horizontal lines are 95% credible intervals of bioassay
mortality; point area is proportional to the number of mosquitoes caught. Populations with their own bioassays are
shown filled; those without, whose bioassay mortality is estimated from the IR cube and nearby bioassays only, are
open. Curves and bands are posterior means and 95% credible intervals of hut mortality for a typical trial, with
site, trial and arm effects set to zero and background mortality included. For aged nets, arms are pooled by trial,
product and age, and curves are drawn at 14% bioassay mortality, the median of the trials that tested aged nets.

The population-deviation figures separate the two sources of scatter about the curves. For each arm, an ellipse
shows the 30% region of a normal approximation to the joint posterior of the population's bioassay mortality and
the arm's expected hut mortality, including all site, trial and arm effects. A solid line joins the arm's sample
values (the observed proportion dead, at the pooled proportion dead in the population's own bioassays) to the
ellipse centre; it reflects sampling variation, overdispersion and the estimation of bioassay mortality. A dashed
line joins the ellipse centre to the typical-trial mortality at that population's bioassay mortality, averaged over
its posterior; it reflects the trial's own effects.

The behaviour figures show what the model implies, without data: the proportion of mosquitoes entering a hut that a
net kills by 72 h, excluding background mortality, against bioassay mortality for new nets and against net age at
50% bioassay mortality. Below each, the posterior mean killing hazards are stacked by active ingredient: pyrethroid
at the level of a pyrethroid-only net, the extra pyrethroid in PBO nets, the PBO term (a share of the pyrethroid
killing lost to resistance, estimated separately for West and Central Africa and for East Africa), and chlorfenapyr,
which does not depend on resistance. Each hazard halves over its own estimated half-life as nets age; the proportion
killed is one minus the exponential of minus the total hazard.

To compare with Churcher et al. (2024), we show the ratio of 72 h killing by new dual-AI nets to that by new
pyrethroid-only nets, excluding background mortality, against bioassay mortality, with their relationships at their
posterior medians.

The captions and methods text above are now kept in ~/Dropbox/github/ir_cube_epi_impact/doc/supp_hut_model_figures.md (central supp drafts); edit them there.

## For the data_v7 k-form runs (Nick, 3 Dec)
- Spline start: c_1 ~ N(log 0.1, 1.5²) = N(−2.30, 1.5²), justified a priori (pyrethroid hazard 0.1 at k = 0, about 10%
  killed by 72 h against a fully resistant population), not taken from another fit. (The share_v1 f3a_spl prior mean,
  −2.297, was computed from the F3a log-hazard fit; numerically the same, the justification changes.)
- The k-form marginal likelihoods (spline, power, linear, Churcher fixed) must EXCLUDE the PBO arms (drop_pbo, as in
  the joint_v5 k-form evidence). The share_v1 stepping stones tempered all hut arms, PBO included, so their log MLs
  are not the k-form comparison.
- kform_panels_mock.png (plot_kform_panels.R): ratio-row points now carry a vertical 95% Monte Carlo interval
  (independent Jeffreys Beta draws of the dual-AI and pooled pyrethroid-only proportions, 10^4); 16 of 44 are cut by
  the 0–6 y limit (2 points lie above 6).
