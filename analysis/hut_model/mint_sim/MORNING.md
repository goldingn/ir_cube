# MINT-style simulations for Fig. 5: test run, 30 Nov – 1 Dec 2026

Written 30 Nov ~21:45 AWST. malariasimulation was still running then. Its
numbers go in `results/malariasimulation/SUMMARY.txt`, which the chained
post-processing rewrites:
- interim at 06:30 AWST, on the burn-ins done by then (about 30 of 40 per stratum);
- final when the design ends, ETA 08:30–09:15 AWST;
- again with the MINT comparison, ETA 10:00–10:40 AWST.

The SUMMARY.txt there now (21:38, "test") comes from 4 burn-ins per stratum.
It only checks that the chain runs end to end, which it did: emulator, 3 curve
sets, Fig. 5 render, summary, in 4 min. Its numbers mean nothing yet.

## What ran

1. **Pipeline** (this folder; settings and sources in `common.R`).
   - `design.R`: per stratum, 40 burn-ins, log EIR from a scrambled 1-D Sobol sequence; 9 branches each (no nets; 8 nets, hut mortality m stratified over 0–0.95).
   - `sim_malariasimple.R`, `sim_malariasimulation.R` + `run_malsim_group.R`: the two simulators.
   - `emulator.R`: per stratum, te(log EIR, m) on log(cases with nets / without), and s(log EIR) on logit prevalence.
   - `curves.R`: e(k), e* e_d(k) and k* per hut-mortality draw set.
   - `validate_mint.R`: runs at MINT's own net parameters against MINT's tables.
2. **malariasimple**: full design, 8 × 40 × 9 = 2880 runs, 9.6 min; validation runs, 312 runs.
3. **Fig. 5 test**: worktree `/home/nick/Dropbox/github/ir_cube_sim_curves`, branch `sim-curves`, 3 local commits (92123e8, 9667fa6, 4aeb742; not pushed). Rendered through the cache guard; the caches did not recompute.
4. **malariasimulation**: pilot, then the full design, launched 20:16 AWST.

## Hut mortality draw sets

`curves.R` reads draws from one file (columns draw, k, m_pyr, m_dual) and thins to 200, so a new set needs no new simulations.

- `bma_both_forms` (main; used for Fig. 5): `dual_ai/joint/draws_bma_both_forms.csv`, model average across both of Nash's forms.
- `bma_logistic`: `dual_ai/joint/draws_bma_logistic.csv`, logistic scenarios only.
- `F`: logistic general scenario, typical site (`results/draws_logistic_F.csv`, from `make_draws_F.R`; checked against joint.stan's m1_grid, m2_grid).

`figures/curves_<simulator>_draw_sets.png` overlays the three sets' medians and MINT's.

## Simplifications and choices

- **Prevalence.** MINT's levels are read as PfPR2-10, taken as the annual mean over the year before distribution: our PfPR2-10 maps are annual means, and MINT's nominal prevalence is close to the annual mean PfPR0-5 before distribution (`dual_ai/mint_rerun/mint_calibration_timing.csv`). Prevalence on the day before distribution is also recorded. For seasonal strata it is about 30% lower, because day 1 of the year falls in the low season. Using it moves k* up by 0.3–2.4 points (malariasimple, bma_both_forms; `results/malariasimple/k_star_pfpr_2_10_point.csv`; at 60% only the 4 perennial strata reach that level).
- **Strata.** MINT's high and low settings are weighted targets: Q0 0.94 or 0.61, phi_indoors 0.97 or 0.78. Each target is met by one common logit shift of the three species' malariasimulation defaults. phi_bednets keeps each species' default ratio to phi_indoors. MINT's per-species values are not public.
- **malariasimple** has one species: the abundance-weighted means of those per-species values (mum 0.127), and one drug at 41.6% treatment.
- **Nets.** dn0 and rn0 come from m by Churcher's chain at the Part 3 medians (`net_params()`). This reproduces MINT's (dn0, rn0) pairs exactly: m = 0.554 gives 0.3408, 0.6371.
  - One half-life for all nets: H = 2.64 years, gamman = 365 H / ln 2 = 1390 days (coordinator's correction 2). MINT v2 probably passed 365 H, so its nets decayed about 31% faster.
  - Retention: mean 5 years for all nets (the v2 guide implies about 4.3).
  - rnm 0.24; 60% use; one distribution; no prior nets or IRS.
- **m above 0.95 is set to 0.95**: the emulator is not extrapolated. This affects about 2% of the model averages' m_dual values at k = 1, and 0.3% of all F m_dual values.
- **k = 0** in the model-average files takes the value at k = 0.005, the first k in those files. For log-logistic draws, m_pyr tends to 0 as k tends to 0, so their e(0) is slightly overstated.
- **Strata averaged with equal weight**, as Fig. 5 does.
- **Fig. 5 panel C** averages its probability over 200 curve draws × 8 strata: each (draw, stratum) is a setting, `sim_<simulator>_draws`. Panels A and B use the per-stratum posterior-median curves.
- **malariasimulation 3.0.1 as released**, unmodified: 100,000 people, compartmental mosquitoes, AL 24.2% and SP-AQ 17.4%.
  - Burn-in: 6 years from equilibrium with `run_resumable_simulation`.
  - Branches resume from the saved state with `restore_random_state = TRUE`. The pilot confirmed this: a 9-year no-net run from the same seed gives the same cases as burn-in plus no-net branch (0.8458512 in both).
  - No problems found in malariasimulation.

## Known issues kept from Churcher's chain (to revisit)

- 72 h deaths, including mosquitoes that fed and then died, count as kills before biting (dn0).
- The Part 5 entry ratio drops P_control (a possible bug that makes deterrence too high; with P_control 0.75, dn0 would be about 30% higher).
- Control mortality is not subtracted.
- 24 h and 72 h mortality are mixed (72 h for pyrrole rows).

## Results: malariasimple

**Emulator, held-out error** (5-fold CV by burn-in, 320 burn-ins):

| measure | RMSE | max abs |
|---|---|---|
| y | 0.0018 | 0.018 |
| e | 0.00063 | 0.0082 |
| logit prevalence | 0.0011 | – |

- y: log(cases with nets / cases without), no units.
- e: cases averted at a branch's m relative to those at the burn-in's top m (branch 8, m 0.83–0.95), as a proportion.
- logit prevalence: logit of annual-mean PfPR2-10.
- RMSE: root mean square of held-out minus simulated, in the row's units.
- max abs: largest absolute held-out error, in the row's units.

**Break-even k*** (`results/malariasimple/k_star*.csv`; figures `figures/curves_malariasimple*.png`):

| PfPR | bma_both_forms | bma_logistic | F | MINT |
|---|---|---|---|---|
| 5 | 24 [4, 49] | 25 [2, 48] | 28 [2, 66] | 47 |
| 10 | 34 [12, 69] | 35 [13, 56] | 42 [14, 88] | 81 |
| 20 | 43 [21, 92] | 43 [21, 64] | 54 [24, none] | none |
| 30 | 46 [24, none] | 46 [23, 69] | 58 [28, none] | none |
| 40 | 49 [26, none] | 48 [25, 73] | 61 [30, none] | none |
| 50 | 51 [27, none] | 51 [27, 78] | 65 [33, none] | none |
| 60 | 53 [29, none] | 53 [29, 82] | 69 [36, none] | none |

- PfPR: prevalence level, %; PfPR2-10 for ours, PfPR0-5 for MINT.
- bma_both_forms, bma_logistic, F: k*, bioassay mortality in %, posterior median [95% interval].
- MINT: k* in %, from R/net_effectiveness.R.
- none: dual-AI nets are the better buy at every k. Draws with none: bma_both_forms 0–8%, bma_logistic 0–2%, F 0–15%, rising with prevalence.

**Why k* is lower than MINT's.** Under the model averages, m_dual ≈ m_pyr at k = 1 (bma_logistic medians 0.72 and 0.71; bma_both_forms 0.73 and 0.71), so e_d(k) is about 1 at every k and the break-even line is flat at about e* = 0.83. MINT's pyrethroid-pyrrole net kills far more than its pyrethroid-only net at k = 1 (dn0 0.54 vs 0.34), so its e_d(1) is 1.14–1.38 (PfPR 5–60%). Ours also falls less steeply as k falls: e(0) is about 0.55–0.71, against MINT's 0.15–0.27. The hut-mortality curves drive both differences, not the simulator (see the validation).

**Fig. 5 test, panel C classes** (`/home/nick/Dropbox/github/ir_cube_sim_curves/figures/epi_impact_sim_malariasimple.png`):

| curves | pyr ≥90 | pyr ≥75 | uncertain | dual ≥75 | dual ≥90 |
|---|---|---|---|---|---|
| malariasimple bma_both_forms, over draws (the figure) | 5.6 | 11.4 | 41.4 | 17.5 | 24.2 |
| malariasimple bma_both_forms, median curves | 12.0 | 10.4 | 31.4 | 15.9 | 30.4 |
| malariasimple bma_logistic, over draws (earlier render) | 9.3 | 10.7 | 37.7 | 17.1 | 25.2 |
| malariasimple F, over draws (earlier render) | 1.8 | 3.6 | 35.5 | 23.4 | 35.7 |
| MINT (current Fig. 5) | 0.3 | 0.4 | 2.6 | 1.1 | 95.6 |

- pyr ≥90 … dual ≥90: % of the population at risk in 2025 within the limits of transmission, in each class.
- Class thresholds: posterior probability that pyrethroid-only (pyr) or dual-AI (dual) nets are the better buy, ≥ 0.90 or ≥ 0.75; uncertain otherwise.
- "over draws": probability averaged over 200 curve draws × 8 strata. "median curves": the per-stratum posterior-median curves only.

**Simulator check against MINT**: malariasimple at MINT's own net parameters, 3 prevalence levels × 8 strata (`figures/validation_mint_malariasimple.png`).

| PfPR0-5 | k | ours pyr | MINT pyr | ours dual | MINT dual |
|---|---|---|---|---|---|
| 10 | 0 | 29 | 23 | 68 | 43 |
| 10 | 0.2 | 78 | 75 | 105 | 99 |
| 10 | 1 | 100 | 100 | 118 | 117 |
| 30 | 0 | 27 | 20 | 63 | 36 |
| 30 | 0.2 | 74 | 70 | 104 | 97 |
| 30 | 1 | 100 | 100 | 123 | 129 |
| 50 | 0 | 25 | 17 | 60 | 32 |
| 50 | 0.2 | 72 | 65 | 104 | 95 |
| 50 | 1 | 100 | 100 | 126 | 132 |

- PfPR0-5: MINT's nominal prevalence, %.
- k: bioassay mortality, proportion.
- ours/MINT pyr: e(k), cases averted by pyrethroid-only nets relative to those at k = 1, %, strata mean.
- ours/MINT dual: e_d(k), cases averted by pyrethroid-pyrrole nets relative to pyrethroid-only nets at k = 1, %, strata mean.

The relative curves agree within 0–9 points for k ≥ 0.2. They differ at k = 0, by 6–8 points for pyrethroid-only nets and 25–28 points for dual-AI nets. Validation runs pass gamman as 365 H, MINT's probable convention.

**Unresolved:** our cases without nets are 5.6, 2.4 and 1.4 times MINT's at PfPR0-5 10, 30 and 50%: 0.34 against 0.06 cases per person per year at 10%. The scoping benchmark gave malariasimulation's cases within 12% of malariasimple's, so this is not malariasimple alone. Not resolved tonight; the relative measures above do not depend on it.

## malariasimulation job

- **Launched** 20:16 AWST, 30 Nov, with `setsid nohup ./run_malariasimulation.sh > logs/malariasimulation.log`.
  - Launcher PID 146229; its process group holds the 8 workers.
  - The interim scheduler (`schedule_interim.sh`, PID 146483) runs the post-processing at 06:30 AWST on the burn-ins finished by then.
- **Pilot** (stratum 1, 2 burn-ins, 3 branches each; `results/malariasimulation_pilot/`; run before the gamman correction, so its net branches are for timing only).
  - Peak RSS per worker 0.33 GB.
  - Wall times with the machine loaded (Stan jobs alongside): burn-in 115–168 s; no-net branch 50–74 s; net branch 100–145 s.
- **Chain**, all automatic:
  1. Main design: 320 burn-ins, Sobol order, so any finished prefix is space-filling in every stratum.
  2. `postprocess_malariasimulation.sh final`: emulator; curves for all 3 draw sets and their comparison; Fig. 5 render (bma_both_forms) through the guard; `SUMMARY.txt`.
  3. Validation runs (24 burn-ins × 13 branches).
  4. `validate_mint.R`.
  5. Summary again.
- **ETA**: mean wall times so far are burn-in 130 s, no-net branch 69 s, net branch 111 s, so about 18 min per burn-in group, 40 rounds.
  - design done 08:30–09:15 AWST, 1 Dec;
  - post-processing done about 4 min later;
  - validation (3 rounds of about 26 min) done 10:00–10:40.
- **Progress:**
  - `ls results/malariasimulation/runs | grep -c '^s'` (of 2880);
  - `tail logs/malariasimulation.log`;
  - per burn-in logs in `logs/malariasimulation/`;
  - failures in `logs/malariasimulation/failures.txt`.
- **Stop:** `kill -- -146229` (whole process group).
- **Resume:** rerun the launch command from this folder. Finished branches are skipped. A burn-in with a saved state in `results/malariasimulation/state/` is not rerun.
- **Do not edit** `common.R`, `sim_malariasimulation.R`, `run_malsim_group.R` or `run_malariasimulation.sh` while the job runs. R and bash read scripts as they go, and the pilot crashed from exactly that.

## Figures

- `figures/emulator_validation.png` (malariasimple)
- `figures/curves_malariasimple.png` (bma_both_forms), `_bma_logistic.png`, `_F.png`, `_draw_sets.png`, `_pfpr_2_10_point.png`
- `figures/validation_mint_malariasimple.png`
- `/home/nick/Dropbox/github/ir_cube_sim_curves/figures/epi_impact_sim_malariasimple.png`
- From the chain:
  - `figures/emulator_validation_malariasimulation.png`
  - `figures/curves_malariasimulation*.png`
  - `figures/validation_mint_malariasimulation.png`
  - `.../ir_cube_sim_curves/figures/epi_impact_sim_malariasimulation.png`. It is not committed; the render also rewrites `epi_impact_sim_malariasimple.png` with the same content.
