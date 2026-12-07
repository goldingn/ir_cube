# Development of the hut-trial model, 30 Nov to 7 Dec 2026

A count of the models fitted while developing the hut-trial model for issue #75 (PR #76), and a summary of the
development from the replication of Churcher et al. (2024) and Nash et al. (2021) to the final model. Times are AWST.

The decision log behind it is in this folder's `PLAN.md` and `NOTES.md` files (`joint_v4/PLAN.md`, `joint_v5/PLAN.md`,
`share_v1/NOTES.md`, `feeding/NOTES.md`). Fits, logs and stepping-stone results are in
`~/ir_cube_checks/2026-11-30_epi_impact/dual_ai/`. The command and agent lists extracted from the conversation logs, and
the script that extracted them, are in `~/ir_cube_checks/2026-11-30_epi_impact/development_log/`.

## Method

Counts come from the fit files on disk (`~/ir_cube_checks/2026-11-30_epi_impact/`, its `jobs/` folders, session scratch
space and `~/ir_cube_checks/hut_model_final`), run logs and queue files, and the plan and notes files, checked against
the conversation logs for launches, kills and RunPod pods. Most of this work was not tracked in git until 4-6 Dec (only
13 commits touch a `.stan` file), so git alone cannot give it. Some fits were overwritten under the same name and a few
scratch runs left only a log, so totals are estimates where marked "about".

## Counts

| What | Number | Certainty |
|---|---|---|
| Replications and refits of published models (Churcher 2024, Nash 2021, Churcher's dual-AI curve), 30 Nov | about 71 fits, about 47 distinct | high; 24 are centred and non-centred reruns, later superseded |
| Our hut model, full-data Stan fits, 30 Nov to 6 Dec | about 165 launched, about 160 completed | medium-high: 2 or 3 killed; the 1 Dec scratch and first-queue runs estimated |
| Our hut model, distinct variants | about 140 (130 to 150) | medium: depends on whether parameterisation-only and prior-only reruns count |
| Marginal-likelihood runs | 54 bridge-sampling runs (30 Nov evening, each a full refit) and about 92 stepping-stone runs (30 Nov to 6 Dec) | high; the stopped 1 Dec queue adds about 5 |
| Leave-one-site-out folds | 360 fold fits and 18 matching full-data fits, all of the bioassay-only nearby-bioassay model (18 variants x 21 fits, 2-3 Dec) | high, from the files |
| Hut-model refits for leave-one-out checks | none: the 6 Dec checks used PSIS from one fit, with numerical integration where Pareto k > 0.7 | high |
| greta fits | about 27 (11 on 2 Dec, about 16 on 6-7 Dec), 4 greta stepping-stone runs and 1 failed; about 9 Stan reference reruns for the comparison | high; the greta round started 07:23 on 7 Dec is not counted |
| RunPod against the box | RunPod: about 28 full-data hut fits, about 21 stepping-stone runs, 315 bioassay-only fits and 9 greta fits, on about 39 pods. The box: about 135 hut fits, about 70 stepping-stone runs, all 54 bridge runs and about 18 greta fits | medium |

## Development

- **30 Nov 10:19-13:26, replication.** Nash et al.'s forms (log-logistic, logistic) with binomial or beta-binomial
  counts on Churcher et al.'s 51 rows and Nash et al.'s 77 rows; Nash 2021 fits; Churcher 2024 code rerun.
  - Churcher et al.'s code reproduces their saved fit (0.54, 0.70), not the parameters printed in the paper (0.27, 0.86).
  - Nash 2021 cannot be reproduced from the public rows.
  - The data barely separate the two forms (log Bayes factor 0.15 to 1.2). The log-logistic was dropped on 1 Dec: it
    forces hut mortality to 0 at bioassay mortality 0.
- **30 Nov 15:35-20:30, dual-AI curve refits, then `joint`.** Churcher et al.'s bioassay-hut model joined with 26
  dual-AI trials; scenarios B-F, each in two forms; 54 bridge-sampling runs. The scenarios could not be told apart.
- **30 Nov 21:00 to 1 Dec 03:00, `joint_v2`.** Extended trial data; a sensitivity fit without 24 h data. Bridge sampling
  was replaced by stepping stones, being unreliable at about 330 parameters.
- **1 Dec morning, `joint_v3`.** Beta-binomial counts (the binomial was an error), PBO nets added, per-trial resistance
  with a year trend.
- **1 Dec 13:00 to 2 Dec 01:30, `joint_v4`, the additive hazard model.** Background plus insecticide hazards times
  exposure, and half-lives per ingredient (net ageing).
  - Kept: the share of deaths within 24 h as H/(H + κ), which beat a proportional holding factor.
  - Tested, not adopted: a constant late-death hazard; quadratic and free-power k shapes; a concave power (log Bayes
    factor −2.2).
  - Trims adopted: an arm effect for dual-AI arms only; no pyrethroid-specific deviation.
  - The scenario evidence was within about 1.3 log units, so model weights followed the prior. Churcher et al.'s fixed
    chain scored about −8.
- **2 Dec 13:00-17:50, `joint_v5`, hazards per chemical.** Pyrethroid hazard η0 + η1 k; PBO share φ split by region
  (kept, P(East > West) 0.98).
  - ℓD estimated: it returned its prior, so it was fixed at 1 and dropped on 4 Dec.
  - k forms tried: a mixture, equal resistance, probit (dropped), and a log hazard in probit(k), which gained 8 log units
    and was kept as a sensitivity.
  - Refitted on data version 6.
- **2 Dec, nearby bioassays (finding the susceptible populations).**
  - Stage 1 (bioassay-only, leave-one-site-out) chose 25 km and ±3 years (elpd +14).
  - Stage 2: removing the site term mattered more than the nearby data, which narrowed k by about 15%.
  - 3 Dec: a linear trend kept over a monotone one.
- **2 Dec 20:00 to 3 Dec 08:00, the 24 h share (`share_v1`).** Constant shares lost 6-10 nats. The share conditional on
  a trial effect (F3a) was adopted; its gain came from the trial effect. The monotone spline k form was kept (it beat the
  power form by 1.2).
- **3 Dec, product effects.** The deltamethrin term was dropped (δ 0.16, worse marginal likelihood); a product random
  effect (`splP`) was kept instead.
- **4 Dec, structure.**
  - Exact 24 h marginal: stopped, 8.7 times slower.
  - Dirichlet-multinomial counts: kept, as more internally consistent.
  - A pyrethroid fixed effect: about 0, not kept.
  - An era shift for trials before 2015: kept; it cleared the between-trial misfit.
  - The product effect on the whole net hazard: kept.
  - A sampler reparameterisation of the same model adopted; refits on data version 7 gave `f3a_splPDENL_v7`.
  - k-form stepping stones run. The power form was dropped (only a proxy for Churcher et al.'s curve) and replaced by
    Churcher et al.'s exact curves, fixed and refitted.
  - Overall net decay: exploratory, no change.
- **5-6 Dec, feeding and entering (deterrence), 21 fits.**
  - Exiting dropped: it means different things in different hut types.
  - Kept: the feeding hazard form and entry random effects; the power link (`feedpw2`); Ifakara huts merged with East
    African huts (`feedpw3`).
  - Tested, not kept: Student-t random effects (no gain); no-net arms; a deterrence power (made mortality worse); a
    regional resistance effect alone (worse).
  - Resistance by outcome and region (`feedpw3ro`) kept; it and the no-power fit `feedro` turned out to be two ends of
    one ridge.
  - 6 Dec: separate powers on the pyrethroid and chlorfenapyr terms (`feedpow4`); then no dual-AI arm effect
    (`feedpow4nx`); then an *An. funestus* term (`feedsp`); then the final model `feedfin` (19:05), which adds two
    anonymous sites placed in the East region, additive resistance scaling, an East PBO deviation and wider half-life
    priors. All 51 primary checks pass.
- **Checks.** 1 Dec: a min-p calibration test. 4 Dec: views of all residuals with Kolmogorov-Smirnov tests and
  familywise thresholds. 6 Dec: the check panel of 51 primary tests and leave-one-out PITs (no refits).
- **6 Dec 19:43-23:05, the final k-form comparison** (log marginal likelihood): spline −1445.9, linear −1450.6, Nash
  logistic −1462.0, Churcher refitted −1465.6, Churcher fixed −1468.4.
- **6-7 Dec, the clean branch and the greta port.** The clean `hut_model.stan` reproduces `feedfin`; the greta port
  matches Stan exactly and was tuned.

## Inheritance

Fit counts per branch are the estimates above. SS: stepping-stone runs.

```
Churcher 2024 A1 log-logistic / Nash 2021 forms (30 Nov; ~71 fits)
 └ dual_ai.stan, scenarios.stan: Churcher dual-AI refits (30 Nov; 5)
    └ joint (30 Nov; 10 fits + 54 bridge)
       └ joint_v2 (30 Nov-1 Dec; 20 + 18 SS)
          └ joint_v3: beta-binomial, PBO (1 Dec; 8 + 9 SS)
             └ joint_v4: hazard model (1-2 Dec; ~33 + ~22 SS)
                ├ joint_v4_greta (2 Dec; 11 greta)
                ├ joint_v4_nearby (2 Dec; 5 + 3 SS)
                └ joint_v5: hazards per chemical (2 Dec; 11 + 5 SS)
                   ├ joint_v5_nearby (2 Dec; 3 + ~5 SS)
                   └ nearby_v2/stage2 joint_nb (2 Dec; 3)
                      [nearby_v2 / nearby_smooth bioassay-only side branch: 378]
                      └ share_v1/joint_share, S0-S4 (2 Dec; 11 + 9 SS)
                         └ share_v1/joint_cond: F models -> f3a_spl (2-3 Dec; 8 + 8 SS)
                            └ splD / splT / splP (3 Dec; 3 + 3 SS)
                               └ splPD..splPDENL_v7, sampler, k forms, net decay (4 Dec; ~24 + 6 SS)
                                  └ feeding: feed -> feedpw3 -> feedpw3ro -> feedpow4nx -> feedsp -> feedfin (5-6 Dec; 21)
                                     ├ k-form fits + Nash logistic (6 Dec; 5 + 5 SS)
                                     └ clean hut_model.stan (6-7 Dec) -> greta (6-7 Dec; ~16 greta + 4 SS)
```
