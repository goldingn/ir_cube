# Adversarial review: is Fig. 5's second design biased against dual-AI nets? (4 Dec 2026)

Read-only review by Claude. Nothing in the pipeline was changed. The scratch scripts and outputs are in this folder:

- `engine.R`: emulator, then curves, then k* and panel C classes, using the code of curves_v2.R and fig_ento_epi_impact.R. It reproduces the saved curves exactly (max |diff| 0) and Fig. 5's printed classes (7.4 / 20.0 / 72.5 / 0 / 0 over draws; 18.5 / 20.1 / 61.4 / 0 / 0 on mean curves).
- `decay_variant.R`: decay.R (DECAY_FIT=net, Tan retention) for the pyrethroid-only and dual-AI nets, with switches. Run with no switches, it reproduces net_draws_f3a_splPDENL_v7.csv exactly.
- `panelC_cells.rds`: extracted from Fig. 5's draws cache.
- Results: `scenarios_1.csv` to `scenarios_4.csv`, `rn_check.csv`, `rct_check.csv`, `concavity.R`.

## Bottom line

"Dual-AI is the better buy nowhere" does not survive plausible alternatives. Each of the following moves k* from about 0.2–0.37 to about 0.5–0.9:

- a defensible change to the decay set-up;
- the background-mortality convention;
- the cost rule.

Several of them send panel C back to majority dual-AI. Three decay changes each give dual-AI at ≥90% probability over 76–86% of the population at risk:

- the MINT convention of giving dual-AI nets the pyrethroid-only gamman;
- MINT's 2.64 y half-life for pyrethroid-only nets;
- both nets at 2.64 y.

The whole swing from the first design (63% dual ≥90) to the second (0%) comes from the per-net decay inputs. It is not caused by the retention curve or the hut model's levels.

The baseline also fails an external check against the trials. At RCT-like resistance it predicts that IG2 gives 6–20% fewer clinical cases than pyrethroid-only nets. The Benin and Tanzania cluster RCTs found reductions of about 45% over 2 years.

## Scenario results (all from the saved emulator; no new simulations)

| Scenario | k* mean curves | pyr ≥90 | pyr ≥75 | uncertain | dual ≥75 | dual ≥90 | dual ≥90 (mean curves) |
|---|---|---|---|---|---|---|---|
| Baseline (Fig. 5) | 23/32/36/35/33/32/23 | 7.4 | 20.0 | 72.5 | 0.0 | 0.0 | 0.0 |
| (a) dual gamman = pyr gamman (MINT's pyrrole convention) | 62/72/81/85/87/90/91 | 0.4 | 0.8 | 5.8 | 8.0 | 85.0 | 90.3 |
| (a2) both nets H = 2.64 y (first design's decay), Tan retention | 69/77/84/87/89/91/92 | 0.2 | 0.7 | 5.1 | 7.4 | 86.6 | 91.9 |
| (a3) dual half-life ×2 | 57/66/74/78/80/83/84 | 0.7 | 1.2 | 13.5 | 21.8 | 62.8 | 80.0 |
| (a5) pyr H = 2.64 y only, dual its own fit | 63/74/87/95/none×3 | 0.2 | 0.6 | 4.7 | 18.8 | 75.6 | 93.6 |
| (e) T_pyr = 2.64 y in hut model, both nets refitted | 52/59/63/65/66/67/66 | 1.6 | 3.5 | 39.3 | 46.2 | 9.4 | 49.4 |
| (e2) T_pyr = 2 y (prior median), refitted | 61/67/73/75/77/78/79 | 0.6 | 1.4 | 19.5 | 26.9 | 51.6 | 72.4 |
| (e) + (a) | 68/76/84/87/89/90/92 | 0.2 | 0.7 | 5.3 | 7.6 | 86.2 | 91.7 |
| (f) Abbott-corrected m into the chain (both nets) | 60/64/66/66/66/67/65 | 1.4 | 3.4 | 36.6 | 34.0 | 24.6 | 50.4 |
| (e) + (f) | 69/74/78/80/81/81/81 | 0.3 | 1.3 | 12.8 | 19.8 | 65.9 | 79.6 |
| (c) dual-AI m0 with PermaNet Dual's nu | 40/48/53/53/54/54/52 | 1.9 | 6.5 | 91.4 | 0.2 | 0.0 | 0.0 |
| (d) era-1 exposure (hazards × exp(mu_x)) | 3/10/28/33/36/38/40 | 14.7 | 17.8 | 62.4 | 5.1 | 0.0 | 4.4 |
| (g) m averaged over exposure random effects | 15/27/34/35/35/36/32 | 9.6 | 20.0 | 70.4 | 0.0 | 0.0 | 0.0 |
| (r) v1 emulator (exponential retention, mean 5 y), both H 2.64 y | 62/73/82/86/89/91/93 | 0.4 | 0.8 | 5.3 | 7.4 | 86.1 | 91.3 |
| Baseline curves, PfPR bands read at about 0.6 × 2000 | 23/32/36/35/33/32/23 | 8.1 | 18.4 | 73.6 | 0.0 | 0.0 | 0.0 |
| Baseline, e* = 0.80 | 4/8/11/10/9/9/4 | 16.4 | 29.9 | 53.7 | 0.0 | 0.0 | 0.0 |
| Baseline, e* = 0.855 (use-concavity adjusted) | 43/48/50/49/48/48/43 | 3.8 | 10.2 | 85.9 | 0.1 | 0.0 | 0.0 |
| Baseline, e* = 0.90 | 63/67/68/67/66/66/63 | 0.4 | 2.9 | 59.7 | 36.8 | 0.2 | 38.4 |
| (e), e* = 0.855 | 61/67/71/73/74/75/74 | 0.7 | 1.5 | 26.8 | 32.4 | 38.7 | 64.2 |

How to read the table:

- k* mean curves: break-even bioassay mortality (%) at PfPR2-10 5/10/20/30/40/50/60%, on the strata- and draw-averaged curves. "none" means dual-AI is better at every k.
- pyr ≥90 … dual ≥90: % of the 2025 population at risk within the limits of transmission, in each panel C class, using Fig. 5's version (the probability averaged over draws × strata).
- dual ≥90 (mean curves): the same class on posterior-mean curves, the version whose numbers appear in the brief (39% pyr, 61% uncertain).
- e* = 0.829 unless stated. Population-weighted posterior-mean k in 2025: median 0.41, IQR 0.27–0.57.

## Issues, ranked by potential swing

### 1. One gamman decays the whole dual-AI net, repelling and barrier included, at the chlorfenapyr rate (structural; high confidence it biases against dual-AI)

Where:

- `mint_sim/sim_malariasimulation.R:53-61`: one `gamman` per net.
- malariasimulation decays rn from rn0 to rnm = 0.24 and dn to 0 with it.
- `net_age/decay/decay.R:129-131` fits gamman to dn alone.

Why it biases against dual-AI:

- In the hut model, an ageing dual-AI net tends to a pyrethroid-only net, because its pyrethroid term and the net itself persist.
- In the sim, its dn and rn both decay with the dual-AI fit (half-life 1.5–1.8 y at k ≤ 0.5). As a result the share of attempting mosquitoes that feed through it (sn) rises fast, towards 0.76.
- The pyrethroid-only net decays with a 6–7 y half-life, so it keeps its protection.

Evidence (`rn_check.csv`; retention-weighted means over 0–3 y, posterior medians). sn is the probability that an attempting mosquito feeds, 1 − dn − rn.

| k | net | sn, chain along hut-model m(t) | sn, as simulated |
|---|---|---|---|
| 0 | pyrethroid-only | 0.145 | 0.206 |
| 0 | dual-AI | 0.060 | 0.288 |
| 0.4 | pyrethroid-only | 0.114 | 0.171 |
| 0.4 | dual-AI | 0.050 | 0.258 |
| 1 | pyrethroid-only | 0.026 | 0.070 |
| 1 | dual-AI | 0.015 | 0.126 |

So the hut model plus Churcher's chain says an average-age dual-AI net lets through less than half as many feeding mosquitoes as a pyrethroid-only net. The sim has it letting through 50% more, at every k. decay/NOTES.md already flags the rn error ("max |error| 0.08-0.38, largest for dual-AI"), but it was not carried into the conclusions.

Effect: one gamman cannot match both dn and sn, so the two choices bracket the truth.

- Matching dn (baseline) gives 0% dual ≥90.
- Keeping protection, (a) dual gamman = pyr gamman, gives 85% dual ≥90. This is MINT's own convention for pyrrole nets: Churcher's advice, and the pyrrole table copies the pyrethroid-only half-lives.
- (a3), a dual-AI half-life only twice the fitted one, already gives 63%.

Fix options:

- Run malariasimulation with the dual-AI net as two overlapping nets? This is not possible as released.
- Patch bednet decay so rn and dn decay separately.
- At minimum, report (a) and the baseline as bounds.
- Or choose gamman to match a protection-weighted quantity, such as cases averted in a two-net test sim, not dn alone.

### 2. T_pyr is barely identified, and its long posterior (6.4 y) makes pyrethroid-only nets keep their killing (assumption; high confidence of bias)

Where: hut-model T_half[1], posterior median 6.43 y (95% interval 2.92–23.5); prior LogNormal(log 2, 1), median 2 y. It is used in decay.R:91 for both nets.

Data: all 13 field-aged pyrethroid-only arms are Interceptor at strongly resistant sites (Cove, Welamosa, Tengrela, Tiefora, ZaKpota; 2019–2023). There, the pyrethroid kills hardly more than background (new 0.10–0.27, aged 0.11–0.22 72 h mortality). The aged Welamosa arms are higher than the new ones. Nothing informs the pyrethroid decay at the high k where it matters.

The doc says each half-life also absorbs common physical decline: damage, soiling, contact. At these sites that decline can show up only in the chlorfenapyr and PBO terms, so T_chl takes on physical decline that T_pyr escapes. This asymmetry works against dual-AI.

The fitted dn half-lives used are 6.3–10.2 y (pyr) against 1.5–4.2 y (dual), against MINT's 2.64 y for every net in the first design.

Effect:

- (a5), pyr at 2.64 y only: 76% dual ≥90.
- (e), T_pyr = 2.64 y in the hut model with both nets refitted (dual-AI then 1.4–2.9 y): 46% dual ≥75 and 9% dual ≥90 over draws; 49% dual ≥90 on mean curves; k* 52–67.
- (e2), T_pyr = 2 y: 52% dual ≥90.

Fix:

- Use an informative prior for T_pyr from field-aged pyrethroid-only nets at susceptible sites, or from bioefficacy and insecticide-content durability data (MINT's 2.64 y).
- Or share a common physical-decline half-life across chemicals.
- Report sensitivity to T_pyr.

### 3. External check: the model's IG2 advantage is far below the RCTs' (evidence that 1–2 matter; high confidence)

`rct_check.csv` gives the model ratio of clinical cases, dual-AI to pyrethroid-only (all ages, 3 y after one campaign, 60% use):

| Version | k | PfPR 20% | PfPR 40% | PfPR 60% |
|---|---|---|---|---|
| Baseline | 0.1–0.3 | 0.80 | 0.88 | 0.93 |
| (a) | 0.1–0.3 | 0.54 | 0.67 | 0.78 |
| (e) | 0.1–0.3 | 0.75 | 0.84 | 0.90 |

For comparison, the IG2 RCTs (Benin, Accrombessi et al. 2023; Tanzania, Mosha et al. 2022) reported about 44–46% fewer malaria cases or infections in children over 2 years, both at highly resistant sites. The endpoints differ: child incidence or prevalence over 2 years, against all-age cases over 3 years. Even so, a 6–20% predicted reduction against an observed ~45% is a large gap.

Fix: validate the dual-AI parameterisation against the RCT arms (MINT-style), and present that check before drawing conclusions.

### 4. Background (control) mortality kept inside dn0 (debatable convention; medium-high confidence of bias)

Where: decay.R `m0` includes 1 − exp(−e^α), median 0.079, and dn0 = net_params(m0). The gamman fit removes the background (decay.R:120, 129), but dn0 keeps it, and the sim already has background mortality in mum.

Why it biases against dual-AI: at low k the background is about half of the pyrethroid-only net's "killing" (m0 0.147, of which 0.079 is background). Including it raises e(0) from 0.46 to 0.57. In the sim, an untreated net would get dn0 = 0.05.

Effect: (f), Abbott-corrected m in the chain, gives k* 60–67, 34% dual ≥75 and 25% dual ≥90. Combined with (e), it gives 66% dual ≥90.

This is MINT's convention, which keeps the chain consistent with Churcher's calibration. Still, it is inconsistent with the net-attributable decay fit chosen here. Report both.

### 5. The linear budget rule overstates what the extra pyrethroid-only nets buy (assumption; medium)

Where: net_effectiveness.R:18-20, where effective coverage is taken as proportional to nets bought.

Evidence (`concavity.R`, MINT tables): buying 1/e* = 1.206 times as many nets (60% to 72.3% use) raises the cases averted by pyrethroid-only nets only 1.15–1.18 times for k ≥ 0.2. The concave relationship is equivalent to e* ≈ 0.855. Under MINT's own curves this change moves k* at 5% and 10% PfPR from 45% and 79% to "none".

Effect on the second design: k* 42–51 (from 23–36) and 86% uncertain. Together with (e), it gives 39% dual ≥90.

Fix: compare cases averted at budget-matched use, which needs use as a design input, or adjust e* for the slope of cases averted against use.

### 6. Cost inputs for e* (medium; direction partly against dual-AI)

Where: net_effectiveness.R:31-61; data/raw/costs/net_costs.csv.

- Scates et al.'s implied net cost (USD 3.14 per net in 2016) contains the tradable costs: net, international freight, insurance, procurement fees. The break-even, though, uses 2026 FOB prices with D, and D excludes those costs.
  - Adding about USD 0.30–0.50 of freight and fees per net to both nets gives e* ≈ 0.84–0.85.
  - If the fees are proportional to price, e* is about 0.82.
- D comes from two 2015 urban and peri-urban Malian campaigns, through a two-site PPP identity (implied k = 2.500 exactly: a single conversion factor, so the identity holds by construction).
  - Delivery to remote or conflict settings costs more, which raises e*.
  - Continuous or routine channels may cost less, which lowers e*.
- e* is the single most leveraged number:
  - 0.80 gives 46% pyr ≥75;
  - 0.87 gives 3% dual ≥75;
  - 0.90 gives 37% dual ≥75;
  - 0.95 gives 25% dual ≥90.
- The break-even formula is correct in both directions: a higher D raises e* towards 1, which favours dual-AI.

Fix: show panel C at an e* range (for example 0.80–0.90), and include freight in both prices.

### 7. Knife-edge margin smaller than unmodelled uncertainty (high confidence that "0% dual" overstates certainty)

At the population-median k (0.4), e − e*·e_d ≈ 0.014. That is about 0.01 in absolute share of cases averted, comparable to the emulator's held-out RMSE of 0.007 (emulator_validation.csv). e_d(1) is only 1.02.

Neither emulator error nor simulation noise enters panel C's probabilities, so the classes describe hut-model and k uncertainty only.

Also, the brief's figures (39% pyr, 61% uncertain) are the mean-curve version. Fig. 5's panel C uses the draws version (`model_c`, fig_ento_epi_impact.R:1238-1240), which gives 27.4% pyr and 72.5% uncertain.

### 8. Dual-AI product mix (low-medium)

Survey weights (2017–2022) give IG2 100% of dual-AI nets. Recent procurement includes PermaNet Dual (exp(nu) 1.02 against IG2's 0.94; m0 at k = 0.5 rises from 0.571 to 0.621).

Effect: (c) gives k* 39–54 and 91% uncertain (13.5% dual ≥75 on mean curves). Use 2024–26 procurement shares.

### 9. Churcher's chain gives a zero-kill net rn0 ≈ 0.75 (inherited from MINT; unquantified)

net_params(0) gives sn0 = 0.25. A net that kills nothing therefore keeps most of a susceptible net's effect: e(0) = 0.51–0.67 here, against MINT's 0.15–0.27. This shrinks the value of killing, which is the dual-AI net's whole advantage.

It was the same in the first design, so it does not explain the change between designs, but it weakens the dual-AI case throughout. Issue 1 compounds it.

## Clear bugs found

- **None that change panel C.** Checks that passed:
  - Units: gamman = 365 H / ln 2 days throughout design_v2.R, decay.R, emulator_v2.R and curves_v2.R.
  - Column mapping: pyr and dual columns map correctly (make_net_draws.R:30-35, curves_v2.R:62-66, 104-114).
  - The reference is the pyrethroid-only net at k = 1 within each draw, stratum and level.
  - Prevalence matching is correct.
  - Panel C's interval shares are correct (above_share).
  - break_even_susceptibility is correct.
  - The engine reproduces every saved number.
- **Minor bug, printed text only.** For `sim_malariasimulation_v2_draws`, panel A's printout gives PBO and dual-AI effectiveness 1, because `own_curves` is FALSE: the draws curve_points lack pbo_east, pbo_west and dual (fig_ento_epi_impact.R:528-529, 671-682). It prints 2024 PBO 10.8 and dual-AI 5.1, against 7.4 and 3.8 under `_v2`. The figure's A uses `_v2`, so the plot is unaffected; the text numbers are not.
- **Clamping is not a source of bias.** 5% of pyrethroid-only half-life values above 25 y are clamped (curves_v2.R:72-74), and 0.1–0.2% of m0 values above 0.95. Clamping can only shorten those half-lives, which marginally favours dual-AI.

## Checked and found NOT to bias against dual-AI (or negligible)

- **Retention (Tan's 1.78 y against MINT's exponential with mean 5 y).** At a common H = 2.64 y: 86.1% (v1 emulator, exponential) against 86.6% (v2, Tan) dual ≥90. Faster loss very slightly favours dual-AI, since it cuts short the period in which its faster decay matters. With Tan, S(3) = 0.12, so the 3-y window covers almost all of a net's life; the window and the single campaign are not material.
- **Hut-model level shift between designs.** (a2), with the v2 hut model and v1's decay, gives 87% dual ≥90, more than v1's 63%. The change between designs is therefore entirely the per-net decay.
- **Era 0 against era 1.** Mixed: k* falls at low PfPR and rises at high PfPR; panel C has 5% dual ≥75 but also more pyrethroid-only area. Era 0 is defensible and not systematically against dual-AI.
- **Exposure random effects (typical against average trial).** (g) changes little.
- **PfPR bands from 2000 against current transmission.** k* is flat across prevalence here, so negligible. It mattered under MINT's curves.
- **Weighting the decay fit by retention.** The h = 1.58 and h = 1.78 runs agree within 0.02 y (NOTES.md).
- **Equal strata weights, prevalence matching and emulator extrapolation.** Nothing material found.

## Assumptions that favour dual-AI

- **ell_D = 1.** IG2 carries half the alpha-cypermethrin of Interceptor, so a fitted ell_D below 1 would lower IG2. PermaNet Dual goes the other way.
- **No chlorfenapyr resistance or tolerance.** Its hazard is independent of k and the same everywhere.
- **Fixed price premium.** The premium is fixed at the 2026 reference prices. Nothing models its trend, but future falls would favour dual-AI.
- **Clamping** pyrethroid-only half-lives above 25 y.
- **Survivor bias in field-aged hut arms.** Nets still held tend to be the better-kept ones, so both decays are slowed; T_chl is affected most, because it is the identified one.
- **72 h mortality with held mosquitoes.** If chlorfenapyr's activation is temperature-limited, field killing could be lower. This could cut either way.

## Recommended sensitivities before any "dual-AI nowhere" statement

1. Decay brackets: dual gamman as fitted, and dual gamman = pyr gamman (MINT's convention). Ideally, a sim with separate rn and dn decay.
2. T_pyr fixed at 2.64 y, or given an informative prior, then refit.
3. Abbott-corrected dn0 against raw dn0.
4. An e* range of 0.80–0.90, plus the use-concavity adjustment (≈0.855) and freight.
5. Validation of the dual-AI against pyrethroid-only case ratio against the Benin and Tanzania RCTs.
6. Product mix from current procurement.

Sources for the RCT figures: [LSHTM, Benin trial](https://www.lshtm.ac.uk/newsevents/news/2023/new-insecticide-treated-bed-nets-nearly-halves-malaria-children-benin); [News-Medical, Tanzania trial](https://www.news-medical.net/news/20220329/Trial-shows-effectiveness-of-new-classes-of-dual-active-ingredient-insecticidal-nets-against-malaria.aspx); papers: Lancet 2023, doi 10.1016/S0140-6736(22)02319-4 (Benin), and Mosha et al., Lancet 2022 (Tanzania).
