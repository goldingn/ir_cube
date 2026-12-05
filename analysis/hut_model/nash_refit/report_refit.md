## Refitting Nash 2021: binomial vs beta-binomial bioassays (all fits run 10:30–11:45 AWST, 30 Nov)

**Main finding:** the beta-binomial changes the fitted curve only a little. In Nash's model the latent bioassay values hardly depend on the bioassay counts, under either measurement model. The location effect on bioassay survival (σ_b 2.1–2.8 logits) is confounded with the latent value:
- Rows observed below 20% bioassay mortality (mean 7.7%) get latent means of 42–45%.
- Rows observed above 95% (mean 99.6%) get latent means of 56–61%.
- So both ends of the curve, including (0,0), are extrapolated from latent values between about 20 and 80%.
- The beta-binomial moves the latent means by at most about 5 points per band.

**Main analysis, Churcher 51 rows.** Fitted EHT mortality (%) at each bioassay mortality, binomial → beta-binomial, median (95% CrI):

| Form | 0% | 5% | 10% | 20% | 40% | 60% | 80% | 100% |
|---|---|---|---|---|---|---|---|---|
| Logistic | 26 (13–47) → 21 (10–45) | 28 → 23 | 30 → 25 | 34 → 30 | 42 → 41 | 50 → 53 | 58 → 64 | 66 (44–83) → 75 (48–88) |
| Log-logistic | 0 → 0 (forced) | 20 (7–40) → 17 (4–42) | 27 → 24 | 35 → 33 | 44 → 43 | 49 → 49 | 52 → 54 | 55 (41–73) → 57 (41–76) |

- **Logistic:** the beta-binomial steepens the curve (slope b 1.74 → 2.49). The residual SD of hut survival about the curve falls from 0.47 to 0.27 (0.02–0.66) logits, so part of the hut scatter is now put down to bioassay error.
- **Log-logistic:** shape 0.55 (0.16–0.97) → 0.64 (0.15–1.21); scale 0.67 → 0.63. The drop toward (0,0) is slightly steeper; elsewhere nothing changes.
- All shifts are well inside the CrIs. Neither model pulls the curve toward 0 at bioassay mortality 0: the logistic intercept stays at 21–26% (lower bound 10–13%).

**Nash 77 rows (check):** same direction. Logistic at 0% goes 38 → 29 and at 100% 59 → 69. Log-logistic at 5% goes 32 → 27 and at 100% 53 → 55. These fits do not match Nash's published estimates, because Nash fitted 107 rows and only 77 are public.

**Sensitivity checks, all on the 51 rows:**
- **Data handling** (each bioassay and hut arm entered once, trial 34 dropped as the duplicate): the beta-binomial effect goes the same way and is larger. Logistic at 0% goes 25 → 15; log-logistic at 5% goes 12 → 6. The cleaning on its own lowers the log-logistic's low end (binomial at 5%: 20 → 12). The conclusion holds, so the figures keep Nash's handling.
- **Latent prior:** the beta-binomial does not make the latent values more prior-driven than the binomial, so your trigger was not met. I ran the check anyway with logit latent survival ~ N(0, 3) in place of U(0,1). The log-logistic at 5% rises to 25–26% under both models, so this prior moves the low end more than the measurement model does.
- **No location effect on bioassay survival:** this is my addition, not Nash's model, made because of the confounding. The latent values then follow the data: the beta-binomial pulls rows observed below 20% from 7.7% to 19% and rows above 95% from 99.6% to 94%. Binomial and beta-binomial curves are then nearly identical.
- **Possible explanation for the Churcher mismatch:** that no-location binomial log-logistic gives shape 0.27 (0.05–0.57), scale 0.74, and 33/42/52% at 5/20/100%. That is close to Churcher 2024's published 0.27/0.86 (32/40/51%), which Nash's structure does not reproduce. Their published fit may have left out the bioassay location effect; I can't confirm it.

**Convergence:** all 20 fits have 0 divergences, max Rhat ≤ 1.01, bulk ESS ≥ 596, tail ESS ≥ 415 and BFMI ≥ 0.68. Each ran 4 chains of 4000 iterations (2000 warm-up), and adapt_delta was raised to 0.95 or 0.99 where needed. One fit hit the maximum tree depth in 5420 of 8000 iterations; that costs efficiency only (ESS 1250).
- **Flag:** in Nash's code as written, the beta-binomial logistic fit had 220 divergences even at adapt_delta 0.99. Its residual-SD posterior runs down to 0, which creates a funnel. I rewrote the hut residual in the equivalent non-centred form, which removed them. The model is unchanged.

**Data choices and issues:**
- **ρ mapping:** pre-2000 rows with insecticide "pyrethroid" (results Nash assigned) take the net's insecticide. Cypermethrin uses α-cypermethrin's ρ and bifenthrin uses permethrin's. No pooled bioassays occur.
- **Imputed n = 50:** 11 of 51 rows and 21 of 77 rows.
- **Double entry:** the 51 rows hold 33 hut arms and 43 bioassays; the 77 rows hold 50 arms and 54 bioassays.
- **Site spelling:** Yaokoffikro is spelled two ways in Nash's file, so it counts as two locations in the 77-row fits. I kept it.

Everything is in `/home/nick/ir_cube_checks/2026-11-30_epi_impact/nash_refit/`:
- **Figures:** `outputs/fig_churcher51.png`, `outputs/fig_nash77.png`, plus `outputs/fig_churcher51_no_bioassay_location.png` and `outputs/fig_churcher51_prior_normal3.png`.
- **Tables:** `outputs/fit_summary.csv` (parameters and fitted values, median and 95% CrI), `outputs/convergence.csv`, `outputs/latent_bioassay.csv`, `outputs/latent_summary.csv`.
- **Scripts:** `bioassay_eht.stan`, `prepare_data.R`, `fit_models.R` then `summarise_fits.R`. `diagnose_funnel.R` with `diag1.log` and `diag2.log` records the divergence problem and its fix.
- **To delete:** the removal was blocked, so superseded fits are in `superseded/`.