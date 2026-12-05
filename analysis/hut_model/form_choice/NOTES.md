# How the Imperial group chose the log-logistic over the logistic bioassay-to-hut curve

Reading notes, 1 Dec 2026 (AWST). Published or open material only. No transmission or Stan models were run. Two light checks were done on published numbers and saved fits: `ss2022nc_table3_check.R` (log in `ss2022nc_table3_check.log`) and `nash77_loo.R`.

Notation: m is discriminating-dose bioassay mortality and h is 24-h hut mortality with an unwashed pyrethroid-only net, both as proportions. "Resistance" in the Imperial papers is bioassay survival, 1 − m.

The two curves as used in Sherrard-Smith et al. 2022 Nat Commun (Supplementary Methods eqs S1.1, S1.2, SI PDF p 2), written as hut mortality. Logistic:

$$
h = \frac{1}{1 + \exp[-(m - \beta_{2a})\,\beta_{1a}]}
$$

Log-logistic:

$$
h = \frac{1}{1 + (m/\beta_{1b})^{-\beta_{2b}}}
$$

All-hut medians (SI Table 2, PDF p 28): β1a = 3.57, β2a = 0.70; β1b = 0.77, β2b = 0.47. Churcher 2024 (MINT) uses a refit log-logistic with scale 0.86 and shape 0.27 (appendix 1 p 5).

## 1. Which paper made the comparison

The comparison through the transmission model is in **Sherrard-Smith E, Ngufor C, … Churcher TS. Inferring the epidemiological benefit of indoor vector control interventions against malaria from mosquito data. Nat Commun 2022; 13: 3862** (PMC9256631). Page numbers below are the article PDF (9 pages) and the Supplementary Information PDF (MOESM1, 32 pages). Supplementary Data 1 (MOESM3.xlsx) holds the inputs and per-survey predictions.

The other candidates do not compare the forms:
- **Sherrard-Smith 2022 Lancet Planet Health** adopts the log-logistic without comparison. Appendix 2 §1.1: "The relationship ... has been previously described by a log-logistic function in (1) as ... where α1² = 0.89 (0.27 – 2.23) and α2² = 0.47 (0.38 – 0.56)". Its own validation is two RCTs (Muleba and Uganda; main text PDF p 1, p 3).
- **Churcher 2024 Lancet Glob Health** adopts it and points to the Nat Commun paper. Appendix 1 p 18: "These parameter estimates have been validated against published RCTs27", where ref 27 is Sherrard-Smith 2022 Nat Commun.
- **Mosq-Net-Efficacy** (GitHub, commit 057ac81), `R code/READ ME.txt`: "A subsequent analysis finds that predictive performance of the transmission model is better with the log-logistic function / Sherrard-Smith et al. in press (Nat Communs 2022)". Commit c34d911 (15 Jun 2022) added a logistic fit script "in case of interest". The repo's `validation/` folder simulates three RCTs with the log-logistic only.
- **Churcher 2016 eLife** fits one form, a logistic in m. It makes no comparison.
- **Nash 2021** compares the forms directly on EHT data (section 6 below).

## 2. What Sherrard-Smith 2022 Nat Commun did

**Rationale.** Main text, Methods, "Modelling rationale", p 6: "There is considerable uncertainty in how the entomological efficacy of treated ITNs varies with the level of resistance in the local population. This is a key relationship ... yet it is highly uncertain, with a recent meta-analyses indicating that it is equally well explained by two different functional forms (the logistic or log-logistic functions)[19]. ... To rigorously differentiate between these options six different models are run for each trial arm (n = 37), varying both the relationship between discriminating-dose bioassay and EHT mosquito mortality (either the logistic or log-logistic function) and the data used in the EHT meta-analyses (all data, East or West African design huts). The ability of these models to recreate the observed results is statistically compared and the most accurate selected for the main analyses."

**Data.** 13 cluster RCTs of ITNs and/or IRS in Africa from a systematic review: 37 arms and 73 post-intervention prevalence surveys (main text p 2–3; SI Table 1, PDF pp 26–27). The 73 surveys include control arms and arms with no nets: 16 surveys are "none" arms (SI Fig S19 caption, PDF p 25). Trials and their bioassay inputs are listed in section 4.

**Model chain.** The six options are logistic or log-logistic × all, West or East hut data. For each option:
1. Nash's EHT fit gives h at the trial's bioassay value.
2. h feeds the Nash curves for deterrence (eq S1.4) and successful feeding (eq S1.5). For PBO nets h first goes through a further logistic link to PBO-net mortality (eq S1.3).
3. These give the IBM net parameters dN0, rN0 and the insecticide half-life (eq S1.9, a function of h). Per-arm values for all six options are in Supplementary Data S1.4 and S1.6.
4. The Griffin et al. individual-based model is run per arm. Inputs are species mix, bionomics, net use with fitted exponential decay, IRS product, historic coverage, drug coverage, and district-average seasonality (deliberately not the trial years' rainfall; main text p 6).

**Fitted and fixed.** Mosquito density is calibrated per arm. SI p 6: "The model is calibrated by varying the ratio of mosquitoes to humans until the baseline burden of malaria matches that observed point estimate of malaria prevalence at baseline for each trial arm." Everything else is fixed. SI p 5: "We do not include uncertainty in our projections that are derived from the model fitting. Instead, we use the median draw from the posterior predictions of model parameters." Pre-2000 trials are set to full susceptibility (SI p 6).

**Metric.** Main text p 6 eq 2 and SI Table 3: a least-squares regression through the origin of observed on predicted prevalence. Adjusted R² is the score and the slope m is the bias, where m = 1 means unbiased. The same regression is run on relative efficacy against the control arm (46 matched surveys). There is no likelihood, no weighting by survey size, no uncertainty on R² and no test of the difference. Sampling error in the trials is not used: in S1.7 only 11 of 73 surveys carry a confidence interval, and none of Protopopoff's do.

**Numbers, all-hut options** (SI Table 3, PDF p 29). Option 1 is logistic and option 4 log-logistic. Slope has no units; adjusted R² is uncentred, because the regression has no intercept.
- Prevalence, all surveys (n = 73): logistic m = 0.90, R² 0.93; log-logistic m = 0.96, R² 0.95.
- Prevalence, any ITN without IRS (37): 0.88, 0.94; 0.97, 0.97.
- Prevalence, long-lasting pyrethroid nets (14): 0.81, 0.97; 0.95, 0.97.
- Prevalence, PBO nets (7): 0.63, 0.96; 0.80, 0.93. The logistic has the higher R² here.
- Prevalence, any IRS (20): 0.95, 0.87; 1.06, 0.91.
- Efficacy, all (46): 0.73, 0.63; 0.78, 0.67.

**Conclusion as stated** (main text, Statistical analysis, p 7): "The log-logistic model (results 4–6 in Supplementary Table 3) describing the relationship between bioassay and hut trial mortality consistently fits the data better, with models fit using either all hut trial data or East African design huts having a similar accuracy (adjusted R2 = 0.95). This parameter combination also had the least bias, with the best fit regression line being closer to one." And later on p 7: "As previously, the log-logistic functional form ... consistently fits the data better (Supplementary Table 3, options 4 to 6). ... Following this we select the log-logistic functional form ... for the main analyses."

Their own SI says the EHT data cannot choose. Fig S16 caption, PDF p 22: "The variability in the data means there is no statistical reason to preferentially use either a logistic or log-logistic function to associate the data".

## 3. Strength of evidence

**Reproduction.** From the published per-survey predictions (Supplementary Data S1.7, S1.8), `lm(obs ~ 0 + pred)` reproduces SI Table 3 exactly: prevalence slope 0.901 and adjusted R² 0.932 for the logistic, 0.960 and 0.953 for the log-logistic. Efficacy option 2 comes out as slope 0.670 and R² 0.587. The table prints 0.59 and 0.67, so the two values are swapped there.

**Translated.**
- The uncentred R² flatters both models. Scored about the 1:1 line with the usual centred R², the prevalence fit is 0.71 for the logistic and 0.82 for the log-logistic. The sum of squared errors is 1.14 and 0.70 (prevalence proportions squared).
- On these 73 points, the log-logistic run is clearly the better predictor. The question is what drives that.

**It is one trial.** 41 of 73 surveys change by more than 0.01 in prevalence between options 1 and 4. The other 32 change by 0.01 or less, most by under 0.002.
- Protopopoff 2018 (Muleba, Tanzania; 16 surveys in 4 arms) gives 85% of the reduction in squared error (0.37 of 0.44).
- The 16-month survey alone gives 49%. The authors say this survey is missed by every option for reasons outside the nets. Main text p 7: "efficacy is over-estimated in all arms 18 months after the start of the trial ... This indicates that unmeasured factors, such as differences in the timing and duration of the rainy season, may have occurred across all trial arms". The 18-month survey in their text is the 16-month row in S1.7. SI Fig S17 caption (PDF p 23) says the same.
- PBO-net arms give 59% of the gain. Their prediction also depends on the separate PBO link, eq S1.3.
- Without Protopopoff (57 surveys), prevalence slopes are 0.999 (logistic) and 1.001 (log-logistic). Adjusted R² is 0.953 and 0.959, and the centred R² about 1:1 is 0.855 and 0.873. So the whole "less bias" result comes from Protopopoff.
- Without Protopopoff, relative efficacy (30 rows) favours the logistic: adjusted R² 0.613 against 0.603.
- The remaining prevalence advantage comes from Staedke (Uganda, bioassay survival 0.52) and Phillips-Howard (Kenya, set to full susceptibility). At full susceptibility the log-logistic gives *less* killing than the logistic (h 0.53 against 0.75), so that trial favours it for the opposite reason.

**Uncertainty.** None is reported for any score or for the difference. The 6 options are scored and selected on the same 73 points, which are then reported as the validation performance (Fig 2B).

## 4. Where the RCTs sit on the bioassay axis

Bioassay survival used per arm, from Supplementary Data S1.6, row "Pyrethroid resistance approximated from susceptibility bioassay"; mortality m = 1 − survival:
- 0, full susceptibility assumed: Curtis, D'Alessandro, Marbiah, Nevill, Phillips-Howard. These are 5 trials and 20 of 37 arms, all pre-2000.
- 0.20: Bradley (IRS arms on background nets).
- 0.26: Henry.
- 0.40: Corbel, Kafy.
- 0.52: Staedke.
- 0.71: West.
- 0.83: Protopopoff. The S1.6 cell gives 7.8% mortality for An. gambiae and 54.5% for An. funestus. The Lancet Planet Health paper simulated the same trial at "91% pyrethroid resistance" (main text PDF p 3).
- 0.86–0.87: Chaccour, the highest. Its two arms are an ITN arm and an ITN + IRS arm. Their predictions are identical across options, probably because the same nets were in place at baseline, so the per-arm calibration absorbs the net effect.

No trial has m below 12%. The trials with a form-dependent net effect stop at about m = 17% (Protopopoff).

h from the two Nat Commun all-hut curves and the Churcher 2024 curve. Columns are h as a proportion; m is a proportion.

| m | logistic (NC) | log-logistic (NC) | log-logistic (Churcher 2024) |
|---|---|---|---|
| 1.00 | 0.745 | 0.531 | 0.510 |
| 0.60 | 0.412 | 0.471 | 0.476 |
| 0.29 | 0.188 | 0.387 | 0.427 |
| 0.17 | 0.131 | 0.330 | 0.392 |
| 0.135 | 0.117 | 0.306 | 0.378 |
| 0.05 | 0.089 | 0.217 | 0.317 |
| 0.01 | 0.078 | 0.115 | 0.231 |
| 0.001 | 0.076 | 0.042 | 0.139 |

- The two Nat Commun curves cross near m = 0.68 and again near m = 0.004.
- Between those points the log-logistic is higher, by 2.5 times at Protopopoff's m.
- The rejected logistic is not an unconstrained alternative with a floor: it gives only 7.6% at m = 0. It is *lower* than the log-logistic over almost the whole resistant range.
- So the epidemiological comparison tested "steep logistic, low killing at m = 15–30%" against "flat log-logistic, higher killing there". It did not test the forced zero. The two curves differ near m = 0 by at most 0.08 in h, and no trial is there.

dN0 in Supplementary Data S1.6 shows the same. At Protopopoff it is 0.089 (logistic) against 0.253 (log-logistic), with half-lives of 0.49 against 1.41 years. At full susceptibility it is 0.512 against 0.393.

Churcher 2024 (MINT) did run RCTs at lower m: Benin pyrethroid-only arm m = 4.8% (appendix 1 Table S4, p 17). It ran only the log-logistic, so that is not a form comparison. With the 2024 curve, h at m = 5% is 0.32, close to the plateau. The forced zero matters below m of about 2%. MINT dn0 is 0.060 at bioassay survival 0.99 and 0 at 1.

## 5. Reasons to trust or distrust it as a test of the form

For it:
- Options 1 and 4 share all downstream EHT curves, so the contrast isolates the bioassay link (SI Table 2; S1.6).
- The test is out of sample with respect to the EHT fits: the RCT data were not used to fit the curves.
- On the 73 points the log-logistic run fits clearly better. Its advantage survives dropping any single trial, but without Protopopoff the adjusted R² gain shrinks from +0.021 to +0.006.

Against it as a test of the form, especially of h(0) = 0:
1. **It never reaches the region where the forced zero acts.** The lowest m with a form-dependent prediction is about 17%. Below m ≈ 5% there are no trials (section 4).
2. **The alternative was a poor straw man for our question.** The Nash logistic sits below the log-logistic for m between 0.4% and 68% and has its own near-zero floor of 7.6%. A curve with a 30–35% floor at low m would be close to the log-logistic at every trial m. Rejecting the Nash logistic says the relationship is flatter and higher at m = 15–30%. It says nothing about the low end.
3. **One trial decides it.** Protopopoff gives 85% of the gain and all of the slope improvement. Half of the gain is from a survey the authors attribute to unmeasured seasonal factors. Most of the rest is PBO arms, which also depend on the PBO link (eq S1.3).
4. **Confounding along the chain.** The form also changes the modelled half-life (eq S1.9 makes insecticide decay a function of h): 0.49 against 1.41 years at Protopopoff. So later surveys test the washing-based durability assumption as much as the curve. Net-use decay, seasonality (district average, not trial years), species mix and the per-site bioassay value are all fixed inputs. Protopopoff's bioassay survival was 0.83 here and 0.91 in the Lancet Planet Health paper. Any systematic under-prediction of net impact from these inputs favours whichever curve gives more killing at that site's m.
5. **Calibration absorbs differences.** Mosquito density is recalibrated per arm to baseline prevalence. Where the same nets were used before and after baseline (Chaccour, the lowest-m trial), the form makes no difference to predictions.
6. **Weak metric.**
   - The R² is uncentred, from a regression through the origin, so it is near 1 for any model that gets the site-to-site prevalence level right. Calibration to baseline prevalence guarantees that level.
   - Control and no-net surveys, whose predictions barely depend on the form, are pooled with the rest: 32 of 73 change by 0.01 or less.
   - There is no likelihood, no weighting by survey size, no trial sampling error and no uncertainty on the difference.
7. **Selection and reporting.**
   - Six options are chosen on the same data that are then reported as validation.
   - "Consistently fits the data better" is not true row by row: PBO-net prevalence R² favours the logistic (0.96 against 0.93).
   - One cell pair in Table 3 is transposed (efficacy, option 2).
8. **Different curve from the one in use.** The test validated the Nash all-hut curve (shape 0.47). MINT uses the Churcher 2024 refit (shape 0.27), which was never compared with a logistic against RCTs. Its published shape does not reproduce from its own code and data (earlier replication, `nash_replicate/report.md`).
9. **The authors' own caveat** (main text p 4): "the interventions investigated here all have proven epidemiological impact, so the ability of EHTs to identify interventions that do not provide epidemiological benefit ... has not been tested." The forced zero is exactly a claim of no killing effect.

## 6. Direct comparisons on EHT data

**Nash 2021**, section 3.2, p 6: "Both models fit the data equally well (leave-one-out cross-validation indicates that there was a negligible difference between the models, with an expected log predictive density (elpd) of 844.9 for the logistic versus 846.6 for the log-logistic model (higher values indicating better fit))." No SE is given. Methods p 3 also names RMSE, but no RMSE value is reported.
- The pointwise log-likelihood in their Stan code (Supplementary files 4 and 5, `logLikelihood`) is a sum of two binomial log-probabilities, so elpd must be negative.
- The printed positive values are therefore not elpd as labelled: probably −elpd. If so, lower is better and the logistic is ahead by 1.7, the reverse of the stated direction. Either way the difference is negligible.
- Each row has its own latent bioassay and hut parameters, so PSIS-LOO is unreliable for this model.

**My check on the saved 77-row fits** (the public Database A1 rows; Nash used 107; `nash77_loo.R`):
- elpd_loo is −484.2 (SE 13.8) for the logistic and −485.7 (SE 14.2) for the log-logistic. The difference is −1.6 (SE 2.2) against the log-logistic.
- 76 of 77 rows have Pareto k > 0.7, and p_loo is about 111, more than the number of rows. So the LOO estimate cannot be trusted, and no direction can be read from it.

**Nash's statements on the form.** Section 2.4, p 3: the two forms were chosen "after visual inspection of the data". Section 4, p 11: "The current analyses are limited to a small set of functions describing the relationship which were selected by visual inspection." Nash p 9 suggests the steep high-resistance end may be "an artifact of the assay".

**Sherrard-Smith 2022 NC** SI Fig S16, p 22: "no statistical reason to preferentially use either".

**Churcher 2016** fitted only a logistic in m (h = 20% at m = 0) and compared it only with no resistance effect (DIC 2544.0 against 2649.0).

**Sherrard-Smith 2018** (pyrethroid IRS) used a logistic and states that hut mortality is measurable when all mosquitoes survive the bioassay.

No paper found compares a constrained form with an unconstrained one that has a floor, on either EHT or epidemiological data.

## 7. Bearing on our position

- **The comparison is in Sherrard-Smith 2022 Nat Commun, not Lancet Planet Health.** It did find the log-logistic better, and it is the stated reason MINT uses it. Confirmed: Mosq-Net-Efficacy README; Churcher 2024 appendix p 18.
- **"Many parameters sit between curve and outcome": supported.**
  - The form changes killing, repellence, deterrence and half-life together.
  - Mosquito density is recalibrated per arm, and seasonality, net-use decay and the bioassay value are fixed inputs.
  - The trial bioassay value is itself uncertain (0.83 against 0.91 for the same trial in two papers).
  - There is no trial noise model, and the result rests on one trial.
- **"The forms differ most at very low m": needs restating.**
  - The two *fitted* Nash curves differ most in killing at m = 10–30% and at m = 100%.
  - The test did have power there, through Protopopoff at m ≈ 17%, and it favoured the flatter, higher curve.
  - The forced zero acts only below m of about 2–5%. No trial is there, and the rejected logistic was not a floor model.
  - So the test does not bear on the forced zero, and is consistent with a curve that has a substantial floor.
- **"Prefer the direct EHT fit": supported** for choosing the low-end behaviour, since only the EHT data reach m < 12%. The Imperial group's own direct comparison was a tie: an unreliable LOO with a negligible difference.

## Files

- `ss2022nc_table3_check.R`, `ss2022nc_table3_check.log`: reproduction of SI Table 3 and the splits above, from Supplementary Data 1.
- `nash77_loo.R`: LOO on the saved 77-row fits in `../../nash_replicate/nash_fits/`. Results are in section 6; no log was saved.
- Sources: `../../churcher_check/papers/` (Nat Commun text and XML, `ss2022nc_supp/` with SI, Supplementary Data and peer review file; LPH main text and appendices; Churcher 2024 appendix; Nash 2021), and `../../nash_replicate/Mosq-Net-Efficacy/`. The Nat Commun article PDF, used for page numbers, was downloaded to the session scratchpad.
- The peer review file (MOESM4) has no comments on the form. The paper was reviewed earlier at another journal, whose reviews are not public.
