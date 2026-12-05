## Summary

Note: the harness blocked me from writing `churcher_check/report_literature.md` ("subagents should return findings as text"). The full report is below the summary, ready to save there. Everything else is saved in the scratchpad `churcher_check/` folder (paths at the end).

1. **Forms and constraints.**
   - Churcher 2016 (eLife): `logit(h) = 0.634 + 3.99 (m − 0.5)`, no constraint. Hut mortality h is 20% when bioassay mortality m is 0.
   - Nash 2021: two forms. The logistic is unconstrained (h = 7.6% at m = 0). The log-logistic is `h = 1/(1+(m/β)^−α)` with α > 0 in the Stan code.
     - It is forced through (0,0). It is not forced through (1,1): h ≈ 51% at m = 1.
     - Means for all huts: α = 0.47, β = 0.89.
   - Sherrard-Smith 2022 (Lancet Planet Health) uses Nash's log-logistic (0.47, 0.89).
   - Churcher 2024 (MINT) uses a refit log-logistic (shape 0.27, scale 0.86). It gives h = 40% at m = 20%, 32% at 5%, 23% at 1% and 0 at m = 0. MINT pyrethroid-only dn0 is exactly 0 at 100% bioassay survival.
2. **No justification exists.** None of the ~30 papers, theses or code repos read gives a mechanistic justification for h = 0 at m = 0, and none states it as an assumption.
   - Nash chose the forms "after visual inspection of the data". LOO could not separate them.
   - Nash also says the steep high-resistance end may be "an artifact of the assay".
   - The one mechanistic model (Denz et al. bioRxiv 2024/2026) does not impose the constraint and keeps background hut mortality.
   - Sherrard-Smith 2018 (pyrethroid IRS) explicitly predicts some hut mortality at 100% bioassay survival.
   - A code comment in the Churcher 2024 parameter script reads "When bioassay mortality is 0, hut mortality is 0.57 ish", which contradicts the function.
3. **The data do not show h → 0.**
   - Public East/West arms with m < 5%: 9 arms, h 22–60% (pooled 34%). The Churcher 2024 fit subset is similar.
   - The curve reaches 0 only through the functional form.
   - Nash Fig 3A shows a stack of mostly East-hut points at 100% bioassay survival with hut survival about 85–100%. These are in no released file.
4. **Model comparison.** It is in Sherrard-Smith 2022 **Nat Commun** 13:3862, not in the Lancet Planet Health paper.
   - Data: 13 RCTs, 37 arms, 73 prevalence surveys. Metric: regression through the origin of observed on predicted prevalence.
   - Log-logistic vs logistic (all huts): adjusted R² 0.95 vs 0.93, slope 0.96 vs 0.90. Efficacy: R² 0.67 vs 0.63. No uncertainty or test.
   - 5 of the 13 RCTs were set to zero resistance, and only 2 had bioassay mortality below 20%. So the comparison says little about the low end.
   - Nash's logistic gives *lower* killing than the log-logistic for m between about 1% and 85%.
5. **Measurement model** (Nash eqs 1–5 plus Stan code).
   - Bioassay and hut counts are binomial. The latent bioassay survival has a U(0,1) prior. Location random effects enter both, and logit hut survival is normal around logit f, with residual SD σ.
   - Priors: σ ~ N(0,2), α ~ N(0,2), β ~ C(0,1). Fitted in rstan.
   - Each hut arm is entered once per paired bioassay: 77 rows hold 50 arms and 53 bioassays.
   - Churcher 2016 has the same latent structure in OpenBUGS.
6. **Data saved.**
   - Nash Database A1: 98 rows, 77 used in the fit. The paper analysed 107; two unpublished studies were withheld.
   - The exact Churcher 2024 fit subset (51 rows), from GitHub EllieSherrardSmith/Mosq-Net-Efficacy. It holds Nash's rows plus 3 unpublished rows, and the repo has the fit and Fig S1A code.
   - Churcher 2016 M1 (20 rows). One row (Kitau 2014, m = 17%) is a ball bioassay on Olyset netting.
7. **Rows below 20% bioassay mortality.** 27 Nash rows (18 hut arms) plus 2 unpublished rows (Cové 2018).
   - All are in West Africa except Asale 2014 (Ethiopia): Vallée du Kou, Tengrela, Cové, Kolokopé, Yaokoffikro.
   - Trials 15 and 34 (Cové, Interceptor, 175 mosquitoes) are probably the same trial entered twice.
8. **My refit does not reproduce Churcher 2024.**
   - The Stan model on the 51-row subset gives shape median 0.55 (0.15–0.98), scale 0.64 (0.18–2.78). Churcher 2024 reports 0.27 (0.15–0.40) and 0.86.
   - The estimated location SD on logit bioassay survival is about 2.5.
   - So either the published fit used other data or settings, or the reported numbers are wrong.

**Files** (in `/home/nick/ir_cube_checks/2026-11-30_epi_impact/churcher_check/`):
- `README.md`: provenance.
- `data/nash2021_databaseA1_bioassay_eht.csv`, `data/mosqnetefficacy_bioassay_eht_with_churcher2024_fit_flag.csv`, `data/churcher2016_M1_bioassay_eht.csv`.
- `data/trial_site_details.csv`, `data/q5_low_bioassay_mortality_arms_{nash,unpublished_mosqnet,churcher2016_only}.csv`.
- `data/source/` (original supplements), `code/` (Nash Stan, Churcher 2016 OpenBUGS, Mosq-Net-Efficacy scripts), `refit/refit.R` and `refit/refit.log`.
- `papers/`, `orig/`, `related/`: texts read. Related-paper full texts are in `related/ft/`, repo code in `related/code/`.

**Nick to provide, only if he wants the missing coordinates and dates:**
- Toé et al. 2018 Med Vet Entomol (doi 10.1111/mve.12316; the LSTM archive 8742 download returned a 404 page).
- Ngufor et al. 2016 Sci Transl Med 8:356ra121.
- WHO reports WHO/MAL/99.1088 (Darriet 1999), WHO/HTM/NTD/WHOPES/2017.04, and the Veeralin WHOPES report (ISBN 9789241510400).
- The withheld A1 rows are available only from the authors (Rowland et al. unp.; Ngufor et al. unp.).

---

# FULL REPORT (save as `churcher_check/report_literature.md`)

# Bioassay mortality vs hut mortality in the Imperial pyrethroid-only net models

Literature and data check, 30 Nov 2026. Data, code and provenance are in `README.md` in this folder. Page numbers are journal pages where printed, otherwise PDF pages.

Notation: m is discriminating-dose bioassay mortality and h is 24-h mortality of mosquitoes entering an experimental hut (EHT) with an unwashed pyrethroid-only net, both as proportions. The papers write the curves in survival (1 − m, 1 − h). I quote them as printed and restate them in m and h.

## 1. Functional forms, constraints and estimates

### Churcher et al. 2016, eLife 5:e16090 (Methods, "Impact of pyrethroid resistance on LLIN mortality"; Fig 2A)

Hut mortality on bioassay mortality, as printed; x is bioassay mortality and τ is a centring constant (0.5 in the OpenBUGS code):

$$
\mathrm{logit}(l_1) = \alpha_1 + \alpha_2 (x - \tau)
$$

- Estimates: "α1 = 0.634 (95% Credible Intervals, 95%CI, 0.012–1.29) and α2 = 3.99 [95%CI 3.171–5.12]". DIC was 2544.0 with resistance and 2649.0 without.
- No constraint: h(0) = 20.4% and h(1) = 93.3%.
- Data: 14 studies (Table 3), all bioassay types pooled. The text says 21 data points; the source data file has 20 rows.

### Nash et al. 2021, Curr Res Parasitol Vector-Borne Dis 1:100047 (section 2.4, eqs 6–7, p 3; section 3.2, p 6; Fig 3A)

Logistic, eq 6; θ̄B is bioassay survival and f is hut survival:

$$
f(\bar\theta_B;\alpha,\beta) = 1 - \frac{1}{1 + \exp\{-[(1-\bar\theta_B) - \alpha]\,\beta\}}
$$

Log-logistic, eq 7:

$$
f(\bar\theta_B;\alpha,\beta) = 1 - \frac{1}{1 + \left[(1-\bar\theta_B)/\beta\right]^{-\alpha}}
$$

The logistic restated as hut mortality:

$$
h(m) = \frac{1}{1 + \exp[-(m - \alpha)\beta]}
$$

The log-logistic restated as hut mortality:

$$
h(m) = \frac{1}{1 + (m/\beta)^{-\alpha}} = \frac{m^{\alpha}}{m^{\alpha} + \beta^{\alpha}}
$$

Constraints:
- The Stan code for the log-logistic (Supplementary file 4) declares `real<lower=0> a; real<lower=0> b;`. With α > 0, h(0) = 0 exactly, so the curve is forced through (0,0).
- At m = 1 it gives h = 1/(1+β^α), so it is not forced through (1,1).
- The logistic (Supplementary file 5: `real a`, `real<lower=0> b`) passes through neither point.

Means from Supplementary file 1, Table S8 (no intervals given):

| Form | All huts | West huts | East huts |
|---|---|---|---|
| Logistic | α = 0.7, β = 3.57 | α = 0.73, β = 3.78 | α = 0.66, β = 3.29 |
| Log-logistic | α = 0.47, β = 0.89 | α = 0.88, β = 0.72 | α = 0.36, β = 1.05 |

Nash's own description of the two curves, p 6: "The logistic model suggests 25% of mosquitoes survive in EHTs when mosquito populations are deemed fully susceptible to pyrethroids (i.e. 0% bioassay survival). Conversely, the log-logistic model indicates there is greater EHT survival (~50%) in a fully susceptible population". The 100% bioassay survival end is never described except as a result, p 8: with the log-logistic, "killing and deterrence reduced to 0% and 5% respectively".

### Sherrard-Smith et al. 2022, Nat Commun 13:3862 (Supplementary Methods eqs S1.1–S1.2, PDF p 2; Supplementary Table 2, PDF p 28)

The same two forms, written in mortality: `l_b` is bioassay mortality and `l_1` is hut mortality.

Logistic, eq S1.1:

$$
l_1 = \frac{1}{1 + \exp[-(l_b - \beta_{2a})\,\beta_{1a}]}
$$

Log-logistic, eq S1.2:

$$
l_1 = \frac{1}{1 + (l_b/\beta_{1b})^{-\beta_{2b}}}
$$

Medians, with intervals as printed (their level is not stated):

| Hut data | β1a | β2a | β1b (scale) | β2b (shape) |
|---|---|---|---|---|
| All huts | 3.57 (3.09–4.04) | 0.70 (0.60–0.82) | 0.77 (0.33–1.84) | 0.47 (0.40–0.55) |
| West | 3.78 (3.16–4.39) | 0.73 (0.62–0.84) | 0.69 (0.37–1.21) | 0.87 (0.71–1.06) |
| East | 3.28 (2.52–4.05) | 0.65 (0.39–0.94) | 0.64 (0.12–3.10) | 0.35 (0.28–0.43) |

### Sherrard-Smith et al. 2022, Lancet Planet Health 6:e100–09 (appendix 2, section 1.1, eq S1.1; Tables S1.2–S1.3, PDF pp 3, 7–9)

- Uses the log-logistic with "α1² = 0.89 (0.27 – 2.23) and α2² = 0.47 (0.38 – 0.56)". These are Nash's all-hut values.
- Table S1.3, pyrethroid-only killing probability d10: 0.387 at 0% resistance, 0.270 at 80%, and "0.000" at 100%. The "worst" and "best" bounds are also 0.000 at 100%.

### Churcher et al. 2024, Lancet Glob Health 12:e1973–83 (appendix 1, section 1.2, eq S1, Fig S1A, pp 4–5; Table S2, p 11)

- The appendix says: "Unlike previous analyses data were limited to WHO recommended products ... The relationship ... has been previously described by a log-logistic function in [Nash] as, (1 − l1) = 1/(1 + R/α1²)^−α2²) ... where α1² = 0.86 (95CrI: 0.33 - 2.33) and α2² = 0.27 (95CrI: 0.15 - 0.40)". The Fig S1A caption adds: "Hut type was restricted to East or West-African design."
- Problems with what is printed:
  - The equation's brackets are unbalanced.
  - R is defined as bioassay *survival*, where Nash's form needs bioassay mortality (1 − R).
  - Table S2 swaps the two labels and calls the intervals "90% credible intervals".
- The Fig S1A curve reaches 100% hut survival at 100% bioassay survival and is about 45% at 0%. That matches Nash's eq 7 with scale 0.86 and shape 0.27.
- The fit and figure code is GitHub `EllieSherrardSmith/Mosq-Net-Efficacy`, `R code/Part 1 log logistic fit.R` (data last changed in commit d61c4f5, 30 Apr 2022; repo head 057ac81, 15 Jul 2024).
  - It uses the Nash Stan model unchanged (byte-identical) on 51 rows: Nash's 98 rows plus 3 unpublished rows, keeping non-Ifakara huts and 14 product names, including generic "PermaNet".
  - Its README gives the only stated reason for the form: "predictive performance of the transmission model is better with the log-logistic function".
  - The shaded band in Fig S1A is drawn between two hand-picked posterior draws (indices 2625 and 3995), not a pointwise interval.
- I could not reproduce the published estimates from that code and data. My refit (`refit/`, Stan 2.32, 4 chains of 2000, Rhat ≤ 1.003) gives shape median 0.55 (95% 0.15–0.98) and scale 0.64 (0.18–2.78), against 0.27 (0.15–0.40) and 0.86 (0.33–2.33).
- MINT dn0 for pyrethroid-only nets (appendix 3, `mmc3.csv`):

| Bioassay survival | 0 | 0.8 | 0.9 | 0.95 | 0.98 | 0.99 | 1 |
|---|---|---|---|---|---|---|---|
| dn0 | 0.338 | 0.218 | 0.169 | 0.128 | 0.085 | 0.060 | 0 |

### Hut mortality implied by each curve

Each row is evaluated at the reported point estimates. Columns are bioassay mortality m (%); entries are hut mortality h (%).

| Curve | 0 | 0.1 | 1 | 5 | 10 | 20 | 30 | 50 | 80 | 100 |
|---|---|---|---|---|---|---|---|---|---|---|
| Churcher 2016 | 20.4 | 20.5 | 21.1 | 23.8 | 27.6 | 36.3 | 45.9 | 65.3 | 86.2 | 93.3 |
| Nash logistic, all huts | 7.6 | 7.6 | 7.8 | 8.9 | 10.5 | 14.4 | 19.3 | 32.9 | 58.8 | 74.5 |
| Nash log-logistic, all huts | 0 | 3.9 | 10.8 | 20.5 | 26.4 | 33.1 | 37.5 | 43.3 | 48.7 | 51.4 |
| Sherrard-Smith 2022 NC log-logistic | 0 | 4.2 | 11.5 | 21.7 | 27.7 | 34.7 | 39.1 | 44.9 | 50.4 | 53.1 |
| Churcher 2024 log-logistic | 0 | 13.9 | 23.1 | 31.7 | 35.9 | 40.3 | 42.9 | 46.3 | 49.5 | 51.0 |

- The log-logistic curves are nearly flat from m = 100% down to about 20%.
- Most of the fall to zero happens below m = 5%. The slope at m = 0 is infinite because the shape parameter is below 1.
- The one unconstrained alternative the group fitted, the logistic, gives *lower* h than the log-logistic for m between about 1% and 85%.
- Sherrard-Smith 2022 NC Supplementary Data S1.4 shows the same in dN0. All-hut logistic: 0.099 at 80% resistance, 0.056 at 95%, 0.046 at 100%. All-hut log-logistic: 0.267, 0.164 and 0 at the same levels.

### Data at the low end

- Public East/West arms with m < 5%: 9 arms from 6 trials, h 21.6–59.5%, pooled 34.3%.
- The Churcher 2024 subset is similar. Its points at 95% or more bioassay survival all have hut survival of 79% or less, but the curve is drawn to 100%.
- Nash Fig 3A (p 7) shows a stack of points at 100% bioassay survival, mostly East-hut (red), with hut survival about 85–100% plus single points near 75, 58 and 42%.
  - The public file has only one row at 100% survival (Bayili 2017, 78%), and the Mosq-Net-Efficacy file adds none.
  - So these points are presumably among the ~27 rows that were never released.

### Justification of h = 0 at m = 0

No source I or the helper agent read gives a mechanistic justification, and no source states the constraint as an assumption. Everything relevant, quoted exactly:

1. Nash 2021, section 2.4, p 3: "The function f(.) captures the mean relationship between bioassay survival and hut survival, and after visual inspection of the data we considered two potential forms for this".
2. Nash 2021, section 3.2, p 6: "The shape of the relationship is highly uncertain, with no clear pattern showing how EHT survival changes with increasing levels of resistance. ... Both models fit the data equally well (leave-one-out cross-validation indicates that there was a negligible difference between the models, with an expected log predictive density (elpd) of 844.9 for the logistic versus 846.6 for the log-logistic model (higher values indicating better fit))."
3. Nash 2021, Discussion, p 9: "This model suggests the greatest difference in hut trial survival is seen when between 80 and 100% of mosquitoes survive exposure in a bioassay. ... Further work is needed to understand if this is true or an artifact of the assay used for approximating resistance. Discriminating dose bioassays were originally designed to identify resistance when it first appeared and were not intended to compare populations with higher levels of resistance ... Susceptibility and tube bioassays expose mosquitoes to a lower concentration of insecticide than is typically used on ITNs, so may not be able to distinguish between populations with moderate and high EHT survival. Grouping these data together would tend to make the relationship between bioassay and hut trial survival steeper in more resistant populations, which may not be the case if other tests were used."
4. Nash 2021, p 10: "The uncertainty in the bioassay and EHT survival relationship means that there is still some ambiguity in the rate at which pyrethroid ITN efficacy changes with increasing resistance." And p 11: "The current analyses are limited to a small set of functions describing the relationship which were selected by visual inspection. More data would allow the shape of the relationship to be more rigorously explored, for example, initially using generalized additive models".
5. Sherrard-Smith 2022 NC:
   - Supplementary Methods, PDF p 2: "Two functions can be reasonably used to capture the association".
   - Fig S16 caption, PDF p 22: "The variability in the data means there is no statistical reason to preferentially use either a logistic or log-logistic function to associate the data".
   - Main text, Methods: the relationship "is highly uncertain, with a recent meta-analyses indicating that it is equally well explained by two different functional forms".
6. Sherrard-Smith 2022 LPH:
   - Fig 3 caption, p e105: efficacy "decreases for both nets with resistance, but does so most dramatically after 80% or more mosquitoes survive exposure to pyrethroid insecticides (due to the association between mosquito mortality in the experimental huts and susceptibility bioassay, appendix 2 p 5)".
   - Discussion, p e107: "The assay is thought to be relatively poor at differentiating between moderate and highly resistant mosquito populations where most mosquitoes survive the discriminating dose, meaning estimates in high resistance areas require cautious interpretation."
   - Appendix 2, PDF p 8: "Note that the discriminating dose bioassay has high measurement error, and this uncertainty is not reflected in the model uncertainty presented here."
7. Churcher 2024 appendix 1, p 21: "The discriminating dose assay is considered relatively poor at differentiating between moderate and highly resistant mosquito populations given the scenario where most mosquitoes survive but may be unfit to transmit. This may translate as an intervention impact that is more or less impeded by mosquitoes that are generically classified as resistant."
8. Mosq-Net-Efficacy, `R code/Part 5 Parameter determination median.R`, code comment beside a plot of hut mortality against bioassay survival: "## When bioassay mortality is 0, hut mortality is 0.57 ish / ## When bioassay mortality is 1. hut mortlity is 1".
   - The function gives h = 0.51 at bioassay mortality 1 and h = 0 at bioassay mortality 0.
   - So the comment has the axis reversed and the zero end wrong.
9. MINT help text (mrc-ide/mintr `inst/json/baseline_options.json`, commit 9bb381f): "100% indicates that no mosquitoes die or are susceptible to the pyrethroid insecticide in ITNs." This is an assertion, not a justification.

### Other sources in this line of work

Found by a helper agent; quotes were spot-checked by me.

- **Denz A, Kont MD, Sanou A, Churcher TS, Lambert B**, bioRxiv 10.1101/2024.03.09.584248 (v1 Mar 2024, v6 Sep 2026; code: a-e-e-m/SB2EHT_mech).
  - A mechanistic joint model: death occurs if exposure exceeds a log-normal lethal dose. Hut mortality is `p0EHT + (1−p0EHT)·Φ(...)`, with background mortality p0 kept.
  - Their estimate: "the median exposure in EHTs was 0.50 [0.39, 0.62] (posterior median and 95% credible interval) times the discriminating dose defined by the WHO".
  - On the earlier models: "Previously, non-mechanistic models have been used to infer a heuristic link between mortality in DD-SBs and EHTs [13, 28], and these estimates were subject to large uncertainty."
  - The (0,0) limit holds only for the insecticide-caused part, under their assumptions; that is the helper's reading of the equations. The paper does not discuss the constraint.
- **Sherrard-Smith et al. 2018 Nat Commun** (pyrethroid IRS): logistic in bioassay mortality, not through 0. Results: "some mosquito mortality due to IRS is predicted even when all mosquitoes are surviving the discriminatory dose bioassay because there is measurable mortality in hut trials at t = 1 day at this level of resistance (Fig. 3a)." This is the only explicit, data-based statement on this point in this group's work, and it argues against (0,0).
- **Kont MD, PhD thesis (Imperial 2024, doi 10.25560/122664)**, §6.4.3 p 214: "the non-linear relationship between mortality in susceptibility assays and that in EHTs, which indicates that large changes in results from the former only occur at the highest levels of resistance [Nash]. As the DC is a lower concentration of insecticide than that found on ITNs, this also skews the test power to only detect changes at high resistance frequencies or intensities."
- **Glunt et al. 2018 Evol Appl** (contact time): "Our data suggest that the WHO characterization of resistance provides little insight into the functional impact of an LLIN. This disconnect could be explained in part by LLIN contact time."
- **Strode et al. 2014 PLoS Med**: higher hut mortality with ITNs than untreated nets in every resistance category; RD 0.35 (0.27–0.43) for "high" resistance.
- **Hobbs et al. 2023 Evol Appl**: linear fit to Churcher 2016 data, h = 0.37 at m = 0.
- **Tshiakuisha et al. 2026 Curr Res Parasitol Vector Borne Dis** (Churcher senior author): uses Nash, but the appendix equation drops the `1/(1+…)` and lists the priors as uncertainty, apparently transcription errors.
- **Code, all copies of the same curves:** mrc-ide/site, IsaacStopard/RCT_prediction, EllieSherrardSmith/ibm_rct_prediction, IDM emodpy-snt, numalariamodeling/snt_gin, mrc-ide/deterministic-malaria-model.
  - The last uses Churcher 2016's curve (h = 0.20 at m = 0).
  - In the mrc-ide/site lookup table, dn0 is 0.0625 at m = 0.01 and 0 at m = 0.
- **Checked, nothing relevant:** Moyes 2020 PNAS, Challenger 2023, Kont 2023, Lissenden 2021, Unwin 2023, Hancock 2020, Winskill 2019, Sherrard-Smith 2019 PNAS, Kleinschmidt 2018, Briët 2013, WHO 2017 PBO conditions. Rebecca Nash's PhD thesis has no ITN content.
- **Not readable:** Nash 2021 medRxiv preprint; Griffin 2016.

## 2. The two models and the Sherrard-Smith comparison

- **What differs.** The two Nash models are the logistic and log-logistic links between bioassay and hut survival.
  - Each was fitted to all huts and to West and East huts separately (Fig 4, Fig S7).
  - The downstream deterrence and feeding curves are shared, so the two links give different predicted behaviour.
  - Nash p 8: "Fig. 3E shows gradual changes in ITN efficacy as resistance rises, with ITN-induced killing and deterrence falling to less than 10% and successful blood-feeding estimated to increase from just over 1% to 42%. By contrast, when the relationship ... is described by the log-logistic fit (Fig. 3F) there is a much sharper change in entomological outcomes at very high resistance levels. Successful blood-feeding is estimated to increase even further, from 5% to 56%, whilst killing and deterrence reduced to 0% and 5% respectively."
  - Hut design also changes behaviour: successful feeding is under 10% in East huts against over 60% in West huts at 100% hut survival (Fig 4C).
- **Where the comparison is.** It is in Sherrard-Smith et al. 2022 **Nat Commun**. The Lancet Planet Health paper adopts the log-logistic without comparing alternatives.
- **Data.** 13 cluster RCTs of ITNs and/or IRS, 37 arms, simulated under 6 parameter sets ({logistic, log-logistic} × {all, West, East huts}).
- **Metric.** Linear regression through the origin of observed prevalence on predicted prevalence, Y = mX, at 73 post-intervention surveys; adjusted R², with slope m compared to 1. The same regression is run on relative efficacy against the control arm (46 surveys).
- **No uncertainty** or test of the difference is reported.

Supplementary Table 3, PDF p 29, all-hut columns (m is the regression slope here; n is surveys):

| Outcome, subset (n) | Logistic m | Logistic adj-R² | Log-logistic m | Log-logistic adj-R² |
|---|---|---|---|---|
| Prevalence, all (73) | 0.90 | 0.93 | 0.96 | 0.95 |
| Prevalence, any ITN, no IRS (37) | 0.88 | 0.94 | 0.97 | 0.97 |
| Prevalence, long-lasting pyrethroid nets (14) | 0.81 | 0.97 | 0.95 | 0.97 |
| Prevalence, pyrethroid-PBO nets (7) | 0.63 | 0.96 | 0.80 | 0.93 |
| Prevalence, any IRS (20) | 0.95 | 0.87 | 1.06 | 0.91 |
| Efficacy, all (46) | 0.73 | 0.63 | 0.78 | 0.67 |
| Efficacy, any ITN, no IRS (23) | 0.81 | 0.58 | 0.84 | 0.64 |
| Efficacy, pyrethroid-PBO nets (7) | 1.25 | 0.63 | 0.88 | 0.68 |
| Efficacy, any IRS (23) | 0.69 | 0.66 | 0.73 | 0.70 |

The main text summarises this as: "The log-logistic model ... consistently fits the data better, with models fit using either all hut trial data or East African design huts having a similar accuracy (adjusted R2 = 0.95). This parameter combination also had the least bias".

Their RCT site parameters (Supplementary Data S1.6) show how little this tests the low end:
- 5 of the 13 RCTs (Curtis, D'Alessandro, Marbiah, Nevill, Phillips-Howard) have resistance set to 0: "assume none" / "assume 100%" mortality.
- Only Protopopoff (Muleba, 0.83) and Chaccour (Mopeia, 0.86–0.87, an IRS trial) exceed 80% bioassay survival.
- The "Any ITN, no IRS" efficacy rows contain no long-lasting pyrethroid nets: "All nets were conventionally treated dipped nets or pyrethroid-PBO ITNs".

## 3. Measurement model

Nash 2021 section 2.4, eqs 1–5, p 3; Stan Supplementary files 4–5. Index i is a data row (one bioassay paired with one EHT arm), and j[i] is its location.

Bioassay survivors, eq 1:

$$
X_B^{i} \sim \mathrm{Binomial}\left(N_B^{i},\, \theta_B^{i}\right)
$$

Observed bioassay survival probability, eq 2:

$$
\mathrm{logit}\,\theta_B^{i} = \mathrm{logit}\,\bar\theta_B^{i} + \varphi_{j[i]}, \qquad \bar\theta_B^{i} \sim U(0,1), \qquad \varphi_j \sim N(0, \sigma_B), \qquad \sigma_B \sim \mathrm{half}N(0,1)
$$

Hut survivors, eq 3:

$$
X_H^{i} \sim \mathrm{Binomial}\left(N_H^{i},\, \theta_H^{i}\right)
$$

Observed hut survival probability, eq 4:

$$
\mathrm{logit}\,\theta_H^{i} = \mathrm{logit}\,\bar\theta_H^{i} + \varphi'_{j[i]}, \qquad \varphi'_j \sim N(0, \sigma_H), \qquad \sigma_H \sim \mathrm{half}N(0,1)
$$

Link between latent hut and bioassay survival, eq 5 (the paper prints "=" where "~" is meant):

$$
\mathrm{logit}\,\bar\theta_H^{i} \sim N\left(\mathrm{logit}\, f(\bar\theta_B^{i};\alpha,\beta),\, \sigma\right), \qquad \sigma \sim N(0,2), \quad \alpha \sim N(0,2), \quad \beta \sim C(0,1)
$$

Symbols:
- `N_B`, `X_B`: number tested and surviving in the bioassay. `N_H`, `X_H`: number caught and surviving in the hut arm.
- `θ_B`, `θ_H`: survival probabilities of the observed data.
- `θ̄_B`, `θ̄_H`: "the estimate of bioassay survival when that trial was conducted after accounting for location-level variability". `θ̄_B` is the latent "true" bioassay survival.
- `φ`, `φ′`: location effects, with SDs `σ_B`, `σ_H`.
- `σ`: residual SD of logit hut survival about the curve.
- f: eq 6 or 7.
- N(μ, s) is parameterised by its SD. σ, β (and α in the log-logistic) are bounded at 0 in the code, so their priors are half-normal or half-Cauchy.

Implementation details:

- **Regression dilution.** The correction is the latent `θ̄_B` with a flat prior, which accounts for binomial sampling error.
- **Other bioassay error** enters only through the location-level `φ`; there is no row-level extra-binomial term. In my refit `σ_B` is about 2.5 on the logit scale, so the latent value can sit far from the observed one at multi-trial sites.
- **Double counting.** Each row has its own hut likelihood, so an arm paired with 2–3 bioassays enters 2–3 times, and a bioassay paired with several nets also repeats. The 77 public East/West rows contain 50 distinct hut arms and 53 distinct bioassays.
- **Imputed n.** The number tested was set to 50 when not reported: 21 of 77 rows ("25% of data points").
- **Pre-2000 trials** were assigned no resistance; the file has 50 tested, 50 dead. The text says "all were assumed to survive", which contradicts the file.
- **Control mortality.** Counts are "not corrected for control mortality". The (0,0) constraint therefore applies to raw treated-arm mortality, which includes background death; control-arm mortality was 1.9–18.6% at the lowest bioassay mortalities (helper's check).
- **Fitting.** rstan, "Four chains were run for 4000 iterations each, with the first 2000 iterations discarded as warm-up". Compared by `loo` elpd and RMSE. Estimates are in section 1. σ, `σ_B` and `σ_H` are not reported.
- **Churcher 2016** has the same latent structure in OpenBUGS (Source code 1): `ap[a] ~ dunif(0,1)`, `assay_dead[a] ~ dbin(ap[a], assay_N[a])`, `hut_dead[a] ~ dbin(bp[a], hut_N[a])`, `logit(bp[a]) <- k[6] + k[7]*(ap[a]-0.5) + my_rand[assay_study[a]]`, flat `dnorm(0,0)` priors.
- **Churcher 2024** runs Nash's Stan model unchanged (warmup 1000, 2000 iterations, 4 chains).

## 4. Data (all in `data/`; provenance and units in `README.md`)

- `nash2021_databaseA1_bioassay_eht.csv`: Nash Supplementary file 2, 98 rows, with reference and flags `used_in_nash_fit`, `in_churcher2024_data1` and `in_churcher2024_fit`.
  - It gives net product, unwashed status, bioassay type, insecticide and dose, number tested and dead (with an imputed flag), hut total and dead, species, hut design, country, site, control arm, and Nash's start year (estimated where not reported).
  - It has no coordinates and no bioassay dates.
  - Nash analysed 107 rows from 34 EHTs; 77 are public. The two unpublished studies (Churcher 2024 trial codes 36, 37) are "available on request".
- `mosqnetefficacy_bioassay_eht_with_churcher2024_fit_flag.csv`: the 101-row file behind Churcher 2024. It is Nash's 98 rows plus 3 unpublished rows:
  - Trial 36: Rowland et al., Lower Moshi, Interceptor, 2014; m 72%, h 61%.
  - Trial 37: Ngufor et al., Cové, Olyset Net, 2018; m 8% and 12%, h 22%.
  - `in_churcher2024_fit` marks the 51 rows that were fitted.
- `churcher2016_M1_bioassay_eht.csv`: 20 rows, matched to Nash rows on hut counts.
  - Row 2 (Tanzania, Olyset, "Permethrin 2%_w/w", 17/100) is Kitau et al. 2014. There, 17% is An. arabiensis mortality in a 3-min ball bioassay on Olyset netting, not a discriminating-dose test.
- `trial_site_details.csv`: site coordinates and trial and bioassay dates as printed in the original papers.
- Code in `code/`: Nash Stan files, Churcher 2016 OpenBUGS, Mosq-Net-Efficacy Part 1 and 5 scripts.
- Probable duplicate: trial 15 (Ngufor 2017, Malar J 16:340) and trial 34 (Ngufor 2016 WHOPES report). Both are Cové Interceptor arms of 175 mosquitoes (20 vs 19 dead) with bioassay 8% and 10% and the same treatment set; Ngufor 2017 Table 1 gives 175.

## 5. Arms with bioassay mortality below 30%

Source: Nash A1 plus the unpublished rows released in Mosq-Net-Efficacy; one line per trial and bioassay. Columns:
- Coordinates and Dates are as printed in the original paper. "(from X)" means coordinates of the same hut station taken from paper X. "Est" is Nash's estimated start year.
- n is the number tested in the bioassay; * marks n imputed as 50.
- m is bioassay mortality (%) = dead/tested. It may differ by up to 0.6 points from Nash's printed `Bioassay_mort`.
- EHT is hut dead/collected = h (%).
- Fit: in the Churcher 2024 fit. All rows are West African huts unless marked East.

### m < 20%

| Reference (trial) | Country, site | Coordinates | Dates | Net | Bioassay (dose) | Species | n | m | EHT | Fit |
|---|---|---|---|---|---|---|---|---|---|---|
| Bayili 2017 (33) | Burkina Faso, Vallée du Kou 7 | 4°24′W, 11°24′N | Aug–Oct 2014; larvae Aug–Sep 2014 | Interceptor | deltamethrin 0.05% / permethrin 0.75% | An. gambiae s.l. | 113 / 114 | 0.0 / 1.8 | 112/519 = 21.6 | yes |
| Ketoh 2018 (7) | Togo, Kolokopé | 07°47’59’N, 01°18’00E | 23 Jun–22 Aug & 20 Oct–19 Dec 2013 | Yorkool | λ-cyhalothrin 0.05% / permethrin 0.75% / deltamethrin 0.05% | An. gambiae s.l. | 85 / 80 / 74 | 1.2 / 7.5 / 14.9 | 224/389 = 57.6 | yes |
| Ngufor 2014 PLoS One (17, 18) | Burkina Faso, Valley du Kou 5 | 4°25′W, 11°24′N | Aug–Nov 2011 | PermaNet 2.0 (2 trials) | deltamethrin 0.05% | An. gambiae s.s. | 100 | 2.0 | 25/42 = 59.5; 32/72 = 44.4 | yes |
| Toé 2018 (22) | Burkina Faso, Vallée du Kou 5 | 4°25′W, 11°24′N (from Ngufor 2014) | not read (Est 2014) | Olyset Net; DawaPlus 2.0; PermaNet 2.0 | deltamethrin 0.05% / permethrin 0.75% | An. gambiae s.l. | 163 / 153 | 2.5 / 5.2 | 454/1458 = 31.1; 424/1457 = 29.1; 384/1075 = 35.7 | yes |
| Darriet 1999 (32) | Côte d'Ivoire, Yaokoffikro | not obtained | not read (Est 1997) | CTN Peripel 10% EC; CTN K-Othrine SC 25 | permethrin 1% | An. gambiae s.s. | 50* | 4.0 | 123/307 = 40.1; 118/211 = 55.9 | no |
| N'Guessan 2016 (13) | Benin, Cové | 7°14′N, 2°18′E | not stated (Est 2012) | Interceptor | permethrin 0.75% / deltamethrin 0.05% | An. gambiae s.l. | 50* | 8.0 / 12.0 | 125/631 = 19.8 | yes |
| Ngufor et al. unpublished (37) | Benin, Cové | 7°14′N, 2°18′E (from N'Guessan 2016) | Est 2018 | Olyset Net | permethrin / deltamethrin | An. gambiae s.l. | 100 | 8.0 / 12.0 | 206/937 = 22.0 | yes |
| Ngufor 2017 (15) | Benin, Cové | as above | Jun–Sep 2015; bioassay Jun–Aug 2015 | Interceptor | permethrin 0.75% / deltamethrin 0.05% | An. gambiae s.l. | 100 | 8.0 / 10.0 | 20/175 = 11.4 | yes |
| Ngufor 2016 WHOPES (34), probable duplicate of 15 | Benin, Cové | as above | not read (Est 2015) | Interceptor | permethrin / deltamethrin | An. gambiae s.l. | 50* | 8.0 / 10.0 | 19/175 = 10.9 | yes |
| Koudou 2011 (8) | Côte d'Ivoire, Yaokoffikro near Bouaké | not given | Apr–Jul 2009 | PermaNet 2.0 | deltamethrin 0.05% | An. gambiae s.s. | 50* | 10.0 (paper 10.6) | 110/317 = 34.7 | yes |
| Ngufor 2016 Sci Transl Med (16) | Benin, Cové | as above | not read (Est 2010) | Olyset Net | permethrin 0.75% | An. gambiae | 100 | 10.0 | 1228/3804 = 32.3 | yes |
| Toé 2018 (23) | Burkina Faso, Tengrela | not obtained | not read (Est 2014) | Olyset Net; DawaPlus 2.0; PermaNet 2.0 | permethrin 0.75% | An. gambiae s.l. | 101 | 13.9 | 179/922 = 19.4; 94/626 = 15.0; 173/859 = 20.1 | yes |
| Asale 2014 (3), East | Ethiopia, Gilgel-Gibe dam area | 7°42′50″–07°53′50″N, 37°11′22″–37°20′36″E (region) | Aug–Nov 2011 | PermaNet 2.0 | deltamethrin 0.05% | An. arabiensis | 80 | 18.8 | 247/426 = 58.0 | yes |

In Churcher 2016 only: Kitau 2014, Tanzania, Lower Moshi, 3°22′S 37°19′E, Jul–Sep 2012. Olyset Net, ball bioassay on the net; n 100, m 17.0, EHT 90/288 = 31.3.

### 20 ≤ m < 30%

| Reference (trial) | Country, site | Coordinates | Dates | Net | Bioassay | Species | n | m | EHT | Fit |
|---|---|---|---|---|---|---|---|---|---|---|
| Pennetier 2013 (21) | Benin, Malanville | 11°87N; 03°38E [sic] | 18 Sep–10 Dec 2011 | Olyset Net | permethrin 0.75% | An. gambiae s.l. | 100 | 22.0 | 40/96 = 41.7 | yes |
| Moore 2016 WHOPES (25), Ifakara hut, in no fit | Tanzania, Lupiro | not obtained | not read (Est 2015) | MAGNet | λ-cyhalothrin 0.05% | An. arabiensis | 50* | 22.0 | 108/1070 = 10.1 | no |
| Corbel 2010 (5) | Burkina Faso, VK7 | 11°24N; 4°24E [sic, W] | Sep–Nov 2007 | PermaNet 2.0; CTN | deltamethrin 0.05% | An. gambiae s.s. | 100 | 23.0 | 146/329 = 44.4; 302/1056 = 28.6 | yes; no |
| Agossa 2014 (1) | Benin, Malanville | as Pennetier (from Corbel 2010) | not stated (Est 2010); bioassay "in 2012" | LifeNet | deltamethrin 0.05% | An. gambiae s.s. | 97 | 23.7 | 304/676 = 45.0 | no |
| Kweka 2017 (9), East | Tanzania, Mabogini, Lower Moshi | 3°22′S, 37°19′E (from Kitau 2014) | not stated (Est 2013) | PermaNet 2.0 | deltamethrin 0.05% / permethrin 0.75% | An. gambiae s.l. | 100 | 29.0 / 29.0 | 6/10 = 60.0 | yes |

## Files Nick could supply (only for the missing coordinates and dates)

Download attempts failed: the Wiley and LSTM links gave a 403 and a 404, and WHO IRIS served only a JavaScript page.
- Toé et al. 2018 Med Vet Entomol (doi 10.1111/mve.12316, accepted version at archive.lstmed.ac.uk/8742).
- Ngufor et al. 2016 Sci Transl Med 8:356ra121 (LSHTM Research Online eprint 2901210).
- WHO/MAL/99.1088 (Darriet 1999).
- WHO/HTM/NTD/WHOPES/2017.04.
- The Veeralin WHOPES report (ISBN 9789241510400).
- The withheld A1 rows are obtainable only from the authors.