# Why our no-net cases differ from MINT's

Claude, 1 Dec 2026, about 10:30 AWST. Read-only: no simulations, no files changed outside this folder. `equilibrium_age_bands.R` (here) evaluates malariasimulation 3.0.1's own human equilibrium, the state `set_equilibrium` starts every burn-in from. It is a closed-form calculation (about 1 min on one core), not a simulation. Its output is `equilibrium_age_bands.csv`.

## Answer

MINT v2's `meanCases` counts **clinical cases in children under 5 only, divided by the whole population (all ages)**, per year, averaged over the 3 years after distribution. We count clinical cases in all ages per person of all ages. Under-5s are 21% of the modelled population. Their share of all cases rises with transmission, so the gap shrinks as prevalence rises: 4.7, 2.3 and 1.6 times at PfPR0-5 10, 30 and 50%. MINT's no-net runs also reached a PfPR0-5 a little below the nominal level, which adds a factor of 1.15, 1.06 and 1.05. Together these give 5.4, 2.4 and 1.6, against observed ratios of 5.6, 2.4 and 1.4 (malariasimple). The prevalence metric itself is matched in the validation: both sides use the annual mean PfPR0-5 by microscopy. Treatment or reporting fractions, severe cases, 3-year totals, per-1,000 scaling and time windows are all ruled out.

The documents disagree on the age band, so the numbers decide it. Under-5 cases divided by the whole population reproduce MINT's no-net `meanCases` within -5% to +8% at all 7 prevalence levels (perennial). Cases in all ages are 1.3 to 6.6 times MINT's; cases per child under 5 are 4.5 to 5.9 times MINT's.

## MINT's columns (Zenodo 8344312 tables, as read by R/net_effectiveness.R)

- **meanCases.**
  - Import: mintr renames the raw `cases_per_person_3_years` column to `meanCases` and does not rescale it (mintr `scripts/import`:86-91). It divides the raw `cases_averted` by 3 because it "is really over 3 years" (:96-100). https://github.com/mrc-ide/mintr, commit 63a583f.
  - Display label: "Mean cases per person per year averaged across 3 years" (mintr `inst/json/table_impact_config.json`:107-108). Help text: "The predicted number of clinical cases per person, averaged across 3 years since intervention" (`inst/json/impact_docs.md`:40).
  - Units checked in the tables: `casesAverted` equals none minus intervention `meanCases`, so `meanCases` is per person per year, not a 3-year total. The ratio has median 1.000 over the 55,679 rows with a difference above 0.01 (no prior nets or IRS); ratios above 1 come from per-run clipping at zero.
  - Age band, documented:
    - "MINT presents outcomes for children under 5 years of age" (Churcher et al. 2024, appendix 1 = mmc1.pdf, section 1.5.10, p 22).
    - Figure S9 caption: "the relative reduction in mean annual clinical cases of malaria in children aged 0 to 5 years across three years post-distribution" for MINT outputs (appendix 1, p 32).
    - Against these, the v2 user guide's Strategize table calls cases averted "(all-age)" (appendix 6 = mmc6.pdf, section 4.3, p 24). The guide also says only "symptomatic incidence rate (cases per person outputted from the model)" (p 7).
  - Age band, in code: the closest public pipeline is mrc-ide/africa_LSM_impact (Arran Hamlet, Apr 2022, commit af0ea31, an adaptation of the MINT pipeline).
    - It renders clinical incidence for ages 0-5 and 0-100 (`R/functions/malaria_simulation_setup.R`:102-103).
    - Its annual summary keeps `incidence_0_5 = sum(p_inc_clinical_0_1825)` and `incidence_0_100 = sum(p_inc_clinical_0_36500)`, both case counts, with `population = human_population` (`R/functions/cluster/cluster_run_malariasimulation.R`:87-95).
    - Dividing `incidence_0_5` by `population` gives exactly the quantity that matches the tables. The v2 post-processing itself is not public.
  - Clinical cases: `p_inc_clinical` is the expected count of new clinical episodes. It is the same quantity as our `n_inc_clinical` in expectation. It is not treated, detected or severe cases.
  - Treatment: AL 24.2% and SP-AQ 17.4% of clinical cases (same file, :128-140), as ours.
- **Prevalence (`currentPrevalence`, the nominal level).**
  - Definition: PfPR by microscopy in children 6-59 months, the "mean value from the previous year" (mintr `inst/json/options.json`:41). The v2 guide says "under 59 months", "as measured toward the end of the transmission season" (appendix 6, section 2.1.3). The v2 drop-down help says the same: "at or just after peak transmission" for seasonal sites (`inst/json/baseline_options.json`:51).
  - Model band: the model outputs use ages 0-5 (`n_detect_0_1825 / n_0_1825`, africa_LSM_impact `cluster_run_malariasimulation.R`:78; prevYear columns "Prevalence Under 5 yrs", mintr `inst/schema/spec.md`:288-290).
  - Calibration: the mosquito-to-human ratio was calibrated with cali for each setting (appendix 1, section 1.5.9, p 20).
  - What MINT's runs actually reached: below nominal, both before and after distribution.
    - Before: the mean over months -12 to -1 of MINT's published series is 8.3-9.4% at nominal 10% (no prior nets, 0% resistance; `dual_ai/mint_rerun/mint_calibration_timing.csv`).
    - After, without nets: the mean of the no-net rows' prevYear1-3 is 8.9, 28.4 and 47.3% (perennial) and 8.6, 25.9 and 47.8% (seasonal) at nominal 10, 30 and 50% (`equilibrium_age_bands.csv`).
- **Time window.** The 3 years after distribution, with a 6-year burn-in (africa_LSM_impact `cluster_run_malariasimulation.R`:62, :80).
- **Newer MINT is different.** The 2025-26 emulator pipeline uses all-age cases: `cases_per_1000 = 1000 * n_inc_clinical_0_36500 / n_age_0_36500` (CosmoNaught/segMINT README:129-130; CosmoNaught/MINT `src/simulation_controller/set_inits.R`:8-9). So the v2 tables and the current MINT define cases differently.

## Ours

- **malariasimulation.**
  - Cases: we render clinical incidence for ages 0-100 years only (`sim_malariasimulation.R`:23-24). Cases are `sum(n_inc_clinical_0_36500) / mean(n_age_0_36500)` per year over days t_dist to t_end, the 3 years after distribution (:78-90; `common.R`:18-24, 207).
  - Prevalence: `n_detect_lm_0_1825 / n_age_0_1825` (microscopy, ages 0-5), averaged over the 365 days before distribution (:65-75; `common.R`:211-213).
- **malariasimple.**
  - Cases: clinical incidence for ages 0 to Inf (`sim_malariasimple.R`:24-25). Cases are `sum(n_clin_inc_0_Inf) / human_pop / post_years` (:56-58).
  - Prevalence: `n_detect_0_1825 / n_0_1825` (:50-55).
- **Validation.**
  - Our side: burn-ins target PfPR0-5 `mean365` of 10, 30 and 50% (`validation_design.R`:20-24). malariasimple hit them exactly; malariasimulation reached 11.4, 31.9 and 50.8% (strata means).
  - MINT's side: `cases_none` is compared with MINT's `none_cases_smoothed`, the mean `meanCases` of the setting's 6 no-net rows (`validate_mint.R`:36-44, 54-60; `ir_cube_epi_impact/R/net_effectiveness.R`:125-138).

## Differences and their size

Factors are ratios ours / MINT for no-net cases, from the equilibrium (perennial; no seasonality in the equilibrium).

| PfPR0-5 | age band | MINT prevalence shortfall | product | left over | malariasimple observed | malariasimulation observed |
|---|---|---|---|---|---|---|
| 10 | 4.65 | 1.15 | 5.36 | 1.07 | 5.6 | 6.2 |
| 30 | 2.30 | 1.06 | 2.44 | 1.04 | 2.4 | 2.7 |
| 50 | 1.56 | 1.05 | 1.64 | 0.98 | 1.4 | 1.6 |

- PfPR0-5: MINT's nominal prevalence and our calibration target, %.
- age band: all-age clinical cases per person of all ages / under-5 clinical cases per person of all ages, both at the nominal PfPR0-5; no units.
- MINT prevalence shortfall: under-5 cases per person at the nominal PfPR0-5 / the same at the PfPR0-5 MINT's no-net runs reached (prevYear1-3 mean); no units.
- product: age band × shortfall; no units.
- left over: under-5 cases per person at MINT's reached PfPR0-5 / MINT's `meanCases` (perennial mean); no units.
- observed: our no-net cases / MINT's, mean over the 8 strata (`results/<simulator>/validation_mint_summary.csv`); no units.

How the rest of each observed ratio splits:

- The age band is most of each ratio: 4.65 of 5.6, 2.30 of 2.4, 1.56 of 1.4.
- Simulator vs equilibrium:
  - malariasimple's all-age cases are 1%, 5% and 9% below the equilibrium at the same prevalence. That is why its ratio at 50% is 1.4, not 1.6.
  - malariasimulation's are within -5% to +8% of the equilibrium at each burn-in's own prevalence (perennial strata) and up to 17% above it (seasonal strata at 50%).
  - These are differences between models, not between definitions.
- malariasimulation's ratios are higher than malariasimple's mostly because its burn-ins overshot the targets (11.4% against 10%). That raises under-5 cases by about 19% at 10%, 8% at 30% and 2% at 50%, and all-age cases by about 10% at 10%.
- The left-over factor (×0.95 to ×1.08 across 5-60%) is within plausible calibration and model differences. Candidate causes, none tested:
  - MINT calibrating to 6-59 months rather than 0-5 years. At equilibrium, PfPR 6m-5y is 1.08, 1.06 and 1.03 times PfPR0-5 at 10, 30 and 50%. That fits MINT's shortfall at 10-60% but not at 5%.
  - Seasonality in MINT's "perennial" profile.
  - Three species against the equilibrium's single force of infection.
  - Stochastic noise.
- Seasonal strata cannot be checked with the equilibrium. Our seasonal ratios are like the perennial ones (malariasimple 5.3-5.8, 2.35-2.6 and 1.26-1.31 against perennial 5.4-6.0, 2.3-2.5 and 1.44-1.48), so the same explanation very likely holds. This is not verified.

## Ruled out

- **Treated, detected or reported cases** (×0.416): would give a constant ratio of about 2.4. The observed ratio varies 4-fold with prevalence, and the under-5 definition leaves no room for a further factor of 2.4.
- **Severe cases**: all-age severe incidence at equilibrium is 0.005-0.009 per person per year, 7 to 70 times below MINT's values and nearly flat with prevalence.
- **3-year total rather than annual**: excluded by the casesAverted check above. It would also give a constant factor of 3 in the wrong direction.
- **Per 1,000**: `meanCases` is per person; MINT's per-1,000 column is separate (`casesAvertedPer1000`).
- **Under-5 cases per child under 5**: 0.36, 1.31 and 2.23 per child per year at 10, 30 and 50%, against MINT's 0.06, 0.25 and 0.46.
- **Time window**: both use the 3 years after distribution after a 6-year burn-in. Without nets the runs are at steady state (perennial) or periodic (seasonal), so the window does not matter.
- **Prevalence metric**: both use microscopy, ages 0-5, annual mean before distribution. Only the levels reached differ (above).

## What to change (not changed; for the next validation run)

1. `sim_malariasimulation.R`:23-24.
   - Change: render both bands, `clinical_incidence_rendering_min_ages = c(0, 0)` and `clinical_incidence_rendering_max_ages = c(5, 100) * year`.
   - In `malsim_cases()` (:78-90): add `cases_u5 = sum(n_inc_clinical_0_1825[rows]) / mean(n_age_0_36500[rows]) / years`, under-5 cases per person of all ages per year, and keep the all-age `cases`.
2. `sim_malariasimple.R`:24-25.
   - Change: `clin_inc_rendering_min_ages = c(0, 0)` and `clin_inc_rendering_max_ages = c(5 * year, Inf)`. This gives columns `n_clin_inc_0_1825` and `n_clin_inc_0_Inf`.
   - In `simple_summary()` (:56-58): add `cases_u5 = sum(out$n_clin_inc_0_1825[w]) / human_pop / post_years`.
3. `validate_mint.R`:36-44: compute `cases_none`, effectiveness and reduction from `cases_u5` when comparing with MINT.
   - The age band can also change relative effects. Our reductions exceed MINT's by 0.5-6 points (pyrethroid-only) and 3-9 points (dual-AI), rising with prevalence (`validation_mint_summary.csv`). That pattern is what saturated under-5 incidence at high transmission would produce, but it is untested.
4. Main design: Fig. 5 uses MINT's e(k), which is built on under-5 cases. Whether our curves should use under-5 or all-age cases is a choice to make. Rendering both bands costs nothing.
5. Text that calls MINT's `meanCases` "clinical cases per person per year" should say "clinical cases in children under 5 per person (all ages) per year":
   - `ir_cube_epi_impact/R/net_effectiveness.R`:70-72;
   - the axis label in `R/fig_mint_smoothing.R`:107;
   - `methods_and_captions.md`:12;
   - `pr76_body_v3.md`:23.

## Not part of the validation ratio

The main design reads MINT's levels as PfPR2-10 (MORNING.md). At equilibrium, PfPR2-10 is 1.50, 1.33 and 1.23 times PfPR0-5 at 10, 30 and 50%. So a curve at level L sits at lower transmission than MINT's level L. This is a deliberate mapping choice, unrelated to the case counts.
