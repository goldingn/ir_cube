# malariasimulation: what was calibrated to what, and what it means for our net parameters (5 Dec 2026)

Background review for the methods section and discussion (not supplement text as is). Question: our hazard model
gives much higher feeding success through nets (and less repelling) than Churcher et al.'s (2024) mapping from hut mortality
to malariasimulation's per-attempt probabilities (killed dn, repelled rn, fed sn = 1 - dn - rn). Could other
malariasimulation parameters have been calibrated to epidemiological data under the default net assumptions, so that
swapping in our values has unintended consequences?

The sources are open access; the exact quotes and page and table locations behind this summary are kept with the
working notes, outside the repository.

## Answer

Nothing in malariasimulation was fitted with nets in the model, so the default net parameters cannot have pushed other
parameters up or down. Swapping in our feeding and repelling values does not conflict with any calibration. What we
give up is that Churcher et al.'s (2024) net parameterisation has been compared with cluster-randomised trial (RCT) outcomes and ours
has not. In our pipeline, higher feeding success does not change the EIR inferred for a given PfPR2-10; it changes only
the dynamics after the campaign, and the ratio of cases averted between net types is not invariant to that change.

## 1. Human model: fitted to epidemiological data, with no interventions in the model

Fitted by MCMC on the non-seasonal equilibrium, each site's EIR a free parameter with its prior centred on the measured
EIR. Griffin et al. 2010, Protocol S3: "Model fitting was undertaken conditional on the EIR in the location and thus was
not used to estimate vector parameters directly."

| Parameters | Fitted to | Source |
|---|---|---|
| b0, ib0, kb, ub; phi0, phi1, ic0, kc, uc; d1, id0, kd, ud, ad, fd0, gammad; pcm, rm; du | Age-prevalence (microscopy and PCR) at sites incl. Garki; clinical incidence at 23 sites in 14 studies, 1990-2005 | Griffin et al. 2014 Nat Commun, SI Table 1 |
| cd, cu, gamma1 | Direct mosquito feeding on population samples (Bonnet 2003, Boudin 1993, Githeko 1992) | Griffin et al. 2014 SI, "Model likelihood" |
| theta0, theta1, iv0, kv, uv, pvm, rvm, fv0, av, gammav | Severe cases by age (NE Tanzania hospitals, 9 sites; 9 other African sites compiled by Marsh & Snow), other parameters fixed at the 2014 values | Griffin et al. 2015 Proc B, ESM Table S3 |
| da, dd, dt, sigma^2, rho, a0, immunity decay rates | Fixed from literature (sigma^2 fitted in 2010, fixed at 1.67 in 2014) | Griffin et al. 2014 SI |

- The package's `parameter_draws_pf` holds only these 32 human parameters; the package cites Griffin et al. 2014; PR
  #219 says the draws "are not linked to the fitting code or directly reproducible".
- None of the fitting papers mentions nets at their sites: any net use there was absorbed into each site's fitted EIR.

## 2. Vector model: not fitted to epidemiological data

| Parameter | malariasimulation value | Source | Fitted to epi data? |
|---|---|---|---|
| `mum` (mosquito death rate) | 0.132 (gambiae, arabiensis), 0.112 (funestus) per day | Griffin et al. 2010 Table S3.3: mean life expectancy 7.6 / 7.6 / 8.9 days; literature parous-rate and survival studies | No ("Parameters for Anopheles vectors were not fitted apart from the emergence rate over calendar time"). White et al. 2011 fitted an adult death rate to Garki catches (0.096) but malariasimulation does not use it |
| `blood_meal_rates` | 1/3 per day | Griffin et al. 2010 Table S3.3; Griffin et al. 2016 appendix Table S2 ("Mean time between bites in humans 3 days") | No |
| `foraging_time` | 0.69 days | Griffin et al. 2010 Table S3.3 gives 0.68 (Killeen & Smith 2007); source of 0.69 not found | No |
| `Q0` (human blood index) | 0.92 / 0.71 / 0.94 (gambiae / arabiensis / funestus) | Griffin et al. 2010 Table S3.3, field human blood index studies | No |
| `phi_bednets` (share of bites in bed) | 0.85 / 0.80 / 0.78 | Sherrard-Smith et al. 2019 PNAS Table 1, medians of mosquito hourly biting x human location data | No (medians of field data) |
| `phi_indoors` | 0.90 / 0.86 / 0.87 | Same | No |
| `dem` (extrinsic incubation) | 10 days | Griffin et al. 2010 Table S3.3 (Gu 2003) | No |
| `del`, `dl`, `dpl`, `me`, `ml`, `mup`, `beta`, `gamma` (larval) | 6.64, 3.72, 0.643 d; 0.0338, 0.0348, 0.249 per day; 21.2 eggs/day; 13.25 | White et al. 2011 Parasit Vectors Table 1, posterior medians | Fitted to ENTOMOLOGICAL data (adult catches and rainfall in 8 Garki villages), not epidemiological |
| `rnm` (minimum repelling of a net) | 0.24 | Griffin et al. 2010 Table S3.4, hut data for an untreated net with 6 holes (Curtis 1996, Lines 1987) | No. Griffin et al. used 0.10 for An. arabiensis; malariasimulation's example uses 0.24 for every species |
| kp0 (feeding probability with no net, Churcher et al.'s (2024) chain) | 0.699 | Churcher et al. 2024 (Lines 1987, Curtis 1996, Mathenge 2001) | No |

Citation note: malariasimulation's `SetSpecies` vignette credits the species defaults to Sherrard-Smith et al. 2018;
the code (`R/vector_parameters.R`) gives the actual sources, Griffin et al. 2010 (Q0) and Sherrard-Smith et al. 2019
(phi). Sherrard-Smith et al. 2018 itself used the older Griffin 2010 bite-location values.

## 3. Where net parameters did enter a calibration (neither re-estimated anything we use)

1. Calibrations of transmission intensity only: mosquito carrying capacity or baseline EIR fitted to MAP prevalence
   with historical nets in the model (Griffin et al. 2016 Lancet Infect Dis; Walker et al. 2016 Lancet Glob Health;
   Winskill et al. 2017; mrc-ide site files). Griffin 2016 appendix 3.3: K0 varied "until a value of K0 which gives
   the desired prevalence in 2010 is found"; bionomics only sampled for uncertainty.
2. RCT comparisons: each arm's mosquito density fitted to baseline prevalence with pre-trial nets in the model, net use
   fitted to the trial's surveys, then predicted forward:
   - Sherrard-Smith et al. 2018 Nat Commun (IRS trials; LLINs in all arms; only abundance fitted).
   - Sherrard-Smith et al. 2022 Lancet Planet Health (Muleba and LLINEUP PBO trials): prevalence R^2 0.95; PBO effect
     observed vs predicted Tanzania 32.0% vs 18.2%, Uganda 20.1% vs 29.7%.
   - Sherrard-Smith et al. 2022 Nat Commun (13 trials): chose one of six hut parameterisations by fit to those trials
     (model selection, not estimation; efficacy-vs-control adjusted R^2 0.61-0.67 across the six, i.e. the trials
     discriminate weakly).
   - Churcher et al. 2024 Lancet Glob Health 12:e1973: Tanzania incidence reduction predicted 52%, observed 50%; Benin
     predicted 74% (95% CrI 26-94), observed 36% (17-50).
   No paper fitted a net-effect scaling factor to trial outcomes. Churcher et al. 2016 eLife: "We are currently unaware
   of any published data with sufficient information to test the model against".

## 4. Consequences for our ratio of cases averted

EIR is unchanged in our pipeline (checked in the code): `set_equilibrium()` calls `human_equilibrium(EIR, ft, ...)`
with no intervention argument, `equilibrium_total_M()` has no net terms, the burn-in has no nets and pre-campaign
prevalence P0 is read the day before distribution. So the EIR-to-P0 map and mosquito density do not depend on dn0, rn0
or rnm. Net parameters only change the dynamics after the campaign.

With C0, Cd, Cp the cases over 3 years with no campaign, a dual-AI campaign and a pyrethroid-only campaign, the ratio
R(P0) = (C0 - Cd) / (C0 - Cp):
- Cancels exactly: any common multiplier on cases (case detection, population size); the shared baseline (EIR, mosquito
  density, seasonality).
- Does not cancel: the shape of cases against post-campaign transmission (immunity, infectiousness), because the two
  nets end at different EIRs. A common shrinkage of both net effects moves R towards the linear ratio: up at high P0
  (cases averted concave, immunity saturates), down at low P0 (convex near the threshold). Unequal shrinkage also moves
  it: the share of feeding attempts eventually blocked, 1 - s/(1 - r), at 50% bioassay mortality is 0.44
  (pyrethroid-only) and 0.82 (dual-AI) from our fitted relations (ratio 1.86) against 0.61 and 0.94 from Churcher et al.'s
  (2024) mapping of our hut mortality (ratio 1.54); illustrative only (no community effects). Less repelling also weakens the
  community effect through longer foraging, for both nets.

## 5. Recalibration and published sensitivity

- A human-model refit is not needed: nets never entered it. (If ever wanted: mrc-ide/malariaModelFit has the Griffin
  2014 data and a 2020 re-implementation; the mosquito-feeding data and original C code are not public; weeks of work.)
- No one-at-a-time or variance-based sensitivity analysis of dn0, rn0, rnm, gamman, kp0 or phi_bednets was found;
  published work propagates net-parameter uncertainty only (Churcher 2016 posterior draws; Sherrard-Smith 2022 min/max;
  Churcher 2024 binomial vs beta-binomial; MINT ITN/IRS uncertainty; Glover 2026 eLife covers net use and retention).
- Cheapest informative check: our break-even under both parameterisations (Churcher et al.'s (2024) mapping vs our fitted relations)
  in our own pipeline; shows how much the conclusion moves, not which is right. (An RCT re-prediction is possible with
  public code, IsaacStopard/RCT_prediction and Mosq-Net-Efficacy/validation, but has little power.)

## Suggested methods caveat (draft)

> malariasimulation's human infection, immunity and infectiousness parameters were estimated by fitting an equilibrium
> model to age-stratified prevalence, incidence and mosquito-feeding data conditional on site-specific EIR (Griffin et
> al. 2010, 2014, 2015). Its vector parameters come from entomological studies, so no net parameters entered these
> fits, and in our simulations transmission intensity is set before any nets are deployed. Replacing the net
> parameters therefore does not conflict with the model's calibration. However, the net parameterisation of Churcher et al. (2024) has
> been compared with cluster-randomised trial outcomes (Sherrard-Smith et al. 2022; Churcher et al. 2024) while our
> hut-derived feeding and repelling probabilities have not, and because cases averted respond nonlinearly to
> transmission reduction, the ratio of cases averted between net types depends on the absolute net effects as well as
> on their difference.
