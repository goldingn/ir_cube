# Drafts for the paper and supplement: index (6 Dec 2026)

All draft text for the paper and supplement lives in this folder. An agent compiling `supp.qmd` should read these.
Status says whether the text matches the code on branch `epi-impact-final` and the final run (logs in `HUT_OUT/logs`, default `~/ir_cube_checks/hut_model_final/logs`).

| File | Content | Status |
|---|---|---|
| `supp_epi_impact_methods_captions.md` | Fig. 5 methods (effectiveness, regions, prevalence, break-even, panels, maps, uncertainty, sensitivity), captions of the single-map and two-map figures and of the sensitivity figure (`tornado.png`), numbers for the text | Current (6 Dec). Pending: which figure is Fig. 5 |
| `supp_net_simulation_draft.md` | The transmission simulations: malariasimulation settings, net retention, nets from the hut model, insecticidal decay, design, emulator, effectiveness curves and k*; captions of `curves_<region>.png` and `emulator_validation.png` | Current (6 Dec). Pending: rₙₘ 0.619 against the final fit's 0.640; reference for the PMI durability cohorts |
| `supp_hut_trial_model.md` | Hut-trial model of killing, blood feeding and entry, with bioassays (likelihood, hazards, resistance scalings, bioassay model, priors, checks, probabilities for malariasimulation) | Current (6 Dec). Data text for the outcome extraction still to be written |
| `supp_hut_model_figures.md` | Captions and methods text of the hut-model figures made by `analysis/hut_model/checks/` (fit, population deviation, resistance, age, net composition, prior against posterior, check panel) | Current (6 Dec) |
| `supp_k_form_comparison.md` | Comparison of the pyrethroid k forms (spline, linear, Churcher et al. 2024 fixed and refitted) by marginal likelihood (mortality only, PBO arms excluded); figure `kform_panels.png` | Current (6 Dec): spline 99.1% |
| `malsim_calibration_review.md` | Which malariasimulation parameters were calibrated to what (human model fitted without nets; vector parameters from entomology), consequences for swapping in hut-derived feeding/repelling, draft methods caveat | Background review (5 Dec); for methods and discussion |
| `two_stage_supplement_captions.md`, `cv_figure_captions.md` | IR cube two-stage model and CV captions | From earlier milestones |
| `two_stage_plan.md`, `cv_run_plan.md` | Plans, not supplement text | Not for the supplement |

Pending text: the rule for nearby bioassays that duplicate the trials' own (`analysis/hut_model/data/decisions/nearby_own_matches.csv` and `nearby_exclusions.csv`; rules in `analysis/hut_model/data/build_nearby.R`), for the bioassay section of `supp_hut_trial_model.md`.
