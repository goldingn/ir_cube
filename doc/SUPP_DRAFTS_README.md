# Drafts for the paper and supplement: index (3 Dec 2026)

All draft text for the paper and supplement lives in this folder. An agent compiling `supp.qmd` should read these.
Status says whether the text matches the current model.

| File | Content | Status |
|---|---|---|
| `supp_epi_impact_methods_captions.md` | Fig. 5 methods and captions; effectiveness and MINT smoothing supplementary figures | Current (30 Nov); check numbers against PR #76 |
| `supp_hut_trial_model.md` | Hut-trial model of net killing (likelihood, conditional 24/72 h share, hazards, bioassay model, priors) | Current (3 Dec): conditional-share model; form of g(k) and its priors marked pending until the data_v7 comparison |
| `supp_hut_model_figures.md` | Captions and methods text for the hut-model figure set (fit, population deviation, behaviour, ratio) | Current layout; fit not final |
| `supp_k_form_comparison.md` | Comparison of the pyrethroid k forms (spline, power, linear) and Churcher et al. (2024) fixed, by marginal likelihood (PBO arms excluded); figure `kform_panels` | Current methods (3 Dec); weights [x] pending the data_v7 fits |
| `malsim_calibration_review.md` | Which malariasimulation parameters were calibrated to what (human model fitted without nets; vector parameters from entomology), consequences for swapping in hut-derived feeding/repelling, draft methods caveat | Background review (5 Dec); for methods and discussion |
| `two_stage_supplement_captions.md`, `cv_figure_captions.md` | IR cube two-stage model and CV captions | From earlier milestones |
| `two_stage_plan.md`, `cv_run_plan.md` | Plans, not supplement text | Not for the supplement |

Pending text: the bioassay exclusion rules (nearby duplicates: `bioassay_audit/data_v7/nearby_exclusions.csv` and README); the bioassay exclusion rule (tests on mosquitoes conditioned on another exposure, e.g. hut survivors,
removed; audit in `~/ir_cube_checks/2026-11-30_epi_impact/dual_ai/bioassay_audit/`).
