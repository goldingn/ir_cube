# Drafts for the paper and supplement: index

Draft text for the paper and supplement. An agent compiling `supp.qmd` should read these.

| File | Content |
|---|---|
| `supp_epi_impact_methods_captions.md` | Fig. 5 methods (effectiveness, regions, prevalence, break-even, panels, maps, uncertainty, sensitivity), captions of the single-map figure and of the supplement's two-map and sensitivity figures (`figures/epi_impact/epi_impact_pinned.png`, `tornado.png`, `sensitivity_dual_decay_map.png`, `sensitivity_churcher_nets_map.png`), numbers for the text |
| `supp_net_simulation_draft.md` | The transmission simulations: malariasimulation settings, net retention, nets from the hazard model, insecticidal decay, design, emulator, effectiveness curves and k*; captions of `figures/epi_impact/emulator_validation.png` (`R/net_sim_emulator.R`) and `figures/epi_impact/net_decay.png` (`R/fig_epi_impact_supplement.R net_decay`) |
| `supp_hut_trial_model.md` | Hazard model of killing, blood feeding and entry in hut trials, with bioassays (likelihood, hazards, resistance scalings, bioassay model, priors, checks, probabilities for malariasimulation) |
| `supp_hut_model_figures.md` | Captions and methods text of the hazard-model figures made by the `R/fig_hut_*.R` scripts (fit, population deviation, resistance, age, net composition, prior against posterior, check panel); figures in `figures/hut_model/` |
| `supp_net_composition_comparison.md` | Methods of the comparison of net composition with Churcher et al. (2024) (`net_composition_vs_churcher.png`): how each row is built, malariasimulation's classes and decay |
| `supp_k_form_comparison.md` | Comparison of the five pyrethroid k forms (spline, linear, Churcher et al. 2024 fixed and refitted, and Churcher et al.'s model with Nash et al. 2021's logistic) by marginal likelihood (mortality only, PBO arms excluded); figure `kform_panels.png` |
| `malsim_calibration_review.md` | Which malariasimulation parameters were calibrated to what, and the consequences of using the hazard model's feeding and repelling; background for the methods and discussion |
| `two_stage_supplement_captions.md`, `cv_figure_captions.md` | IR cube two-stage model and cross-validation captions |
| `two_stage_plan.md`, `cv_run_plan.md` | Plans, not supplement text |
| `hut_model_pipeline.md`, `hut_model_data_fields.md` | How to run the hazard model and the simulations behind Fig. 5 (scripts, stages, outputs), and the model data's fields; not supplement text |
| `hut_model_pipeline.md`, `hut_model_data_fields.md` | How to run the hazard model and the simulations behind Fig. 5 (scripts, stages, outputs); the model data's fields. Not supplement text |

Still to write: the outcome extraction (`supp_hut_trial_model.md`, data); the rule for nearby bioassays that duplicate the trials' own (`data/raw/hut_trials/decisions/nearby_own_matches.csv` and `nearby_exclusions.csv`; rules in `R/prep_hut_data.R`, stage `nearby`), for its bioassay section.
