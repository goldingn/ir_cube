# Hut-trial model (#75)

The joint model of experimental hut trials and nearby bioassays that gives the killing of pyrethroid-only, PBO and
dual-AI nets against bioassay mortality k, and its use in Fig. 5. The model is described in
`doc/supp_hut_trial_model.md` (figures: `doc/supp_hut_model_figures.md`; k form: `doc/supp_k_form_comparison.md`).
Plans and the decision log: `joint_v5/PLAN.md` (current), `joint_v4/PLAN.md` (data rules up to data_v5).

## Layout and paths

The folders keep the layout of the working folder they were developed in (`~/ir_cube_checks/2026-11-30_epi_impact`,
`dual_ai/` and `mint_sim/`), so earlier stages sit beside the current one. Run scripts from the repository root.
`paths.R` sets the roots: `HUT` (this folder: code and input data) and the output folder (environment variable `HUT_OUT`,
default the working folder, not in git), which holds Stan data, fits, jobs, results, figures and draws in the same
layout (`SV_OUT` = `<HUT_OUT>/dual_ai/share_v1`, `MINT_OUT` = `<HUT_OUT>/mint_sim`). Shell and Python scripts read the
same variables (`HUT_DIR`, `HUT_OUT`).

## Pipeline

1. **Data** (inputs to the model; outputs committed here):
   - extractions: `joint_v2/` (dual-AI and pyrethroid trials, `extract/`), `pbo/`, `va/`, `untreated/` (untreated and
     field-aged arms), `time_points/` (24 h / 72 h counts), `bioassays_all/` (all trial bioassays),
     `churcher2024_dual_ai_data_both_arms.csv`;
   - compilation: `joint_v3/build_data.R` -> `joint_v4/build_data.R` -> `joint_v4/build_data_v5.R` (`data_v5/`, agreed
     rules in `decisions.csv`) -> `joint_v4/build_data_v6.py` (`data_v6/`: arms, trials, bioassays, `changes.csv`);
   - bioassay audit: `bioassay_audit/build_audit.py` (`audit.csv`; `data_v7/` = data_v6 without the bioassays on
     conditioned samples, with the number tested imputed where the source prints none (`impute_n.R`: the IR cube's
     `infer_sample_size()` in `R/functions.R`); `data_v7/nearby_exclusions.csv`: IR cube records never used as nearby bioassays, from the
     sweep in `nearby_sweep/`, see `nearby_duplicates_README.txt`);
   - nearby bioassays: `joint_v4_nearby/build_nearby.R` (IR cube bioassay records within 200 km of each hut site);
   - products: `share_v1/products/product_key.R` (each treated arm's product); survey weights of products within net
     types: `procurement/survey_product_weights.R` (DHS/MIS nets 2017-2022).
2. **Stan data**: `nearby_v2/stage2/export_data.R` (hut data + nearby bioassays at 25 km, +-3 years) ->
   `share_v1/export_data.R` (s0 data sets) -> `share_v1/export_cond.R` (conditional-share data sets) ->
   `share_v1/add_options.R` (option fields and the model variants). Written to `<SV_OUT>/runpod/data/`. The hut data are
   `HUT_DATA` (`paths.R`; default `joint_v4/data_v6`); `share_v1/export_version.sh <data folder> <suffix>` builds the
   current variants from another version under new names without touching the existing data sets (data_v7:
   `f3a_splP_v7`, `f3a_splPD_v7`, `f3a_splPE_v7`, `f3a_splPDE_v7`, 4 Dec 2026).
3. **Fit**: `share_v1/joint_cond.stan` (4 chains, 1000 warm-up + 2000 draws; `share_v1/runpod/pod_fit_cond.R`). On
   RunPod: `share_v1/runpod/launch_cond.sh <job> <model> ...` uploads a job to the network volume, a pod runs
   `pod_run.sh <job>`, `watch_share_job.sh` waits for it; marginal likelihoods (stepping stones, `pod_ss_cond.R`) only with
   `ML=1`. On the box: run `pod_fit_cond.R <model>` in a copy of the job folder, in a memory-capped scope.
4. **Residual diagnostics** (new-trial randomised PITs): `share_v1/pit_hist.R <fit>` (PITs and histograms), then
   `pit_covariates.R` (all residuals against every aspect of the data, KS tests with a min-p familywise threshold;
   `resid_tests.R`), `pit_by24.R` (pyrethroid-only by reporting group; `CROSS=1` pyrethroid x region), `pit_pairs.R`
   (paired 24 h / 72 h residuals; `RAW24=1`, `BYK=1`), `pit_product.R`, `pit_year.R`, `pit_tree.R`; `hut_design.R`
   writes the hut design of each trial used by these.
5. **Figures**: `share_v1/plot_net_types_cond.R <fit>` (curves against the data, hazard figures; `RESID=1` the
   residual version with tests); `pyr_hazard.R` holds the k forms.
6. **Fig. 5**: `share_v1/make_draws_share.R <fit>` (hut mortality draws of pyrethroid-only and dual-AI nets against k)
   -> `mint_sim/` (transmission simulations: `design.R`, `run_malariasimulation.sh`, `emulator.R`; `curves.R <simulator>
   share_spl` gives the effectiveness curves and break-even k from the draws) -> `R/fig_ento_epi_impact.R` on branch
   `sim-curves` (worktree `~/Dropbox/github/ir_cube_sim_curves`), which renders `figures/epi_impact_sim_*.png` from the
   curves in `<MINT_OUT>/results`.

## Current model and fits (4 Dec 2026)

Base `f3a_splP`: spline k form, aged-net effect linear in net age, trial effect on the 24 h share, ℓ_D free, product
random effect on the pyrethroid hazard. Variants in progress: `f3a_splPY` (+ pyrethroid fixed effect), `f3a_splPD`
(Dirichlet-multinomial counts; done), `f3a_splPYD` (both). `f3a_splPM` (exact 24 h marginal) was stopped as too slow.
Remaining misfit and the diagnosis so far: `joint_v5/PLAN.md`.

## Earlier stages and exploratory scripts

Kept for the record; not needed to run the pipeline above: `joint_v3/`, most of `joint_v4/` (scenario models, draws),
`joint_v5/fit.R`, `joint_v4_nearby/` fits, `nearby_v2/` stage 1, and in `share_v1/`: `analyse*.R`, `arm_ll_compare.R`,
`d0_drivers.R`, `export_data.R`, `exposure_by_reporting.R`, `pit_dose.R`, `plot_forms.R`, `plot_kform_panels.R`,
`plot_ratio.R`, `recover_delta.R`, `resid_hut.R`, `uncert_mock.R`, `joint_share.stan`, `runpod/launch.sh`, `pod_fit.R`,
`pod_ss.R`, `watch_job.sh`, `watch_nsmooth.sh`. Their R paths point at this folder and the output folder; superseded shell
launchers (`share_v1/runpod/launch.sh`, `nearby_v2/**/runpod/*.sh`, `*/run_queue.sh`) still hold working-folder paths.

## Not in the repository

- Outputs: Stan data, fits, jobs, draws, results, figures (output folder; see above).
- The IR cube export the nearby-duplicate sweep reads (`bioassay_audit/nearby_sweep/ircube_all.csv`): licensed; in
  the working folder.
- Papers, publisher XML and full texts, digitised figure images (`bioassays_all/digitised/*.png`, review page PDFs):
  copyright; in the working folder under the same paths (`*/lit/`, `review_artifact/pdf/`, `review_artifact/build/xml/`).
- Raw procurement and survey files (`procurement/raw/`: Global Fund PQR export) and the IR cube bioassay records
  (`joint_v4_nearby/nearby/records.csv`, derived from the IR cube bioassay data): licensed; in the working folder.
- Nash et al. database derivatives used by `hut_design.R` and the review page build (`churcher_check/`), and Churcher et
  al. 2024 source sheets: in the working folder.
- RunPod S3 credentials: never in the repository; `share_v1/runpod/s3.sh` uses the AWS CLI profile `runpod` (an S3 API
  key from the RunPod console) in `~/.aws`.

## Review page

`review_artifact/`: the EHT data review page (private artifact) built from the extractions and data_v6
(`build/build_data.py`, `build/assemble.py`; `DB_LAYOUT.md` describes the page's review database).
