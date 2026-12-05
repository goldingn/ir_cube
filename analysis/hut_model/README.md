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
layout (`SV_OUT` = `<HUT_OUT>/dual_ai/share_v1`, `FEED_OUT` = `<HUT_OUT>/dual_ai/feeding`, `MINT_OUT` =
`<HUT_OUT>/mint_sim`; other folders write to `<HUT_OUT>/dual_ai/<folder>`). Shell and Python scripts read the same
variables (`HUT_DIR`, `HUT_OUT`).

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
4. **Residual diagnostics** (new-trial randomised PITs): `share_v1/pit_hist.R <fit>` (PITs and histograms; `SEED` for
   Monte Carlo replicates), then
   `pit_covariates.R` (all residuals against every aspect of the data, KS tests with a min-p familywise threshold;
   `resid_tests.R`), `pit_by24.R` (pyrethroid-only by reporting group; `CROSS=1` pyrethroid x region), `pit_pairs.R`
   (paired 24 h / 72 h residuals; `RAW24=1`, `BYK=1`), `pit_product.R`, `pit_year.R`, `pit_tree.R`, `pit_trial.R`,
   `pit_species.R`, `pit_share_type.R`, `pit_fitnew.R`; `hut_design.R` writes the hut design of each trial used by these;
   `fit_data.R` gives each fit's data tables (data_v6, data_v7 or data_v7nn by the fit's name). Effect tables:
   `trial_effects.R`, `product_effects.R`, `forest_effects.R`, `era_split.R` (the era term's split year).
5. **Feeding, entering and exiting** (`feeding/`, 5 Dec 2026; decisions and fits in `feeding/NOTES.md`): hut outcomes
   extracted for every data_v7 arm (`extract/group_<k>_*.csv`, brief `extract/BRIEF.txt`, the extraction scripts in
   `extract/tmp_g*/`), merged by `R/merge_extract.py` into `data/arms_outcomes.csv`, experiment blocks `R/make_blocks.py`
   (`data/blocks.csv`); Stan data `R/build_data.R` and `R/build_*.R` (one per variant; `R/beh_defaults.R` adds the
   default-off fields), `data/data_v7nn/` (data_v7 plus the no-net arms, `R/build_nn.R`). The likelihoods are switches in
   `share_v1/joint_cond.stan` (default off); `stan/` holds the model as it was for each variant's fit, and
   `R/check_*.R` the switch-off identity checks. Fit on the box: `R/fit_feed.R <name>`. Diagnostics: `R/pit_beh.R`,
   `R/pit_beh_tests.R`, `R/pit_hist.R`, `R/pit_cov_seed.R` (`R/run_post.sh <fit>` runs the battery),
   `R/region_resid_plot.R`, `R/region_re.R`, `R/g_region.R`, `R/rho_or.R`, `R/k_resid.R`, `R/pbo_diag.R`, `R/trace.R`,
   `R/compare_params.R`, `R/compare_verdicts.R`; net probabilities and figures: `R/dn0_*.R`, `R/deter_compare.R`,
   `R/plot_net_probabilities.R`, `R/plot_net_composition.R`.
6. **Figures**: `share_v1/plot_net_types_cond.R <fit>` (curves against the data, hazard figures; `RESID=1` the
   residual version with tests); `pyr_hazard.R` holds the k forms.
7. **Fig. 5**: `share_v1/make_draws_share.R <fit>` (hut mortality draws of pyrethroid-only and dual-AI nets against k)
   -> `mint_sim/` (transmission simulations: `design.R`, `run_malariasimulation.sh`, `emulator.R`; `curves.R <simulator>
   share_spl` gives the effectiveness curves and break-even k from the draws) -> `R/fig_ento_epi_impact.R` on branch
   `sim-curves` (worktree `~/Dropbox/github/ir_cube_sim_curves`), which renders `figures/epi_impact_sim_*.png` from the
   curves in `<MINT_OUT>/results`. Later designs: `mint_sim/design_v2.R` ... `design_v5.R` (fifth: nets as dn0, rn0 from
   the feeding model), `emulator_v2.R`, `emulator_v5.R` (check: `emulator_v5_check.R`), `curves_v2.R`, `curves_v5.R`, net draws `make_net_draws.R`,
   `make_net_draws_v5.R`; box launchers `run_design.sh`, `run_v3.sh`. RunPod runs (`mint_sim/runpod_v2/`):
   `job_template.sh` (one job per pod; `jobs/<name>/job.sh` and `queue.txt` are the jobs as run), `pod_run.sh` (pod start
   command), `watch_v2.sh`, `fetch_v2.sh`, `fetch_v5.sh`; the pods read a copy of this folder staged on the network volume
   (`/workspace/mint_v2/code/hut_model`) and the R library tarball, staged by hand. Fig. 5 supporting panels
   (`fig5_v2/`): sensitivity tornado `tornado_v5.R` (plots `tornado3_plot.R`, `tornado_pinned_plot.R`; earlier
   `tornado_plot_swing.R`, and the second-design `tornado.R`, `tornado_plot.R`, archived), `ratio_panel.R` (run from the sim-curves checkout), `emulator_year.R`, `explain.R`; scenario engine and bias review of the curves:
   `review_bias/` (`engine.R`, `run*.R`, `decay_variant.R`; `extract_cache.R` reads the Fig. 5 cache in the sim-curves
   worktree, `FIG5_WORKTREE`; findings in `REVIEW.md`).
8. **Simulation inputs** (findings in each folder's notes): net age and insecticidal decay of nets in the field
   (`net_age/`: PMI durability-monitoring cohorts from `data/raw/durability`, MITN half-lives digitised from Tan et al.
   2026 SI Fig. 4, `decay/decay.R` the decay fits used by the designs; `SIM_ALIGNMENT.md`), net retention curves
   (`net_retention/`), break-even ratio in the literature and the MINT tables (`breakeven_lit/scripts/`, MINT tables in
   `data/raw/mint_zenodo_8344312`), Churcher et al. 2024's chain from hut outcomes to malariasimulation parameters
   (`churcher_chain/`, `README.txt`), and the replication of Nash et al. 2021 and Churcher et al. 2024/2016 bioassay-hut
   fits (`nash_replicate/`, `report.md`; `scripts/nash_fig1_panels.R` gives the Nash comparison of the net-composition
   figure). These read third-party code and data kept in the working folder (`HUT_CHECKS`: the Mosq-Net-Efficacy clone,
   the Churcher et al. 2024 run folder with its Part 1 scripts, journal supplements).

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
Also for the record: `share_v1/sampler/` (sampler tuning of 4 Dec, `NOTES.md`; adopted into `joint_cond.stan`; models
in `models/`, `b0_baseline.stan` = the model the baseline job ran; its scripts read relative paths and run in
`<SV_OUT>/sampler`), `share_v1/tnet/` (exploratory overall net-decay fit), `share_resid/` (24/72 h split from residuals,
2 Dec), `time_points/design_history/` (holding-time literature review: `REPORT.md`; scripts run in
`<HUT_OUT>/time_points/design_history`).

Archived snapshots (copied 5 Dec 2026, not rerun since; files that hold working-folder paths say so in a header comment
and keep their original paths): the first look at Churcher et al.'s dual-AI data (`early_30nov/`, the loose scripts of
the working folder's `dual_ai/`), earlier model stages and searches (`joint/`, the rest of `joint_v2/` and `joint_v3/`,
`joint_v4/background/` and `delayed/`, `joint_v4_greta/` and `joint_v5_nearby/` with their RunPod jobs, `joint_v4_nearby/scratch/`,
`joint_v5/` runpod and plotting scripts, `nearby_v2/stage2/e_test/` and the job scripts of its pod runs (`nearby_v2/stage2/jobs/`), `nearby_smooth/`, `late_deaths/`, `form_choice/`),
data and literature work (`durability/`, `citn/`, `hut_genotypes/`, `net_dosing/`, literature search scripts in
`pbo/lit/search/`, `va/` and `lit/` (Europe PMC search helpers), `time_points/holding_review/`), checks of published work (`churcher_check/`, `irc_check/`,
`nash_refit/`) and simulation scoping (`mint_rerun/` benchmarks, `mint_noise/`, `fig5draws_runpod/`, `prevalence/`). Their
third-party repositories, papers and outputs stay in the working folder.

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
- Third-party code, papers and full texts used by the later folders: the Mosq-Net-Efficacy clone and the Churcher et al.
  2024 run folder (`nash_replicate/`), journal supplements, paper full texts read for the hut-outcome extraction
  (`feeding/extract/tmp_g*/*.txt`) and the literature reviews (`*/sources/`, `time_points/design_history/lit*/`), and
  the Nash et al. / Churcher et al. compilations (`feeding/compilations/`): in the working folder under the same paths.
- RunPod S3 credentials: never in the repository; `share_v1/runpod/s3.sh` uses the AWS CLI profile `runpod` (an S3 API
  key from the RunPod console) in `~/.aws`.

## Review page

`review_artifact/`: the EHT data review page (private artifact) built from the extractions and data_v6
(`build/build_data.py`, `build/assemble.py`; `DB_LAYOUT.md` describes the page's review database).
