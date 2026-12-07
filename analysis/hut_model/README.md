# Hazard model of the hut trials, and Fig. 5 (#75)

The joint model of experimental hut trials and the bioassays of their mosquitoes, which gives the killing, feeding
and entry of pyrethroid-only, PBO and dual-AI nets against bioassay mortality k, and the transmission simulations
that turn it into Fig. 5. The model is described in `doc/supp_hut_trial_model.md`, its figures in
`doc/supp_hut_model_figures.md` (the comparison of net composition with Churcher et al.'s (2024) in
`doc/supp_net_composition_comparison.md`), the comparison of k forms in `doc/supp_k_form_comparison.md`, and the
simulations in `doc/supp_net_simulation_draft.md`.

Run every script from the repository root, with the environment variable `HUT_OUT` set: `paths.R` stops if it is not.
`paths.R` sets `HUT` (this folder), `HUT_OUT` (large outputs, not in git: model data, fits, marginal likelihoods,
simulations, and the tables one step passes to the next, in `HUT_OUT/results` and `HUT_OUT/fig5`), `FIGS` (the
supplement's hazard-model figures, in git: `figures/hut_model/`) and `STATS` (the statistics and logs the documents quote,
not in git: `outputs/hut_model/`). `write_step()` writes a table passed between steps to `HUT_OUT` and a copy to
`outputs/` for the documents; the next step reads it from `HUT_OUT` (`step_file()`). The fits are `final` (the
final model) and the five k-form fits in `KFORM_FITS`. Run R jobs in a memory-capped scope (`systemd-run --user
--scope -p MemoryMax=...`).

## 1. Data (`data/`)

Inputs: the tables extracted from the trial reports (`extraction/`, with the feeding and entry counts in
`extraction/feeding/`), the decisions taken on them (`decisions/`), the product index, survey weights of products
within net types, Churcher et al.'s (2024) medians (`churcher_scenario.csv`), and their net parameter tables and
outcome stacks (`churcher2024/`). `FIELDS.md` lists the model data fields.

1. `build_tables.R`: trials, arms, bioassays, products, and feeding and entry counts -> `HUT_OUT/model_data/tables/`.
2. `build_nearby.R`: the nearby IR cube bioassays (within 25 km and 3 years of each hut site) -> `tables/nearby.csv`.
3. `build_model_data.R`: the model data of the final fit and the k-form fits -> `HUT_OUT/model_data/<fit>.rds`.

`survey_product_weights.R` writes `survey_product_weights.csv` from the DHS/MIS survey nets.

## 2. Model (`model/`)

The model is in greta: `hut_model.R` (`hut_model(d)`), with `greta_extensions.R` (the beta-binomial with an
intra-class correlation, the negative binomial on the log scale and the B-spline basis as greta operations). Its one
choice is the k form (`k_form`: spline, linear, Churcher et al. fixed or refitted, Nash et al. logistic), for the
k-form comparison; feeding and entry drop out of fits whose data have no such counts. `fit_model.R` samples it with
greta's `hmc()` (4 chains, 1000 warm-up iterations, 30-60 leapfrog steps, a few variables started near the posterior)
and collects the saved fit. The scripts start
greta through the repository's `R/greta_setup.R` (`start_greta()`).

- `Rscript analysis/hut_model/model/fit.R <fit>` (2000 draws per chain) -> `HUT_OUT/fits/<fit>.rds`.
- Stepping-stone marginal likelihood: `Rscript analysis/hut_model/model/stepping_stones.R <fit> <k>` for each of the
  20 power posteriors at t = ((k - 1)/20)^3 (600 draws per chain), then `stepping_stones.R <fit>` to sum them ->
  `HUT_OUT/ml/<fit>.csv`.
- On RunPod: `RUNPOD_VOLUME=<volume id> analysis/hut_model/model/launch_runpod.sh <job> <fit> ...` packages a job of
  fits (with `ML=1`, each with its stepping-stone rungs) on the network volume; the pod's start command is
  `bash /workspace/hut_model/pod_run.sh /workspace/hut_model/jobs/<job>` (`runpod/pod_run.sh`), which runs the job's
  copy of `runpod/fit_job.sh`, and `runpod/s3.sh` fetches the results. A fit or rung needs about 2.4 cores; the pod runs one per 3 vCPUs at a time.
- `kform_evidence.R`: the k-form evidence table (log marginal likelihoods, differences, posterior model
  probabilities) -> `HUT_OUT/results/kform_evidence.csv`.

## 3. Checks and supplement figures (`checks/`)

`bash analysis/hut_model/checks/run_checks.sh` runs, in order (about 45 minutes):

1. `psis_pit.R`, then `loo_integrated.R`: leave-one-out PITs of every count, by PSIS where Pareto k <= 0.7 and by
   integrated leave-one-out elsewhere.
2. `check_panel.R`: new-trial posterior predictive checks: 51 primary tests with a familywise min-p threshold and 355
   exploratory tests, with thresholds calibrated on 500 simulated datasets. Figures: `plot_check_panel.R` (grids of the
   primary and of the exploratory tests).
3. `plot_prior_post.R` (prior against posterior), `plot_fit.R` (fit, population deviation, resistance and age
   figures), `plot_net_composition.R` (composition of feeding attempts against k and net age),
   `plot_net_composition_churcher.R` (against Churcher et al. 2024, after `simulation/net_draws.R east`).
4. `model/kform_evidence.R` and `plot_kform_panels.R`: the k-form comparison.

Outputs: figures in `figures/hut_model/` (PNG; listed in `doc/supp_hut_model_figures.md`), statistics and each
script's log in `outputs/hut_model/`; the PITs, the check panel's tests and the k-form evidence, which later steps read,
in `HUT_OUT/results/`. `checks/R/model_sim.R` holds the model in R for simulation, and the count statistics, count
simulations and PIT summaries the checks share; `checks/R/composition.R` the helpers of the two composition figures.

## 4. Simulations and Fig. 5 (`simulation/`)

`settings.R` holds every simulation setting, with its source.

- The simulations (malariasimulation): `design.R` writes the design; `run_burn_in.R` (with `malariasimulation.R`)
  runs one burn-in and its branches. They were run on three RunPod pods (`runpod/job.sh`, which also says how the
  pods' R library is built; `runpod/fetch.sh` copies the results to `HUT_OUT/sim`). `retention.R` fits the net
  retention the simulations use.
- `net_draws.R` (for each region, east and west) makes the nets from the hut model, before `design.R`, which takes
  the history's nets from them.
- `bash analysis/hut_model/simulation/run_fig5.sh` then runs: `emulator.R`; `curves.R` for each region, with the
  emulator's curves in `emulator_curves.R`; `plot_net_decay.R` (the decay of the nets
  against its approximation for malariasimulation); `ratio_panel.R`; `plot_ratio_churcher.R` (Fig. 5's ratio panel on
  its own, with the ratio under Churcher et al.'s nets dashed); `R/fig_ento_epi_impact.R`, which writes Fig. 5
  (one map) and the two-map figure; `tornado.R`; and `sensitivity_maps.R`. Figures: `figures/epi_impact.png`
  (Fig. 5) and `figures/epi_impact/` (`epi_impact_pinned.png`, `tornado.png`, `sensitivity_dual_decay_map.png`,
  `sensitivity_churcher_nets_map.png`, `ratio_churcher_nets.png`, `emulator_validation.png`, `net_decay.png`); the
  logs and tables
  the docs quote: `outputs/epi_impact/`; the large intermediates: `HUT_OUT/sim`, `HUT_OUT/fig5`. The break-even and the maps' classes are in `R/net_effectiveness.R`; the maps' probabilities, class shares and map panel, which Fig. 5, `tornado.R` and `sensitivity_maps.R` share, in `R/cost_effective_maps.R`.

## Shared helpers (`R/`)

`tables.R` (`hut_tables()`: the data tables of the final fit), `spline.R` (the spline basis of the k form),
`draws.R` (`read_fit()`, `read_draws()`: a fit and its posterior draws; `product_nu()`, `net_type_products()`: the
product effects and survey weights of a net type's products; `lrc_column()`: the column of a resistance scaling) and
`loglik.R` (the beta-binomial log pmf and the hut-trial log-likelihoods of a fit's draws, for the fits, the stepping
stones and the checks). `runpod/` holds a pod's start command (`pod_run.sh`), the job script of
the fits (`fit_job.sh`) and the S3 access to the network volume (`s3.sh`).

## Not in the repository

- Outputs: model data, fits, marginal likelihoods, simulations and the tables passed between steps (`HUT_OUT`);
  statistics and logs (`outputs/hut_model/`, `outputs/epi_impact/`).
- Licensed or third-party data, read from the repository root's `data/` and `outputs/` (run from a checkout that
  holds the IR cube's data and outputs): the IR cube bioassay records and raster mask behind the nearby
  bioassays (`data/clean/`), the bioassay overdispersion estimates (`outputs/bioassay_rho_hierarchical.csv`), the
  DHS/MIS net survey (`data/raw/nets_by_ingredients_20240625.csv`) and the PMI durability-monitoring cohorts
  (`data/raw/durability`). `HUT_OUT/model_data/tables/nearby.csv` holds licensed records.
- The trial reports and papers the extraction tables were read from.
- RunPod credentials: `runpod/s3.sh` uses the AWS CLI profile `runpod` in `~/.aws`; the network volume is
  `RUNPOD_VOLUME`.
