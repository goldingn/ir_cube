# Hut-trial model and Fig. 5 (#75)

The joint model of experimental hut trials and the bioassays of their mosquitoes, which gives the killing, feeding
and entry of pyrethroid-only, PBO and dual-AI nets against bioassay mortality k, and the transmission simulations
that turn it into Fig. 5. The model is described in `doc/supp_hut_trial_model.md`, its figures in
`doc/supp_hut_model_figures.md`, the comparison of k forms in `doc/supp_k_form_comparison.md`, and the simulations in
`doc/supp_net_simulation_draft.md`.

Run every script from the repository root. `paths.R` sets `HUT` (this folder) and `HUT_OUT` (outputs, not in git;
environment variable `HUT_OUT`, default `~/ir_cube_checks/hut_model_final`). The fits are `final` (the final model)
and the five k-form fits in `KFORM_FITS`. Run R jobs in a memory-capped scope (`systemd-run --user --scope -p
MemoryMax=...`).

## 1. Data (`data/`)

Inputs: the tables extracted from the trial reports (`extraction/`, with the feeding and entry counts in
`extraction/feeding/`), the decisions taken on them (`decisions/`), the product index, survey weights of products
within net types, and Churcher et al.'s (2024) medians (`churcher_scenario.csv`). `FIELDS.md` lists the Stan data
fields.

1. `build_tables.R`: trials, arms, bioassays, products, and feeding and entry counts -> `HUT_OUT/stan_data/tables/`.
2. `build_nearby.R`: the nearby IR cube bioassays (within 25 km and 3 years of each hut site) -> `tables/nearby.csv`.
3. `build_stan_data.R`: the Stan data of the final fit and the k-form fits -> `HUT_OUT/stan_data/<fit>.rds`.

`survey_product_weights.R` writes `survey_product_weights.csv` from the DHS/MIS survey nets.

## 2. Model (`model/`)

`hut_model.stan` is the final model. Its one choice is the k form (`k_form`: spline, linear, Churcher et al. fixed or
refitted), for the k-form comparison; feeding and entry drop out of fits whose data have no such counts.

- On the box: `Rscript analysis/hut_model/model/fit.R <fit>` (4 chains, 1000 warm-up and 2000 draws) ->
  `HUT_OUT/fits/<fit>.rds`.
- Stepping-stone marginal likelihood: `Rscript analysis/hut_model/model/stepping_stones.R <fit>` (20 power posteriors
  at t = (n/20)^3) -> `HUT_OUT/ml/<fit>.csv`.
- On RunPod: `RUNPOD_VOLUME=<volume id> analysis/hut_model/model/launch_runpod.sh <job> <fit> ...` packages a job of
  fits (with `ML=1`, each with its stepping stones) on the network volume; the pod's start command is
  `bash /workspace/hut_model/pod_run.sh /workspace/hut_model/jobs/<job>` (`runpod/pod_run.sh`), and `runpod/s3.sh`
  fetches the results.
- `kform_evidence.R`: the k-form evidence table (log marginal likelihoods, differences, posterior model
  probabilities) -> `HUT_OUT/results/kform_evidence.csv`.

## 3. Checks and supplement figures (`checks/`)

`bash analysis/hut_model/checks/run_checks.sh` runs, in order, for the final model and each k-form fit (environment
variable `FIT` of each script, default `final`; `FITS` of `run_checks.sh`):

1. `check_sim.R`: the simulator and the pointwise mortality log-likelihood against the fit's saved quantities, and the
   simulated counts against their distributions.
2. `psis_pit.R`, then `loo_integrated.R`: leave-one-out PITs of every count, by PSIS where Pareto k <= 0.7 and by
   integrated leave-one-out elsewhere.
3. `check_panel.R`: new-trial posterior predictive checks: for the final model, 51 primary tests with a familywise
   min-p threshold and 355 exploratory tests, with thresholds calibrated on 500 simulated datasets. A k-form fit keeps
   the tests of its outcomes (mortality and the 24 h share) and of the arms that carry likelihood in it (not the PBO
   arms), and its familywise threshold is calibrated over the primary tests it keeps. Figures: `plot_check_panel.R`.

Then, for the final model:

4. `plot_prior_post.R` (prior against posterior), `plot_fit.R` (fit, population deviation, resistance and age
   figures), `plot_net_composition.R` (composition of feeding attempts against k and net age).
5. `model/kform_evidence.R` and `plot_kform_panels.R`: the k-form comparison.

Outputs: `HUT_OUT/results` and `HUT_OUT/figures`. `checks/R/` holds the model in R for simulation (`model_sim.R`) and
the pointwise mortality log-likelihood (`mort_ll.R`).

## 4. Simulations and Fig. 5 (`simulation/`)

`settings.R` holds every simulation setting, with its source.

- The simulations (malariasimulation): `design.R` writes the design; `run_burn_in.R` (with `malariasimulation.R`)
  runs one burn-in and its branches. They were run on three RunPod pods (`runpod/job.sh`, which also says how the
  pods' R library is built; `runpod/fetch.sh` copies the results to `HUT_OUT/sim`). `retention.R` fits the net
  retention the simulations use.
- `bash analysis/hut_model/simulation/run_fig5.sh` then runs: `emulator.R`; `net_draws.R` and `curves.R` for each
  region (east, west), with the emulator's curves in `emulator_curves.R`; `ratio_panel.R`; `R/fig_ento_epi_impact.R`,
  which writes `figures/epi_impact.png` (one map) and `figures/epi_impact_pinned.png` (two maps); and `tornado.R`.
  Outputs: `HUT_OUT/sim`, `HUT_OUT/fig5`. The break-even and the maps' classes are in `R/net_effectiveness.R`.

## Shared helpers (`R/`)

`tables.R` (`hut_tables()`: the data tables of the final fit), `spline.R` (the spline basis of the k form) and
`draws.R` (`read_draws()`: a fit's posterior draws; `product_nu()`: the product effects of a net type's products).
`runpod/` holds a pod's start command (`pod_run.sh`) and the S3 access to the network volume (`s3.sh`).

## Not in the repository

- Outputs: Stan data, fits, marginal likelihoods, results, figures and simulations (`HUT_OUT`).
- Licensed or third-party data, read from the repository root's `data/` and `outputs/` (run from a checkout that
  holds the IR cube's data and outputs): the IR cube bioassay records and raster mask behind the nearby
  bioassays (`data/clean/`), the bioassay overdispersion estimates (`outputs/bioassay_rho_hierarchical.csv`), the
  DHS/MIS net survey (`data/raw/nets_by_ingredients_20240625.csv`) and the PMI durability-monitoring cohorts
  (`data/raw/durability`). `HUT_OUT/stan_data/tables/nearby.csv` holds licensed records.
- The trial reports and papers the extraction tables were read from.
- RunPod credentials: `runpod/s3.sh` uses the AWS CLI profile `runpod` in `~/.aws`; the network volume is
  `RUNPOD_VOLUME`.
