# Hut-trial model and Fig. 5 (#75)

The joint model of experimental hut trials and the bioassays of their mosquitoes, which gives the killing, feeding
and entry of pyrethroid-only, PBO and dual-AI nets against bioassay mortality k, and the transmission simulations
that turn it into Fig. 5. The model is described in `doc/supp_hut_trial_model.md`, its figures in
`doc/supp_hut_model_figures.md`, the comparison of k forms in `doc/supp_k_form_comparison.md`, and the simulations in
`doc/supp_net_simulation_draft.md`.

Run every script from the repository root. `paths.R` sets `HUT` (this folder) and `HUT_OUT` (outputs, not in git;
environment variable `HUT_OUT`, default `~/ir_cube_checks/hut_model_final`). The fits are `final` (the final model)
and the four k-form fits in `KFORM_FITS`. Run R jobs in a memory-capped scope (`systemd-run --user --scope -p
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
- On RunPod: `model/runpod/launch.sh <job> <fit> ...` packages a job on the network volume. The pod's start command
  is `bash /workspace/hut_model/pod_run.sh <job>`; `watch_job.sh` waits for it, and `s3.sh` fetches the results.
  With `ML=1`, each fit also gets its stepping-stone marginal likelihood (`pod_ss.R`: 20 power posteriors at
  t = (n/20)^3) -> `HUT_OUT/ml/<fit>.csv`.
- `kform_evidence.R`: the k-form evidence table (log marginal likelihoods, differences, posterior model
  probabilities) -> `HUT_OUT/results/kform_evidence.csv`.
- `check_identity.R`: checks that the model's log density and gradient equal those of the model it was derived from.

## 3. Checks and supplement figures (`checks/`)

`bash analysis/hut_model/checks/run_checks.sh` runs, in order (about 45 minutes):

1. `psis_pit.R`, then `loo_integrated.R`: leave-one-out PITs of every count, by PSIS where Pareto k <= 0.7 and by
   integrated leave-one-out elsewhere.
2. `check_panel.R`: new-trial posterior predictive checks: 51 primary tests with a familywise min-p threshold and 355
   exploratory tests, with thresholds calibrated on 500 simulated datasets. Figures: `plot_check_panel.R`.
3. `plot_prior_post.R` (prior against posterior), `plot_fit.R` (fit, population deviation, resistance and age
   figures), `plot_net_composition.R` (composition of feeding attempts against k and net age).
4. `model/kform_evidence.R` and `plot_kform_panels.R`: the k-form comparison.

Outputs: `HUT_OUT/results` and `HUT_OUT/figures`. `checks/R/` holds the model in R for simulation (`model_sim.R`) and
the pointwise mortality log-likelihood (`mort_ll.R`).

## 4. Simulations and Fig. 5 (`simulation/`)

`settings.R` holds every simulation setting, with its source.

- The simulations (malariasimulation): `design.R` writes the design; `run_burn_in.R` (with `malariasimulation.R`)
  runs one burn-in and its branches. They were run on RunPod (`runpod/job.sh`, one job per pod, the queues in
  `runpod/queues/`; `runpod/fetch.sh` copies the results to `HUT_OUT/sim`). `retention.R` fits the net retention the
  simulations use.
- `bash analysis/hut_model/simulation/run_fig5.sh` then runs: `emulator.R`; `net_draws.R` and `curves.R` for each
  region (east, west); `ratio_panel.R`; `R/fig_ento_epi_impact.R`, which writes `figures/epi_impact.png` (one map) and
  `figures/epi_impact_pinned.png` (two maps); and `tornado.R`. Outputs: `HUT_OUT/sim`, `HUT_OUT/fig5`.

## Shared helpers (`R/`)

`tables.R` (`hut_tables()`: the data tables of the final fit) and `spline.R` (the spline basis of the k form).

## Not in the repository

- Outputs: Stan data, fits, marginal likelihoods, results, figures and simulations (`HUT_OUT`).
- Licensed or third-party data, read from the checkout that holds the IR cube's data and outputs (environment
  variable `IRC_ROOT`, default the repository root): the IR cube bioassay records and raster mask behind the nearby
  bioassays (`data/clean/`), the bioassay overdispersion estimates (`outputs/bioassay_rho_hierarchical.csv`), the
  DHS/MIS net survey (`data/raw/nets_by_ingredients_20240625.csv`) and the PMI durability-monitoring cohorts
  (`data/raw/durability`). `HUT_OUT/stan_data/tables/nearby.csv` holds licensed records.
- The trial reports and papers the extraction tables were read from.
- RunPod credentials: `model/runpod/s3.sh` uses the AWS CLI profile `runpod` in `~/.aws`.
