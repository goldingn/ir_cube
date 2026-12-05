I could not write `mint_noise/report_mint_generation.md`: the harness blocks subagents from writing report files, so the notes are below. All appendices were readable and none needed fetching. Scratch paths are relative to the scratchpad directory, /home/nick/ir_cube_checks/2026-11-30_epi_impact/.

**Summary**

1. **Model.** The tables come from malariasimulation (mrc-ide/malariasimulation): humans are individual-based and stochastic, mosquitoes compartmental. They are simulation outputs processed by mintr, with no emulator. The neural-net emulators came later: mint-emulator in Aug 2023, experimental mintr/mint endpoints in Dec 2023, and the MINTer GRU/LSTM emulator from Aug 2025, which the new live mint.dide.ic.ac.uk now uses.
2. **Repeats.** Each table row is the mean of 3 runs. The count checks out: 5040 index files × 168 rows × 3 = 2,540,160, the paper's "2 540 160 simulations".
3. **Calibration.** The mosquito-to-human ratio was calibrated with the cali package separately for each of the 5040 combinations of the 7 baseline inputs. So each resistance level got its own calibration, including where prior ITN use is 0%. That fits your "none" rows differing across resistance levels.
4. **Population size.** The v2 user guide contradicts itself: it says both "a smaller population size" and "A large population size of 100,000 people". The raw file names say "increase_population".
5. **Not documented:** seeds or common random numbers, burn-in length, the cali version and tolerance, and whether the 3 runs share one calibration.
6. **ErrorMinus/ErrorPlus.** A flat ±10% of the 3-run mean, which the authors say is not real uncertainty. No measure of simulation noise is published, and the individual runs are not public.
7. **Non-monotonic results.** No paper discusses non-monotonic outputs or smoothing them. The only discussion of noise is the v2 user guide caveat on extra "random variability". In v1, negative cases averted were "clipped at zero" at source.
8. **My own check of all 5040 tables (an inference, not documented).** The numbers fit cases averted being clipped at zero in each run and then averaged:
   - No row has negative casesAverted.
   - In 2,683 rows the intervention's meanCases exceeds that index's "none" meanCases. Only 606 of these show casesAverted = 0; the rest are positive.
   - Overall, casesAverted ≥ max(0, none − meanCases) in every row, and strictly greater in 10,038 rows. All of these are rows where the intervention effect is near zero.
   - If so, casesAverted and the reduction columns are biased upward where effects are small, and cannot be recomputed exactly from meanCases or prevYear.
9. **Rounding.** mintr rounds casesAvertedPer1000 to integers and the two reduction columns to 0.1 percentage points, so those columns are coarser than prevYear1-3 and meanCases.
10. **What you would need to obtain.** The v2 simulation code and the per-run outputs are not public; they sit on Imperial's network drive (`\\fi--didenas1...\malaria\Arran\malaria_projects\MINT\1_ModelSimulations`). Only the authors can settle population, seeds, burn-in and tolerance: Sherrard-Smith (e.sherrard-smith@imperial.ac.uk), Churcher (thomas.churcher@imperial.ac.uk), and Arran Hamlet, who ran the simulations.

**Key sources, with exact text**

- **Zenodo record notes** (https://zenodo.org/records/8344312; saved as `mint_noise/zenodo_8344312.json`; only one version exists): "For this version of MINT (V2), these were calculated by running three simulations for each scenario; the mean of these three results was used for the primary outputs in the columns mentioned above while +/-10% of this value forms the basis of the ErrorPlus and ErrorMinus."
- **Churcher 2024 appendix 1** (`churcher_check/papers/churcher2024_supp/mmc1.txt`):
  - Lines 832-839: "Different calibrations are therefore needed for each of the combinations of the seven variables the user can define ... The mosquito-to-human ratio is varied so that malaria prevalence matches that defined by the user utilising the R Cali package"
  - Lines 790-791: "The transmission model is run through the malariasimulation framework"
  - Lines 726-728 cover the trial simulations, not MINT: "run three times for each unique combination".
- **Churcher 2024 main text** (`churcher2024.txt` lines 186-190): "the human component of the model was individual-based and stochastic".
- **v2 user guide = Churcher 2024 appendix 6** (`churcher2024_supp/mmc6.txt`; same text as the archived PDF of 31 May 2023, saved in `mint_noise/`):
  - Lines 182-186: "MINT version 2.0 uses a smaller population size ... This has increased the amount of random variability ... should be treated with caution when there are small differences between interventions. This will be corrected in future versions ... large populations which generally smooths projected outcomes."
  - Lines 214-223: "Each run is currently a single iteration ... rerunning the model with the same inputs will always generate the same results. A large population size of 100,000 people is simulated". The "single iteration" wording contradicts the Zenodo notes.
  - Lines 646-649: "values 10% lower and higher ... Real uncertainty estimates are not available in this version of MINT".
- **Sherrard-Smith 2022 (MINT v1).**
  - The low/high values were "simulating outputs using the maximum and minimum parameter estimates of entomological efficacy" (`mint_noise/lph_raw.txt` lines 353-357).
  - Calibration "by varying the human-to-mosquito ratio" (`lph_mmc2.txt` lines 1685-1687).
  - LPH main-text line 775: "added benefit of both nets is projected to diminish in areas with more resistant mosquito populations".
- **mintr** (`mint_noise/repos/mintr`):
  - README line 32 gives the raw data path, under `...\malariasimulation_runs\remove_peak_irs_increase_population`.
  - `scripts/import` lines 3-7: raw files `*_remove_peak_irs_increase_population_20230208.rds`.
  - Lines 109-135: ErrorMinus/ErrorPlus = row-wise min/max of the raw low/high/median tables.
  - Lines 93-94: `stopifnot(table$casesAverted >= 0)`.
  - Lines 100-107: the rounding.
  - PR #55 (Mar 2021): "Import new dataset to clip cases averted at zero" (raw set `..._no_zero_20210313`).
  - The in-app help (`inst/json/impact_docs.md` line 42) is stale v1 text: "uncertainty is restricted to effects from ITN or IRS interventions".
- **cali at 9f2ee7d** (16 Dec 2022; `R/calibrate.R` lines 21-62): log-scale bisection on EIR, one model run per step, stopping when `abs(diff) < tolerance`.
- **Indirect evidence only, not the v2 code:** mrc-ide/africa_LSM_impact, Arran Hamlet's April 2022 adaptation of the MINT pipeline. It refers to `_of_5040_calibrated.csv`.
  - `R/functions/malaria_simulation_setup.R` line 92: `human_population <- 10000`.
  - Same file, line 110: `individual_mosquitoes = FALSE`.
  - `calibrate_malaria_simulation.R` lines 9 and 12: `tolerance = 0.02`, `set.seed(1)`.
  - `cluster_calibrate.R` lines 43-52: `years_run_past = 6`, calibrated at day 730.
  - `cluster_run_malariasimulation.R` lines 72-75: `set_equilibrium`, then one `run_simulation` per row.
- **mrc-ide/mint-data** is only a placeholder README.

Files are in `mint_noise/`: the cloned repos under `repos/`, the archived v1 and v2 user guides (PDF and text), `zenodo_8344312.json`, and the unzipped tables under `alltables/table/`.