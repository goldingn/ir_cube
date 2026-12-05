## Summary

**Done.** The prep is finished and tested on 3 West African sites. The repo was only read: its git status is the same as at the start and nothing in `tmb/` was recompiled. I could not save `report_prep.md` because the harness blocks agents from writing report .md files, so its full content is in the second half of this message.

**How to run.** Files are in `/home/nick/ir_cube_checks/2026-11-30_epi_impact/irc_check/`. First `export LD_PRELOAD=~/.local/share/r-miniconda/envs/r-reticulate/lib/libopenblas.so.0 OPENBLAS_NUM_THREADS=3`, then:
- `Rscript irc_check.R predict sites.csv out_dir [radius_km=50] [year_window=2]`
  - Input columns are `id, insecticide, lon, lat, year`, one row per site-year.
  - It writes `predictions.csv`, `nearby_records.csv`, `nearby_cv.csv`, `site_summary.csv` and, when draws are cached, `draws.rds`.
  - With `IRC_DRAWS=false` it uses the rasters only and takes about 10 s.
- `Rscript irc_check.R prepare <type>` caches the posterior draws for one type, for exact credible intervals.
- `Rscript irc_validation_low.R` writes the low-mortality validation tables to `validation/`.

**(a) Predictions.** These are for all 9 modelled types and `llin_effective` (weights 0.21 alpha-cypermethrin, 0.57 deltamethrin, 0.21 permethrin). The only pyrethroids modelled are alpha-cypermethrin, deltamethrin, lambda-cyhalothrin and permethrin.
- Each is given for two models: the two-stage model (published) and the dynamical model (stage 1 alone).
- Mean and SD come from the yearly rasters. The 95% interval is from a beta distribution with that mean and SD.
- I cached exact draws for Permethrin only (17 min, 7.3 GB peak, finished 10:06 AWST):
  - The draw mean equals the published map mean to 0.1 percentage points.
  - The beta interval is within about 1.3 percentage points of the exact interval.
  - Caching the other 3 pyrethroids would take about 1 hour run one at a time, at about 8–10 GB each. I did not run it; say if you want it.

**(b) Nearby records.** All records within 50 km and ±2 years, with mortality, n, species, citation and whether the record is in the modelled data. Modelled records also get the in-sample map value and any cross-validation (CV) scores.

**Example results** (two-stage mean [95% interval] against pooled nearby data of the same insecticide):
- **Tiassalé, deltamethrin:** 48% [33–64] in 2012 → 19% [10–29] in 2016, against 49% → 18% in the data.
- **Vallée du Kou, permethrin:** 14% [8–23] in 2014, against 10.5% in the data. The dynamical model alone gives 23%.
- **Cové, alpha-cypermethrin:** 48% in 2014 → 30% [14–47] in 2017.
  - The 8 local records from 2016–19 are 0–17%: Ngufor 2020/22, Syme, Govoetchan, Fongnikin and Yovogan.
  - Even in sample, the map at those pixel-years is 23–37%. The model puts the local deviation into its pixel and study-year terms, which the map leaves out by design.
- At all 3 sites the EHT groups' own bioassays are already in the modelled dataset.

**(c) Low-mortality validation evidence** (pyrethroids, two-stage model, from `outputs/cv_scores.csv`):
- **Where the map predicts below 20%** (the unbiased check), spatial predictions in West Africa are calibrated: observed 16% against map 15% in the spatial blocks, with 95% coverage of 0.93.
- **Forecasts of low mortality are too low.** From 2014: observed 35% against map 8%, coverage 0.67. From 2018: observed 24% against map 9%, coverage 0.83.
- **Where bioassays observed below 20%** (biased by selection), in the spatial blocks:
  - West Africa: map mean 31%, with 13.5% of assays below the 95% interval.
  - East Africa: map 60%, 31% below. Middle Africa: map 58%, 36% below.
- **In sample** (1,715 low pyrethroid assays): map 26% in West Africa and 42% in East Africa, against observed 8.5%.

**Limitations.**
- The map is the smooth population level, so low local EHT bioassays will usually sit 10–20 points below it in West Africa.
- The interval for one new bioassay is wide, e.g. 0–65%.
- The spatial-block results for East and Middle Africa rest on few assays.
- The validation summary is descriptive only.

---

## Full report_prep.md content (not saved as a file)

**How to run.** As above. The script runs in `irc_check/work/`, where `R`, `data`, `outputs`, `tmb` and `temporary` are symlinks into the repo, so any stray files land in the scratchpad. It refuses to run if the TMB object is older than its .cpp, which prevents a recompile into the repo.
- The `insecticide` column is matched to the longest modelled type name it contains, ignoring case and punctuation, so "Deltamethrin+PBO" matches Deltamethrin.
- A name with no type in it, such as a net brand alone, still gets all predictions; only the type-specific columns are NA.
- A site on water or outside the mask snaps to the nearest mapped cell within about 25 km (`snap_km`).
- Years outside 1995–2030 are skipped with a warning.

**(a) Method.** Mortality is population discriminating-dose bioassay mortality (fraction 0–1) at the site's 2.5′ cell (about 4.6 km).
- `two_stage` is the published model: dynamical plus the correction ω + ξ. It excludes the noise terms u (pixel-year), p (pixel) and sy (study-year).
- `dynamical` is stage 1 alone.
- **Raster route:**
  - Two-stage files are `outputs/two_stage/ir_maps/<type>/ir_<year>_susceptibility[_sd].tif` (1000 draws).
  - Dynamical files are `outputs/ir_maps/<type>/` (500 draws, from `R/predict.R`).
  - `approx_lower` and `approx_upper` are the beta-distribution 95% limits.
  - The `llin_effective` two-stage SD is the weighted sum of the types' SDs, an upper bound, so its interval is conservative.
- **Exact route:**
  - `prepare` caches `two_stage_setup()` for 1995–2030 with the same seed, draws and batches as the published maps, in `cache/<type>.rds` (0.63 GB). The fit is reloaded from the repo.
  - `predict` then calls `two_stage_weighted_draws()` with identity weights. It gives `q025`, `q500` and `q975` for both models.
  - It also gives `new_assay_q025` and `new_assay_q975`, the predictive interval for one new bioassay of 100 mosquitoes. This uses fresh u, p and sy for the two-stage model, and a beta-binomial at the type's external ρ, as the CV scoring does.
  - When all 3 LLIN types are cached, `llin_effective` is combined draw by draw. The types share their dynamical draws, and their corrections are independent.
  - With caches, `predict` peaks at about 8.5 GB and takes about 1 min per cached type.

**(b) Method.**
- `nearby_records.csv` covers every record in `data/clean/all_gambiae_complex_data.RDS` within the radius and year window, of all types and concentrations. It gives:
  - `distance_km`, `year_diff`, mortality (= died/n), n, species, site, study, citation, source and database;
  - `same_insecticide`;
  - `in_model`: modelled type, modal concentration, year 1995 or later, inside the mask;
  - `insample_two_stage` and `insample_dynamical`, from `outputs/full_fit_maps_at_assays.csv`.
- `data_row` is the row number in the cleaned data, because `record_id` is unique only within a database.
- `nearby_cv.csv` holds the CV scores of nearby records that some experiment held out: `cv_map`, PIT and expected 95% coverage.
- `site_summary.csv` puts the model prediction for the site's insecticide beside the pooled nearby records.

**Example table.** Columns: two-stage mean (%); 95% interval (beta, %); dynamical mean (%); number of nearby same-insecticide records within 50 km and ±2 years; pooled mortality (sum died / sum tested, %).

| Site, insecticide | Year | Two-stage mean (%) | 95% interval (%) | Dynamical mean (%) | Nearby records | Pooled mortality (%) |
|---|---|---|---|---|---|---|
| Tiassalé, deltamethrin | 2012 | 48.4 | 33.0–64.0 | 48.9 | 8 | 48.9 |
| Tiassalé, deltamethrin | 2014 | 34.5 | 21.3–49.2 | 34.3 | 7 | 24.3 |
| Tiassalé, deltamethrin | 2016 | 18.6 | 10.0–29.2 | 22.4 | 7 | 17.8 |
| Vallée du Kou, permethrin | 2012 | 14.5 | 7.9–22.7 | 26.9 | 24 | 24.9 |
| Vallée du Kou, permethrin | 2014 | 13.6 | 7.2–21.6 | 23.2 | 8 | 10.5 |
| Cové, alpha-cypermethrin | 2014 | 47.8 | 27.1–68.9 | 44.9 | 1 | 5.0 |
| Cové, alpha-cypermethrin | 2017 | 29.5 | 14.4–47.4 | 26.2 | 8 | 10.8 |

- Two-stage `llin_effective`: Tiassalé 45→20% (2012→2016), Vallée du Kou 18→13% (2012→2015), Cové 44→25% (2014→2017).
- Exact against approximate intervals, Permethrin, 2012–17 at these sites: the two-stage draw mean equals the raster mean to 0.1 percentage points, and the beta limits are within about 1.3 percentage points of the exact ones.
- Alpha-cypermethrin's fitted ξ SD is the smallest of the pyrethroids: σ_η = 0.028, against 0.08–0.15 for the others. So the local trend at Cové comes almost entirely from stage 1.

**(c) Outputs that exist.**
- `outputs/cv_scores.csv`: per-assay scores for the 4 CV experiments:
  - spatial interpolation, 922 assays at 96 pixels;
  - spatial blocks, halves of Senegal, Côte d'Ivoire, Kenya, Ethiopia and DR Congo, 4,622 assays;
  - forecasts from 2014 and from 2018.
- `outputs/cv_reliability.csv` and `figures/CV_predictive_calibration.png`: reliability by decile.
- `outputs/cv_coverage.csv` and `outputs/in_sample_coverage.csv`: coverage curves.
- `outputs/cv_aggregate*.csv`: country-year pooled results.
- `outputs/two_stage/cv_*.csv`: two-stage CV tables.
- `outputs/full_fit_maps_at_assays.csv`: in-sample map values at each assay.
- `figures/internal_validation_*.png` (DHARMa residuals, residual maps, by year and country) and `outputs/internal_validation_ks_*.csv`. In-sample per-assay residuals are not saved as a table.

**What `irc_validation_low.R` writes.** It reads the files above and writes 3 tables to `validation/`: `low_by_predicted.csv`, `low_by_observed.csv` and `low_in_sample.csv`. Each is split by experiment, model, UN region, and pyrethroids against all types. Columns:
- `n`: number of assays;
- `mean_observed`, `mean_map`: fractions 0–1;
- `bias`: map minus observed;
- `below95`, `above95`: share of assays outside the 95% interval for one bioassay;
- `cover95`: expected coverage, nominally 0.95;
- `mean_pit`: nominally 0.5.

**(c) Findings** (pyrethroids, two-stage model):
1. **By prediction, map below 20%.**
   - West Africa, spatial blocks: n = 187, observed 16.4% against map 14.5%, coverage 0.93.
   - West Africa, spatial interpolation: n = 20, 22.1% against 16.8%, coverage 0.87.
   - East and Middle Africa, spatial blocks: n = 13 and 12, observed 43–45% against map 12–14%.
   - West Africa forecasts: from 2014, n = 907, 34.9% against 8.3%, coverage 0.67. From 2018, n = 736, 24.4% against 9.4%, coverage 0.83.
2. **By observation, observed below 20%** (biased by selection, so read alongside 1).
   - Spatial blocks, West Africa: n = 364, observed 6.6%, map mean 31% (median 22%), 13.5% below the interval, coverage 0.84.
   - Spatial blocks, East Africa: n = 113, map 60%, 31% below. Middle Africa: n = 33, map 58%, 36% below.
   - Interpolation, West Africa: n = 57, map 29%, 5% below.
   - West Africa forecasts: map 18% from 2014 (3.5% below) and 14% from 2018 (0.5% below), coverage 0.94–0.98.
   - The dynamical model alone is worse throughout; for example, in the West Africa spatial blocks 25.5% of assays fall below its interval.
3. **In sample**, observed below 20% (n = 1,715, 625 pixels, mean observed 8.5%):

| Region | Two-stage map | Dynamical | Share of assays with two-stage map above 50% |
|---|---|---|---|
| All | 28.6% | 35.6% | 11.5% |
| West Africa (n = 1,243) | 25.6% | 30.8% | 6% |
| East Africa (n = 274) | 41.5% | 54.2% | 31% |

4. **Overall 95% coverage, for reference:** 0.95 (interpolation), 0.92 (blocks), 0.86 and 0.89 (forecasts from 2014 and 2018), 0.965 in sample.

**Limitations.**
- Only Permethrin is cached for exact intervals.
- The map excludes the fitted pixel and study-year effects by design. Compare an EHT's single bioassay against the `new_assay` interval, or compare pooled local data against the map.
- Locations are 2.5′ cells and calendar years. Matching uses straight-line distance and the records' stated years.
- The validation summary is descriptive. The by-observation shares have no calibrated reference, and region cells with fewer than about 30 assays are noise.
- Filter out `in_model = FALSE` records (non-modal concentrations or non-modelled types) before comparing them with the model.