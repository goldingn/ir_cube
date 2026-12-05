# joint_v5_nearby: joint_v5 with nearby bioassays (#75), 2 Dec 2026

Nothing in `../joint_v5/` or `../joint_v4_nearby/` was changed.

## What was added

- `joint_v5_nearby.stan`: joint_v5.stan plus joint_v4_nearby's nearby-bioassay component, unchanged (data block
  fields, a transformed data block for the beta-binomial constants, `sigma_loc`, `z_loc`, `sigma_slope`, `z_slope`,
  and the likelihood and priors; see the header and `../joint_v4_nearby/NOTES.md`). Nearby bioassays sit on the hut
  population's latent (mu_bar + m_i + beta year + c_p) plus a location deviation and slope, without the site effect
  r_b, and are never tempered.
- Form 3 was ported at 16:22 AWST to joint_v5's new "log hazard linear in Phi^-1(k)" form. The probit version is kept
  only as `scratch/joint_v5_nearby_probit_dropped.stan`.
- `common.R`: sources `../joint_v5/common.R`, adds the options `nearby_km`, `nearby_window`, `loc_slope` and
  `nearby_records()` (copied from joint_v4_nearby), and reads the built records in `../joint_v4_nearby/nearby/`. Run
  names gain `_nb50_all_slope`.
- `fit.R`, `stepping_stone.R`, `run_queue.sh`: copies of joint_v5's, pointing here. fit.R also saves `z_c`,
  `sigma_loc` and `sigma_slope`.
- `runpod/`: adapted from `../joint_v4_greta/runpod/`. `export_data.R` saves each run's Stan data on the box;
  `pod_common.R` reads it on the pod and installs rstan. `launch_batch.sh <job> "<script> <args>" ...` runs the runs
  in parallel, 4 chains each. `pod_run.sh`, `watch_job.sh` and `s3.sh` work as before, under
  `s3://x48lck7qih/joint_v5_nearby/`.
- Option used: 50 km, all years, location slopes: 1463 bioassays, 234 locations, 327 of them at East African sites.

## Reproduction check

The `nearby_km = 0` fit (`fit.R 1000 2000 2026 drop_pbo=1`, on the box) reproduces joint_v5's
`fits/v5_ell_dual0_drop_pbo.rds` exactly. Sorted draws of all 31 parameter arrays are identical (max difference 0),
and so are min ESS (680), max Rhat (1.004) and divergences (0). `scratch/repro_check.R`.

## Results (what finished)

Fits (`fits/`, from pod job `jobs/fits2/`; 1000 warmup + 2000 draws, seed 2026; about 16 min each, 0 divergent,
max Rhat ≤ 1.007, min ESS ≥ 840). Values are medians (95% intervals). ℓ_D is unitless (pyrethroid level relative to
pyrethroid-only nets); φ and φ_E are proportions (the PBO share).

| fit | quantity | no nearby | nearby 50 km |
|---|---|---|---|
| main model (ell_dual 0, phi_region 1) | φ (west) | 0.13 (0.01–0.40) | 0.18 (0.02–0.47) |
| | φ_E (east) | 0.41 (0.14–0.87) | 0.61 (0.13–0.97) |
| ell_dual 1, phi_region 1 | ℓ_D | 1.18 (0.44–2.57) | 1.03 (0.41–2.26) |
| | φ (west) | 0.13 (0.01–0.38) | 0.18 (0.02–0.47) |
| | φ_E (east) | 0.41 (0.14–0.89) | 0.60 (0.13–0.97) |

The nearby data also move other parameters: σ_c goes from 0.48 to 1.01 (logit units), η1 from 0.71 to 0.48, and β
narrows (1.85, 1.63–2.09). `compare.R` prints these.

Stepping stones (drop_pbo 1; 20 rungs, 500 warmup + 600 draws per chain, seed 3000; log ML in nats). Results are in
`ml/evidence.csv`.

- Equal resistance, nearby: −954.06 (SE 0.41), min ESS 215, max Rhat 1.012. Without nearby data it was −953.28.
- Probit, nearby (DROPPED form, run before the change): −953.20 (SE 0.38). Its max Rhat of 1.026 is above 1.02, and it
  was not rerun because the form was dropped. Kept as `ml/evidence_probit_dropped.csv`.
- Not finished, cancelled by Nick at about 16:35 AWST: linear and mixture (pod job ss01, about 70 min in), and the
  new log-hazard form 3 (ss3lh). The comparison of forms against linear with nearby data is therefore not available.

## Pods (all cpu3c, 8 vCPU, 16 GB, EU-RO-1, $0.24/h)

| pod | job | created (AWST) | deleted (AWST) | cost |
|---|---|---|---|---|
| jbnyy7ejuvbxcu | fits | 15:23 | 15:37 | ≈ $0.06 (failed: empty fits/ not uploaded; fixed with mkdir in job.sh) |
| rmdflgstm73sd1 | fits2 | 15:38 | 15:57 | ≈ $0.08 |
| 94pyytbhv5kabx | ss23 | 15:23 | 16:30 | ≈ $0.27 |
| sqoxll064f8hqt | ss01 (cancelled) | 15:23 | by the coordinator | ≈ $0.30 to 16:35 |
| nqo98zvemcwmgu | ss3lh (cancelled) | 16:23 | by the coordinator | ≈ $0.05 to 16:35 |

Total about $0.75 (estimated from the hourly rate, not a billing read). Logs: `logs/pods.txt`, `logs/watch_*.log`.
