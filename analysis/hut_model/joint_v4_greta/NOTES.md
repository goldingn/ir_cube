# joint_v4 in greta: port, equivalence check, sampler tuning (2 Dec 2026)

The main fit of `../joint_v4/joint_v4.stan` (pbo free, dual free, psi0 free, theta_scale_dual 1.5, gamma = 1, all data
including PBO arms; `stan_data("free", "free", 1)`, `fits/pbo_free_dual_free_psi0_free.rds`) ported to greta 0.6
(`~/R/greta06-lib`, greta 282944f, TensorFlow 2.21), with greta's `hmc()`. Nothing in `joint_v4/` was edited. Times
are AWST. For interest: the model and its evidence stay in Stan.

## Result in brief

- **The port is exact.** At 200 posterior draws of the Stan fit, greta's log density on the free state (with the
  Jacobians, as each sampler targets it) equals Stan's to within 6e-11 nats, and its gradient to within 1.2e-11
  (gradients up to 82). Both include every normalising constant, so the difference is rounding.
- **The posteriors agree within Monte Carlo error.** Two greta fits pooled against two Stan runs pooled: 4 of 78
  z-scores (26 parameters x mean, 2.5% and 97.5% quantiles) beyond 2, the largest 2.5; the 72 h dual/pyrethroid ratio
  curve, 1 of 123 beyond 2, the largest 2.0. `figures/equivalence.png`.
- **Tuning: Stan's parameterisation is already the best of those tried**; every exact reparameterisation was less
  efficient. Leapfrog steps: L 30-60 (the ir_cube dynamical model's default) is where min ESS per step levels off.
- **greta is slower than Stan here.** Min bulk ESS per second of the whole run (warmup and sampling): greta 1.8
  against Stan 2.2 on the same 2 cores locally, and 1.8 against 15.8 on the same 8-vCPU pod type, where Stan runs one
  chain per core and greta's four chains, batched in one TensorFlow process, use about 2.4 cores whatever the thread
  count.
- **RunPod:** volume `x48lck7qih`, EU-RO-1, 20 GB, $1.40 a month; four cpu3c 8-vCPU pods at $0.24/h, about $0.50 in
  all. No GitHub activity, no image change.

## Files

| file | what |
|---|---|
| `export_data.R` | freezes `stan_data("free", "free", 1)` as `data/stan_data_main.rds` (both samplers read it) |
| `model.R` | the greta model, `build_joint_v4(d)`, and the beta-binomial `betabinomial_p_rho_limit()` |
| `fit.R` | one fit: 4 chains, `hmc(Lmin, Lmax)`, warmup timed apart from sampling, `check_chains()` (ir_cube `R/chain_checks.R`) |
| `check_density.R` | log density and gradient, greta against Stan (`outputs/check_density.csv`) |
| `check_bb_numerics.R` | the beta-binomial at small rho against an exact reference (`outputs/check_bb_numerics*.csv`) |
| `stan_reference.R` | the Stan main fit rerun locally with its chains kept apart (`outputs/stan_reference.rds`) |
| `stan_pod.R` | an independent Stan run on a pod, seed 7, 8 chains x 5,000 (`outputs/stan_check_seed7.rds`) |
| `compare.R` | the equivalence figure and tables (`figures/equivalence.png`, `outputs/equivalence_*.csv`, `outputs/efficiency.csv`) |
| `analyse_fit.R` | the sampler's measured state per fit, by the mcmc-sampler-tuning skill (`outputs/tuning_table.csv`, `outputs/state_<fit>.csv`) |
| `runpod/` | `launch_batch.sh`, `pod_run.sh`, `watch_job.sh`, `s3.sh`, `local_job.sh` (below) |
| `jobs/` | every fit, with the frozen code it ran (`fit.rds`, `fit.log`); tuning variants' code is only there |

## The port

Same likelihood, priors and constraints as the Stan model; the options (scenarios, churcher, concave, tempering) are
left out. Free state: greta, like Stan, samples positive parameters on the log scale and (0, 1) parameters on the
logit scale; rho_h is sampled as logit rho_h ~ N(logit 0.15, 1), which is Stan's prior with its Jacobian. Initial
values: greta's default (N(0, 0.1) on the free state, per chain).

Two numerically equivalent forms: k = logit⁻¹(−u) for Stan's 1 − logit⁻¹(u), and the bioassay logit uses u directly
for Stan's logit(1 − k).

**Likelihood in five terms**, each its own `distribution()`: the bioassays, and the hut arms of each net type
(untreated, pyrethroid-only, PBO, dual-AI; `hut_likelihood()`). A weight per term (stepping stones, as Stan's
`temper_*`) or more bioassays (the nearby ones) can be added to one term without touching the rest.

**Beta-binomial.** No stable custom greta beta-binomial exists in ir_cube or its seven worktrees (only plain-R
`dbetabinom()` in `R/validation_functions.R`). `betabinomial_p_rho()` (`R/functions.R`) returns greta's
`beta_binomial()`, which cannot switch on the value of a parameter (rho_h). So `betabinomial_p_rho_limit()` is a greta
distribution of its own (built with `greta::.internals`, as spatial_ir_surveillance's `beta_binomial_log()`): its
log density is greta's `beta_binomial` log density, with shapes computed as `betabinomial_p_rho()` does, plus Stan's
`bb_lpmf` clamp (p in [1e-12, 1 − 1e-12]) and binomial limit below rho = 1e-8 (inside TensorFlow, with a safe rho in
the unused branch so its gradient stays finite). A weight would be one more parameter multiplying `log_prob`.

greta's beta-binomial at small rho (`check_bb_numerics.R`; arm sizes 50, 500, 4,000; largest absolute error against
an exact, cancellation-free reference):

| rho | greta's `beta_binomial()` (nats) | its d/d log rho | binomial limit (nats) |
|---|---|---|---|
| 1e-4 | 3e-11 | 5e-11 | 5,700 |
| 1e-6 | 4e-9 | 4e-9 | 200 |
| 1e-8 | 8e-7 | 8e-7 | 2.1 |
| 1e-10 | 6e-5 | 5e-5 | 0.02 |
| 1e-12 | 7e-3 | 4e-3 | 2e-4 |
| 1e-14 | 1.2 | 1.0 | 2e-6 |

So greta's own beta-binomial is accurate down to the switch, and the switch is what keeps it accurate below.
At rho_h 1e-7 and 2e-8 greta and Stan differ by 6e-6 and 1.5e-5 nats (greta's lgamma-difference lbeta against
Stan's); below the switch both use the binomial and agree to 1e-11.

**Something to report about the model (not changed):** the Stan comment says the beta-binomial and its binomial
limit "differ by O(n rho), negligible at these arm sizes". At rho = 1e-8 the measured gap reaches 2.1 nats (n = 4,000,
survivors far from n p), so the log density jumps at the switch. It does no harm here: rho_h ≈ 1e-8 is logit −18.4,
16.7 prior SDs below the prior mean, against a posterior mean of 0.025.

## Equivalence with the Stan fit

`figures/equivalence.png`: (a) each main parameter's mean and 95% interval, in Stan posterior SDs from Stan's mean; (b)
greta minus Stan for the mean and the 2.5% and 97.5% quantiles, divided by the combined Monte Carlo SE
(`posterior::mcse_mean`, `mcse_quantile`), grey band ±2; (c) the 72 h hut mortality of an unused dual-AI net over an
unused pyrethroid-only net at a typical trial, against bioassay mortality (as `plot_relative.R`), Stan's mean and 95%
band, greta's dashed; (d) its z-scores.

- Stan: the saved fit (rerun locally with the same seed: its draws are identical, `stan_reference.R`) and an
  independent run (seed 7, 8 chains x 5,000, 0 divergent), pooled by inverse-variance weights.
- greta: `jobs/podA/b0_base` (final code) and `jobs/eq_local` (before the likelihood was split into terms; same log
  density), each 4 chains x 2,000, L 30-60, 0 numerical rejections, max R-hat 1.004 and 1.002.
- Pooled: means, e.g. ratio at bioassay mortality 10% / 50% / 100%: Stan 3.14 / 1.83 / 1.38, greta 3.14 / 1.83 / 1.38.

**A disagreement investigated.** Against the saved Stan fit alone, both greta fits had sigma_0 higher (z 2.9 and 2.7)
and sigma_eps0's upper quantile lower. A second, independent Stan run settled it: the saved fit and the new Stan run
differ in sigma_0 by z = −2.8 themselves (and mu_bar by 2.8), and greta against the new run shows no sigma_0
difference. The Monte Carlo SEs of these skewed, heavy-tailed scales are somewhat optimistic for both samplers; the
saved fit's sigma_0 was off by its own Monte Carlo error.

## Sampler tuning (mcmc-sampler-tuning skill)

All fits 4 chains, 2,000 warmup + 2,000 draws, one change from the baseline each, greta's `hmc()` with L redrawn every
10 iterations (as the dynamical model). Hardware: `local` the Linux box (2 TensorFlow threads; loaded, so its times
vary), pods A, B, C cpu3c 8 vCPU (8 threads; B about 15% faster than A and C). So compare across hardware by ESS per
1000 leapfrog steps.

| fit | change | where | L | warmup (s) | sampling (s) | rejections (% of draws) | max R-hat | min bulk ESS (parameter) | median bulk ESS | min ESS/s | median ESS/s | min ESS per 1000 steps | median ESS per 1000 steps | ms per step | ε/Σdiag_sd | trajectory (posterior SDs) | lag-1 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| eq_local | baseline, before the likelihood split | local | 30-60 | 454 | 451 | 0 | 1.002 | 1584 (sigma_eps0) | 4874 | 3.52 | 10.8 | 17.6 | 54.2 | 5.01 | 0.085 | 3.8 | 0.19 |
| b0_base | baseline (Stan's parameterisation) | A | 30-60 | 439 | 437 | 0 | 1.004 | 1540 (sigma_x) | 4733 | 3.52 | 10.8 | 17.1 | 52.6 | 4.85 | 0.080 | 3.6 | 0.20 |
| b1_pyrmeans | pyrethroid means centred, M_i ~ N(mu_bar, 1) | local | 30-60 | 584 | 679 | 0 | 1.002 | 1764 (m[2]) | 3918 | 2.60 | 5.8 | 19.6 | 43.5 | 7.55 | 0.092 | 4.1 | 0.23 |
| b2_bgsites | background site effects centred, N(alpha, sigma_0²) | A | 30-60 | 432 | 435 | 0 | 1.002 | 1527 (sigma_eps0) | 4757 | 3.51 | 10.9 | 17.0 | 52.9 | 4.83 | 0.081 | 3.6 | 0.21 |
| b3_biosites | bioassay site effects centred, N(0, sigma_b²) | B | 30-60 | 353 | 373 | 0 | 1.003 | 1499 (sigma_b) | 4626 | 4.02 | 12.4 | 16.7 | 51.4 | 4.14 | 0.081 | 3.6 | 0.20 |
| b4_exptrials | trial exposure effects centred, N(0, sigma_epsx²) | A | 30-60 | 434 | 496 | 0 | 1.017 | 252 (sigma_x) | 1576 | 0.51 | 3.2 | 2.8 | 17.5 | 5.52 | 0.082 | 3.7 | 0.26 |
| b5_abs | 7 half-normal parameters reaching zero as abs(s), s ~ N(0, sd²) | B | 30-60 | 357 | 357 | 0 | 1.005 | 1336 (sigma_x) | 3804 | 3.74 | 10.6 | 14.8 | 42.3 | 3.97 | 0.051 | 2.3 | 0.34 |
| L05_10 | L 5-10 | C | 5-10 | 126 | 87 | 0 | 1.026 | 155 (sigma_eps0) | 432 | 1.78 | 5.0 | 10.3 | 28.8 | 5.80 | 0.094 | 0.7 | 0.81 |
| L10_20 | L 10-20 | C | 10-20 | 187 | 161 | 0 | 1.010 | 341 (sigma_x) | 1247 | 2.12 | 7.7 | 11.4 | 41.6 | 5.37 | 0.082 | 1.2 | 0.62 |
| L20_40 | L 20-40 | C | 20-40 | 323 | 320 | 0 | 1.007 | 817 (sigma_x) | 2992 | 2.55 | 9.3 | 13.6 | 49.9 | 5.34 | 0.078 | 2.3 | 0.37 |
| L40_80 | L 40-80 | C | 40-80 | 596 | 628 | 0 | 1.004 | 2051 (sigma_eps0) | 3904 | 3.27 | 6.2 | 17.1 | 32.5 | 5.23 | 0.079 | 4.7 | 0.23 |

Columns: L, the range the number of leapfrog steps is drawn from; warmup and sampling, wall seconds; rejections,
numerical rejections during sampling as a percentage of the 8,000 draws; max R-hat, rank-normalised, over the 26 main
parameter elements (mu_bar, m, beta_year, the sigmas, alpha, delta0, psi0, psi1, kappa, theta, lambda, tau, rho_h);
min and median bulk ESS (draws) over the same elements; ESS/s, bulk ESS per second of sampling; ESS per 1000 steps,
bulk ESS per 1,000 leapfrog steps of sampling (all four chains at once; hardware-free); ms per step, milliseconds per
leapfrog step of all four chains; ε/Σdiag_sd, the step size in whitened units (dimensionless); trajectory, the median
over free parameters of ε × mean L × diag_sd / Σdiag_sd / posterior SD (posterior SDs per iteration); lag-1, the median
lag-1 autocorrelation of the hyperparameters' free-state draws (dimensionless). Every fit's chains agreed
(`check_chains()`: log-density R-hat ≤ 1.006, none stuck); b5's R-hat over all elements is 1.53 only because the sign
of each s is unidentified, which does not matter for abs(s).

**Measured state of the baseline** (b0_base; `outputs/state_b0_base.csv`):
- Numerical rejections in sampling: 0.
- diag_sd / posterior SD: 0.94-1.07 for most parameters, latent and hyperparameters; 2.4 for logit rho_h, 1.6 for
  kappa, 1.4 for alpha, 1.17 for sigma_xi, 0.86 for theta[1].
- Trajectory per iteration 3.1 to 8.8 posterior SDs (median 3.6); lag-1 autocorrelation median 0.15
  (hyperparameters 0.20; worst sigma_x 0.53, sigma_eps0 0.50, sigma_c 0.48, theta[1] 0.45).
- Correlated blocks (within chains): mu_bar with m[1..3] (mean |r| 0.83; the m's 0.9 with each other, −0.75 with
  mu_bar); alpha with the mean of z_r0 (0.63); theta_t with lambda_t, each pair −0.53; sigma_b with log‖z_rb‖ (−0.51);
  sigma_epsx with log‖z_epsx‖ (−0.45).
- Contraction (median posterior SD of z): z_c 0.93, z_eps0 0.91, z_rx 0.84, z_xi 0.81, z_r0 0.68, z_epsx 0.63,
  z_rb 0.61.
- The lowest-ESS parameters (sigma_x, sigma_eps0, rho_h, sigma_c) belong to no block (|r| ≤ 0.41). The log-scale
  free state of the seven half-normal parameters whose posteriors reach zero (sigma_c, sigma_0, sigma_eps0, sigma_x,
  sigma_xi, psi0, theta) is strongly left-skewed with a heavy tail toward zero: skew −2.2 to −2.8, kurtosis 12-30,
  whitened excursions to −9 to −16 (measured on eq_local).

**Rotations, largest block first (all exact; none adopted):**
1. mu_bar/m: hierarchical centring of the pyrethroid means (b1). The centred means stayed correlated (0.83) because
   their common level trades against the mean bioassay site effect (−0.57) and psi1 (0.55), not mu_bar; the m's ESS
   fell from about 5,500 to 1,800. Rejected.
2. alpha/mean z_r0: background site effects centred on alpha (b2). Same ESS; sigma_0's fell from 3,100 to 2,200.
   Rejected.
3. theta_t/lambda_t (−0.53): no rotation keeps the half-normal × uniform prior; their ESS (4,700-5,900) is not
   limiting, so no prior change is proposed.
4. sigma_b/z_rb and sigma_epsx/z_epsx, contraction about 0.6: centring (b3, b4) made a funnel (r 0.85 and 0.89);
   sigma_b's ESS fell from 3,600 to 1,500, and b4's min ESS from 1,540 to 250. Rejected.
5. The heavy-tailed scales (b5, abs(s)): ε fell by 36%, trajectories shortened, min ESS per step 17.1 → 14.8.
   Rejected.

**Leapfrog steps (pod C, baseline):** min ESS per 1000 steps rises with L to 17.1 at 30-60 and stays 17.1 at 40-80,
while the median falls from 52.6 to 32.5 at 40-80. Chosen: L 30-60 (min ESS per second levels off there). For a
target min ESS, sample longer at L 30-60.

**Prior-change proposals:** none.

## Efficiency against Stan

Bulk ESS of the 26 main parameter elements, per second of the whole run (warmup and sampling), 4 chains unless noted:

| fit | hardware | seconds | draws | min bulk ESS (parameter) | median bulk ESS | min ESS/s | median ESS/s |
|---|---|---|---|---|---|---|---|
| Stan, saved fit (`fit.R` records 3.2 min) | local, 4 cores | 193 | 8,000 | 1144 (sigma_x) | 5412 | 5.9 | 28.0 |
| Stan, same fit rerun | local, 2 cores | 524 | 8,000 | 1144 (sigma_x) | 5412 | 2.2 | 10.3 |
| greta, eq_local | local, 2 threads | 904 | 8,000 | 1584 (sigma_eps0) | 4874 | 1.8 | 5.4 |
| greta, b0_base | pod cpu3c 8 vCPU | 876 | 8,000 | 1540 (sigma_x) | 4733 | 1.8 | 5.4 |
| Stan, seed 7, 8 chains x 5,000 | pod cpu3c 8 vCPU | 336 | 40,000 | 5289 (sigma_x) | 22,271 | 15.8 | 66.5 |

Stan's NUTS (adapt_delta 0.95) takes 127 leapfrog steps per iteration; greta's hmc() takes 45 at a larger step size,
and gets more ESS per draw (min 1,540-1,584 against 1,144 from 8,000 draws). But greta's step costs about 4.9 ms for
four chains whether TensorFlow has 2 threads or 8 (one reading of the pod's CPU use was 2.4 cores), so extra cores do not speed a single
greta fit, while Stan runs a chain per core. An untested option: more chains in one greta fit, if the cost per step is
mostly per-operation overhead rather than arithmetic.

## RunPod

- **Volume:** `ir-cube-greta`, id `x48lck7qih`, EU-RO-1, 20 GB standard, $1.40 a month ($0.07 per GB a month); S3
  endpoint `https://s3api-eu-ro-1.runpod.io`, bucket `x48lck7qih`. Left in place. It holds `joint_v4_greta/pod_run.sh`
  and `joint_v4_greta/jobs/pod{A,B,C,D}/` (about 0.5 GB of fits, also copied to `jobs/` here).
- **Image** `ghcr.io/goldingn/ir_cube-runpod:latest`, used as is.
- **Code delivery without GitHub:** the image's entrypoint runs its command when `JOB` is unset, so a pod created with
  the command `bash /workspace/joint_v4_greta/pod_run.sh <job>` runs `jobs/<job>/job.sh` from the volume. The code
  and data go up with the aws CLI of `~/.local/share/irpod/venv` (profile `runpod`), through `runpod/s3.sh`. No push,
  no image change, no ssh. `pod_run.sh` writes `job.started`, `job.log`, then `job.DONE` or `job.FAILED`, never
  reruns a started job, and then sleeps until the pod is deleted.
- **To launch a job:**
  1. `runpod/launch_batch.sh <job> <fit>:<warmup>:<samples>:<Lmin>:<Lmax>:<seed> ...` (frozen copies of `model.R`,
     `fit.R`, ir_cube's `R/greta_setup.R` and `R/chain_checks.R`, and the data; fits run one after another).
  2. Check `list-cpu-types` (include AVAILABILITY, product POD, vcpuCount 8) lists EU-RO-1, then create the pod:
     `{"name": "greta-<job>", "image": "ghcr.io/goldingn/ir_cube-runpod:latest", "cloud": "SECURE",
     "cpu": {"id": "cpu3c", "vcpuCount": 8}, "dataCenterIds": ["EU-RO-1"], "mounts": {"network":
     [{"volumeId": "x48lck7qih", "path": "/workspace"}]}, "cmd": ["bash", "/workspace/joint_v4_greta/pod_run.sh",
     "<job>"], "disk": 20}`.
  3. `runpod/watch_job.sh <job>` in the background (exits on DONE or FAILED, or if not started within 35 min).
  4. On DONE: delete the pod, then `runpod/s3.sh cp` (or `sync`) the fits down from `s3://x48lck7qih/joint_v4_greta/jobs/<job>/`.
- **Pods** (all cpu3c, 8 vCPU, EU-RO-1, $0.24/h; jobs started 1.0-1.5 min after creation):

| pod | job | created | deleted | cost |
|---|---|---|---|---|
| A `fs77wchxa5fp7y` | b0_base, b2_bgsites, b4_exptrials | 10:30 | 11:17 | $0.19 (billed) |
| B `bxome6ixdqhv9p` | b3_biosites, b5_abs | 12:07 | 12:33 | about $0.10 |
| C `f2zgru2x427zic` | L05_10, L10_20, L20_40, L40_80 | 12:09 | 12:51 | about $0.17 |
| D `qcukshgqfob7av` | Stan, seed 7 (installs rstan, 0.9 min compile, 5.6 min sampling) | 12:35 | 12:46 | about $0.04 |

  Total about $0.50 (RunPod's billing so far shows pod A only, $0.19). No pods left running.
- **Availability:** `list-data-centers` showed EU-RO-1 HIGH for every CPU type, but `list-cpu-types` at 8 and 16
  vCPU often listed no EU-RO-1 capacity, and cpu5c never in EU-RO-1 at 8 vCPU, so cpu3c (the fallback) was used. Two
  creates failed with "There are no longer any instances available" (cpu5c at 09:31, cpu3c at 10:31), treated as
  RunPod-side; the per-vCPU listing is the one to trust.
