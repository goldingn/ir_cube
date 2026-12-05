# Sampler tuning of f3a_splPDEN (joint_cond.stan), 4 Dec 2026

All fits: rstan 2.32, 4 chains, 1000 warmup + 2000 draws, seed 2026, adapt_delta 0.95, max treedepth 12 (as
runpod/pod_fit_cond.R), on the Linux box, 2 at a time. Driver fit_diag.R (saves the whole stanfit); job folders jobs/<tag>/;
summaries analyse_fit.R, table.R, compare_post.R (posterior means against b0: max |z| 1.9, all variants the same model).

## Where the divergences were
b0 (exact rerun of the reported fit: same 10 divergences, 9 in chain 3): all at the bottom of c1_s (spline log hazard at
k = 0; every one below the 1% quantile, most below 0.1%) with tau_s in its top 5%: the ridge c1_s = c_4 - tau_s (dz_1 + dz_2
+ dz_3). Few populations have k near 0 (latent k: min 0.07, 10% quantile 0.10), so c1_s is fixed only through the
better-identified c_4 (posterior SD 0.21 against 0.34) minus the scaled increments. b0's chain 3 stuck there: its c1_s 0.1%
quantile was -4.55 against -3.8 in every other fit. Not where expected: ell_D vs eta_chl (r -0.14), mu_x vs site/trial
effects (r -0.42, no divergences there).

Slowest parameters (all fits): sigma_x, sigma_epsx, sigma_eps0 (lag-1 0.6-0.7). They trade against each other
(r(log sigma_x, log sigma_epsx) -0.47) and against single z's of the 23 sites that have one trial (r up to 0.43): there only
sigma_x z_rx[s] + sigma_epsx z_epsx[j] (and the same for background) is identified.

## Fits
| fit | change (all exact) | div | total min | sampling min | max Rhat | min bulk ESS | min ESS/s | median ESS/s | mean leapfrog by chain |
|---|---|---|---|---|---|---|---|---|---|
| b0 | none | 10 | 32.7 | 20.0 | 1.005 | 799 sigma_x | 0.67 | 2.85 | 255/230/127/253 |
| r1 | intercept shears: alpha, beta_f, mu_x, mu_f sampled as the levels after adding the mean of their non-centred effects | 1 | 31.7 | 19.5 | 1.008 | 681 sigma_x | 0.58 | 2.71 | 255/130/255/127 |
| r2 | spline anchored at c_4 (c1_s = c_anc - tau_s sum dz_1..3) | 0 | 28.2 | 19.1 | 1.008 | 776 sigma_epsx | 0.68 | 2.42 | 255/127/127/127 |
| r3 | site/trial SD pairs as total variance V ~ Gamma(1, 1/2) and share s ~ Beta(1/2, 1/2); single-trial sites' (z_site, z_trial) rotated by the angle of the SDs | 8 | 21.6 | 11.0 | 1.006 | 702 sigma_eps0 | 1.06 | 3.47 | 127/127/127/127 |

Units: minutes wall clock (sampling = slowest chain's sampling phase); ESS = bulk ESS over the 8000 draws of 34
hyperparameters; ESS/s per second of sampling. r3's divergences were again at low c1_s / high tau_s / small ||dz_s||.

Readings. r2 removes the spline divergences (r(sampled coordinate, log tau_s) -0.45 -> -0.18). r3 gives every chain step
size ~0.03 and tree depth 7 (127 leapfrog steps), so sampling took 11 min against 20, min ESS/s +58%; ESS per draw of the
slow SDs did not rise (lag-1 still 0.6-0.7), so the gain is cost per draw. The 127/255 split is a threshold near step size
0.028, so part of a single fit's speed difference is chance. r1 gained nothing: dropped.

## Recommendation
models/recommended.stan = r2 + r3 (diff: recommended.diff against ../joint_cond.stan). Same model and same priors; the
parameter names the driver extracts are unchanged (c1_s, sigma_*, z_* become transformed parameters). Not fitted as a
combination (4-fit budget). Next steps, in order: fit it once to confirm 0 divergences and ~11 min sampling; then try
Stan's default adapt_delta 0.8 (the driver's 0.95 shrinks the step size; with the spline divergences gone it may no longer
be needed). max_treedepth 12 is never reached (max depth 8). No prior change proposed.

Still slow: sigma_x, sigma_epsx, sigma_eps0 against z's of trials with strong data (inverted funnels); next rotation to try
is centring those trials' effects (mixed parameterisation by data per trial).
