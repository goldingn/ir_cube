# The final hut model in greta: port, exactness, posterior and evidence against Stan, sampler tuning (6-7 Dec 2026)

The final hut model, feedfin (Stan fit `f3a_splPDENL_v7_feedfin`: spline k form, killing, feeding and entering
jointly), and the k-form comparison models (`kf_spl_fin`, `kf_lin_fin`, `kf_cfix_fin`, `kf_cfree_fin`: mortality only,
PBO arms excluded, feedfin's killing terms; spline, linear, Churcher et al. fixed at their medians, Churcher et al.
refitted with their priors) ported from `../share_v1/joint_cond.stan` to greta 0.6 (`~/R/greta06-lib`, the ir_cube
repository's `R/greta_setup.R`), sampled with greta's `hmc()`. Nothing in the Stan code or the epi-impact worktree was
edited. Everything ran on the Linux box (no RunPod). Times are AWST. Outputs (data, fits, logs) are under
`~/ir_cube_checks/2026-11-30_epi_impact/dual_ai/greta_final/`, not in git.

## Result in brief

- **Exact.** greta's log density equals Stan's to 1.6e-9 nats (totals about 3e5) and its gradient to 1.2e-11, at 200
  Stan posterior points per model, untempered and at stepping-stone weights 0.3 and 0.02, for feedfin and the four
  k-form models, with the final sampler parameterisation; also at 200 draws of a greta fit.
- **Posteriors agree.** z-scores of means and 2.5%/97.5% quantiles, greta against Stan: feedfin (final model) 4 of 234
  beyond 2, none beyond 3; k-form models 4-11 of 108-159 beyond 2, at most 2 beyond 3 (a scale's 2.5% quantile near 0,
  a prior-only element). Region 5's mu[5] and beta[5] came out higher in early greta runs (by under 0.1 posterior SD),
  not in the final runs; read as Monte Carlo variation.
- **Log marginal likelihoods agree** (stepping stones, 20 rungs): spline −1445.69 (greta) / −1445.90 (Stan), linear
  −1451.46 / −1450.63, Churcher fixed −1468.11 / −1468.37, Churcher refitted −1465.83 / −1465.62; |z| at most 1.1. Same
  ranking: spline best by about 5-6 nats over linear and about 20 over the Churcher forms.
- **Tuning (feedfin).** Two exact reparameterisations: the feeding and entering site/trial SDs as total variance and
  share with single-trial sites rotated (as Stan does for mortality), and six free coordinates shifted to near the
  posterior, which greta's warmup needs because it estimates the mass matrix from all warmup draws, including the walk
  in from initial values. Min bulk ESS per second of the whole run 0.126 to 0.259 on the loaded box (min ESS per 1000
  leapfrog steps 5.1 to 11.4); with warmup 1000, 0.564 against Stan's 0.438 run at the same time. With Stan's
  parameterisation one greta chain in four can stay stuck at its initial values. No prior changes.
- The k-form models were not tuned; there Stan is 3-4 times faster than greta except the spline model (greta 0.51, Stan
  0.42 min ESS/s).

## Files

| file | what |
|---|---|
| `model.R` | the greta model, `build_hut_model(d, k_form, weight)`; the beta-binomial with a weight, `betabinomial_p_rho_limit()`; Stan's `neg_binomial_2_log`, `negbinomial2_log()`; the B-spline basis as a greta operation; `hut_loglik()` in R for the stepping stones |
| `export_data.R` | freezes each fit's Stan data (`data/stan_<fit>.rds`, checked to be the hard-coded configuration) and the greta data (`data/<fit>.rds`: PBO arms dropped where Stan gave them no likelihood) |
| `stan_points.R` | 200 posterior points per model from a short Stan run keeping every parameter (`outputs/stan_points_<fit>.rds`) |
| `check_density.R` | log density and gradient, greta against Stan, at those points, untempered and tempered (`outputs/check_density_<fit>.csv`) |
| `check_hut_loglik.R` | the stepping stones' hut log-likelihood in R against Stan's generated `ll_*` |
| `check_rejections.R` | log density and gradient finite at Stan's points moved 0.5-3 posterior SDs (the rejections below) |
| `check_score.R`, `stan_score.R` | the score identity: the mean over a fit's draws of the gradient of the log density is 0 in every coordinate (greta's fits; a Stan fit) |
| `shift_constants.R` | the shifts of feedfin's sampler parameterisation (tuning, below) |
| `fit.R` | one greta fit: 4 chains, `hmc(Lmin, Lmax)`, warmup timed apart from sampling, `check_chains()` |
| `stepping_stone.R`, `run_steps.sh` | the stepping-stone log marginal likelihood, as `pod_ss_cond.R`, one step per R process |
| `stan_reference.R` | the Stan fits rerun with chains kept (same seed, the same draws as the saved fits), for Monte Carlo SEs and timing |
| `compare.R` | greta against Stan: z-scores of means and quantiles, efficiency (`outputs/compare_*.csv`, `outputs/efficiency.csv`) |
| `compare_ml.R` | the log marginal likelihoods, greta against Stan, in total and per step (`outputs/ml_comparison.csv`, `outputs/ml_steps.csv`) |
| `analyse_fit.R` | the sampler's measured state per fit, by the mcmc-sampler-tuning skill (`outputs/tuning_table.csv`, `outputs/state_<job>.csv`) |
| `launch_job.sh` | runs a fit or stepping stones from frozen copies of the code, in its own tmux session under a memory cap |

## The port

`build_hut_model(d, k_form, weight)`: one model; the only choices are the k form (`"spline"`, `"linear"`,
`"churcher_fixed"`, `"churcher_refit"`) and the weight. The Stan file's options are hard-coded at the final
configuration (Dirichlet-multinomial counts, era shifts, trial share effects, share shift per year of use by net type,
East PBO share as a deviation, additive resistance scaling by region and An. funestus for killing, feeding and
entering, product effects on the whole net hazard, no dual-AI arm effects, feeding hazard form with one power per
insecticide term and rho by hut design, entering negative binomial with site, trial and block effects and one power per
insecticide term); `export_data.R` checks every flag of the five Stan data lists against it. Whether the model is the
joint one (feeding and entering) or mortality-only is set by the data: feedfin's carry feeding and entering counts and
PBO arms, the k-form data carry neither (Stan gave their PBO arms weight 0, so they are dropped from the greta data).

Free state: Stan's. Positive parameters on the log scale, (0, 1) on the logit scale; rho_h and rho_fed as their
logits with normal priors (Stan's logit-normal with its Jacobian). Stan's sampler parameterisation is kept: background
and exposure SD pairs as total variance V ~ Exp(1/2) and share s ~ Beta(1/2, 1/2), single-trial sites' (site, trial)
effects rotated by the angle of the SDs, and the spline sampled through its 4th coefficient, whose prior is written as
c_1's prior given the increments (c_anc | tau, dz ~ N(c1_mean + tau (dz_1 + dz_2 + dz_3), 1.5^2): exact, unit
Jacobian).

Left out, because they are prior-only in Stan for these data (normalised priors, so no effect on the posterior of the
rest or on the evidence): sigma_xi (no dual-AI arm effects, K = 0), rho_f (Dirichlet-multinomial counts), z_e (81; no
population deviations), z_a of 1 and z_b of 14 masked sites, eta0 and eta1 (spline), eta0, eta1 and eta_chl (Churcher),
and in the mortality-only models phi, delta_E, ell_B (no PBO arms) and the feeding and entering resistance scalings
(Stan's lr_main[1:2]). Vector parameters keep all elements (T_half, beta_f, gamma_f, z_nu), so their PBO elements are
prior-only in the mortality-only models, as in Stan.

Numerically equivalent forms: k = inv_logit(−u) for Stan's 1 − inv_logit(u); min(HP, HD) as (HP + HD − |HP − HD|) / 2;
the cubic B-spline basis by Cox-de Boor in TensorFlow (`tf_bspline3()`, a greta operation, with Stan's clamp of k); x^g
with 0 at x = 0 (Stan's `powz`) as exp(g log x) with log x from its factors, and log x replaced by −1e4 where the data
indicator `positive` is 0 (the power underflows to 0); see the rejections below. Churcher et al.'s curves as hazards
with softplus, HP = log(1 + exp(a (log k − log b))) for Stan's −log(1 − P(k)) and HD = log(1 + exp(alpha_1 + alpha_2
P(k))) for −log(1 − dual-AI mortality): the same values, but Stan's form overflowed to Inf (and min(HP, HD) to NaN)
at the Churcher priors' extremes, which the stepping stones' smallest weights reach (the first Churcher refitted
stepping-stone run failed at its second rung; rerun).

feedfin's sampler parameterisation goes further than Stan's (the tuning below; exact, the same posterior): the
feeding and entering site and trial SD pairs are sampled as V and s with single-trial sites rotated, as background and
exposure are; and six parameters' free coordinates are shifted by constants (`shift_constants.R`): alpha, logit rho_h
and logit rho_fed as theta = c + theta', isp_det, zeta_dc and tau_s as theta = exp(c) theta', with theta' given the
prior that leaves theta's unchanged. Without `d$shift` (the k-form data) the shifts are 0.

**The beta-binomial with a weight.** "The custom beta-binomial" is `betabinomial_p_rho_limit()` of
`../joint_v4_greta/model.R`: a greta distribution of its own (built on `greta::.internals`) with the shapes of
`betabinomial_p_rho()` (`R/functions.R`, which itself returns greta's `beta_binomial()` and cannot switch on a
parameter's value), Stan's clamp of p and the binomial limit below rho = 1e-8. Copied into `model.R` with one
addition, `weight`: the log density times a fixed weight, for stepping stones; `weight = 1` (the default) skips the
multiplication, so the log density is the same as before. It carries every likelihood term of the mortality model (own
and nearby bioassays, hut arms) and feeding. Only the hut mortality arms take the weight, as in Stan's stepping stones
(`temper_*`: hut arms only).

**The negative binomial.** Entering uses `negbinomial2_log()`, Stan's `neg_binomial_2_log_lpmf` written out on the log
scale. greta's `negative_binomial(size, prob)` was tried first: with prob = phi / (phi + exp(eta)), prob rounds to 1
when the insecticide term is large, and the log density is −Inf where Stan's is finite (at greta's initial values the
model was −Inf). It has no weight: it is in feedfin only, whose evidence is not computed, and Stan's stepping stones do
not temper it.

## Exactness against Stan

`check_density.R`: at 200 posterior points per model (`stan_points.R`: a short Stan run, 4 chains x (300 warmup + 50
draws), seed 11, every parameter kept, since the saved fits lack z_d, z_a, z_b, the raw effects and, for the k-form fits,
lr_main), Stan's log density on its unconstrained scale with Jacobians (`log_prob`, `grad_log_prob`,
`adjust_transform = TRUE`, the compiled model of the k-form job) against greta's on its free state. Two known
differences are taken off: Stan's nearby-bioassay term is the beta-binomial kernel (greta's is the full beta-binomial,
larger by the parameter-free sum of lchoose(N, X) + lgamma(phi_n) − lgamma(N + phi_n)), and Stan's prior-only parameters
(above) add their own log prior. Tempered: Stan's temper_untr, temper_pyr, temper_dual (and temper_pbo for feedfin) and
greta's weight both 0.3, then both 0.02.

Largest absolute differences over the 200 posterior points (log density in nats; Stan's log densities there are
about +3.0e5, almost all of it the nearby-bioassay kernel's lgamma terms, so the differences are about 5e-15 relative):

| model | weight | log density, greta − Stan | gradient, greta − Stan | largest gradient |
|---|---|---|---|---|
| feedfin | 1 / 0.3 / 0.02 | 1.6e-9 / 1.6e-9 / 1.6e-9 | 1.2e-11 / 1.2e-11 / 1.2e-11 | 158 |
| kf_spl_fin | 1 / 0.3 / 0.02 | 1.1e-9 / 9.3e-10 / 8.5e-10 | 7.2e-12 / 2.4e-12 / 2.7e-13 | 105 |
| kf_lin_fin | 1 / 0.3 / 0.02 | 9.3e-10 / 1.0e-9 / 1.0e-9 | 7.1e-12 / 3.3e-12 / 1.7e-13 | 82 |
| kf_cfix_fin | 1 / 0.3 / 0.02 | 1.0e-9 / 8.9e-10 / 1.0e-9 | 7.0e-12 / 2.2e-12 / 2.6e-13 | 93 |
| kf_cfree_fin | 1 / 0.3 / 0.02 | 1.0e-9 / 1.2e-9 / 1.2e-9 | 7.8e-12 / 2.3e-12 / 1.5e-13 | 84 |

Off the posterior (`outputs/check_density_<fit>.csv`): rho_h = 0.9 and very large and small exposures agree to
2e-9 (gradients up to 8e6 at the large exposure, agreeing to 4e-9); rho_h = 1e-7 and 5e-9 (either side of the
binomial switch) differ by up to 4e-6, as joint_v4_greta found (greta's lgamma-difference lbeta against Stan's).

The check was run on feedfin before and after the fix below (feeding and entering powers from log x): the same
maxima both times.

The final `model.R` (with feedfin's sampler parameterisation from the tuning below) was checked the same way, Stan's
points mapped to its free state: shifted coordinates less their constants; the feeding and entering SD pairs as
V = sigma_site^2 + sigma_trial^2, s = sigma_site^2 / V, their raw effects by the inverse rotation. On the free scales
(log V, logit s) -> (log sigma_site, log sigma_trial) has Jacobian determinant −1/4 and the rotation 1, so greta's log
density is Stan's minus log 4 per pair; gradients are compared on the coordinates mapped directly. Largest absolute
differences over the 200 points, weights 1, 0.3 and 0.02: feedfin 1.6e-9 (log density) and 1.2e-11 (gradient); the
k-form models 1.2e-9 and 7.7e-12. And at 200 draws of greta's own fit `b1_feedfin` (Stan's parameterisation; Stan's
prior-only parameters at a Stan point's values): 1.7e-9 and 1.6e-11.

The stepping stones' hut log-likelihood in R (`hut_loglik()`, `check_hut_loglik.R`) equals Stan's generated
ll_untr + ll_pyr + ll_dual to 2.5e-12 at 1,000 draws of each saved k-form fit.

**A numerical problem found and fixed.** feedfin's first greta fit rejected 25-28% of proposals in sampling (the
progress bar; the fit was stopped). `check_rejections.R` (Stan's posterior points moved by 0.5-3 posterior SDs per
coordinate): at 2 SDs, 49 of 200 points had a finite log density but a NaN gradient in every variable feeding the
insecticide hazard. The cause: x^g in the feeding and entering terms (Stan's `powz`), with x the pyrethroid part of
the net hazard computed as Stan does, H − Hc, which can cancel or underflow to 0 for a treated arm, where the gradient
of x^g is infinite (Stan's `powz` returns 0 with gradient 0 there). Now x^g = exp(g log x), log x computed from its
factors (log exposure, log product effect, log g_r(k), log decay; PBO nets as the log of their hazard, masked to log 1
at other arms): the same values to rounding, finite gradients. After the fix: 0 of 200 points non-finite at 0.5, 1 and
2 SDs.

## Posteriors against Stan

`compare.R`: each compared parameter element's mean, 2.5% and 97.5% quantile, greta minus Stan over the combined
Monte Carlo SE (`posterior::mcse_mean`, `mcse_quantile`, from each sampler's chains). Stan: `stan_reference.R`, the
saved fits rerun with chains kept (same model binary, data, settings, seed 2026). For the four k-form fits the reruns
reproduce the saved fits (the same means of every saved parameter). For feedfin they do not (0 of 46 parameters): the
saved feedfin fit was sampled (18:40-19:06 on 6 Dec) from a model compiled before the 19:37 change to the linear form,
so the binary differs; the rerun agrees with the saved fit within Monte Carlo error (0 of 80 mean z-scores beyond 2,
largest 1.8) and is used as Stan's run with chains kept. greta: 4 chains x (2000 warmup + 2000 draws), L 30-60, seed 1.

| model | greta fit | elements | z-scores | beyond 2 | beyond 3 | largest |z| |
|---|---|---|---|---|---|---|
| kf_spl_fin | b0_kf_spl | 53 | 159 | 11 | 0 | 2.8 (beta[1], 97.5%) |
| kf_lin_fin | b0_kf_lin | 42 | 126 | 4 | 2 | 4.3 (sigma_nu, 2.5%) |
| kf_cfix_fin | b0_kf_cfix | 36 | 108 | 6 | 0 | 2.4 (sigma_0, 97.5%) |
| kf_cfree_fin | b0_kf_cfree | 40 | 120 | 5 | 1 | 3.3 (mu[4], 97.5%) |
| feedfin | b1_feedfin | 78 | 234 | 5 | 0 | 2.9 (beta[5], mean) |
| feedfin | b2_feedfin | 78 | 234 | 8 | 2 | 3.3 (mu_c0, 97.5%) |
| feedfin | b5_feedfin | 78 | 234 | 9 | 1 | 3.2 (beta_f[2], 2.5%) |
| feedfin | h2h_final (final model and settings) | 78 | 234 | 4 | 0 | 2.6 (mu[3]) |

Columns: elements, parameter elements compared (every Stan parameter with a greta counterpart, scalar and vector
elements; m without its fixed reference; derived ones such as sigma_0 and c_spl included); z-scores, 3 per element;
beyond 2 and 3, the count with |z| above 2 and 3 (about 5% and 0.3% expected by chance). The k-form z-scores beyond 3 are
quantiles of a scale whose posterior reaches zero (sigma_nu's 2.5%), a prior-only element (beta_f[3], the PBO share in
a model without PBO arms, 97.5%: Stan's ESS of 15,970 from 8,000 draws makes its MCSE optimistic) and mu[4]'s 97.5%.

feedfin's greta fits are the tuning runs below (b1 Stan's parameterisation; b2 and b5 the changes kept). One
difference recurs: region 5's (Ethiopia's) resistance-scaling terms mu[5] and beta[5] are higher in greta. Posterior
mean (MCSE), every feedfin run with chains kept:

| run | mu[5] | beta[5] |
|---|---|---|
| Stan, seed 2026 | 0.678 (0.008) | 0.821 (0.008) |
| Stan, seed 7, adapt_delta 0.95 | 0.684 (0.005) | 0.837 (0.006) |
| Stan, seed 11 | 0.687 (0.007) | 0.844 (0.008) |
| greta b1 | 0.712 (0.010) | 0.865 (0.013) |
| greta b2 | 0.720 (0.012) | 0.873 (0.014) |
| greta b3 | 0.696 (0.012) | 0.864 (0.015) |
| greta b4 (warmup 4000) | 0.684 (0.009) | 0.833 (0.012) |
| greta b5 | 0.696 (0.008) | 0.855 (0.010) |
| greta L15_30_b5 | 0.705 (0.014) | 0.874 (0.016) |
| greta W1000_b5 | 0.681 (0.008) | 0.832 (0.010) |
| greta h2h_final | 0.685 (0.008) | 0.838 (0.010) |

Posterior SDs (Stan): mu[5] 0.46, beta[5] 0.70. The early greta runs were higher by up to 0.04 (mu[5]) and 0.05
(beta[5]), under 0.1 posterior SD. The greta runs spread (0.681-0.720) more than their MCSEs allow, so those MCSEs
(and likely Stan's) are optimistic for this direction; the runs with the final model and settings (W1000_b5,
h2h_final), and b4 (the longest warmup), match Stan. Both samplers pass the score identity (the mean gradient of the log density over the
draws, which is 0 under the target, `check_score.R`, `stan_score.R`): mu[5] z = 0.04 (b1), 0.98 (b5), 0.34 (Stan);
beta[5] −0.50, −1.63, 1.09; over all coordinates 0 (b1), 0 (b5) and 0 (Stan) beyond |z| = 4. The log density is exact
at both samplers' draws (above). I read it as Monte Carlo variation in a slowly mixing direction (mu[5] and beta[5]
are correlated, r 0.58 within chains), not a difference in target.

## Log marginal likelihoods against Stan

`stepping_stone.R`, as share_v1's `pod_ss_cond.R`: 20 rungs t_k = (k / 20)^3, k = 0, ..., 19, each a fit of the
model with the hut mortality arms' likelihood to the power t_k (the weight), 4 chains x (500 warmup + 600 draws),
seed 3000 + k; log r_k = log mean exp((t_(k+1) − t_k) ll) over the draws, ll the hut log-likelihood (`hut_loglik()`),
and its SE by the delta method with ll's bulk ESS. greta L 30-60, 2 threads, one step per R process (`run_steps.sh`),
about 9-16 minutes a step on the loaded box (192-235 minutes a model). `compare_ml.R`:

| model | greta | SE | Stan | SE | greta − Stan | z | greta − spline | Stan − spline |
|---|---|---|---|---|---|---|---|---|
| kf_spl_fin | −1445.69 | 0.47 | −1445.90 | 0.57 | 0.21 | 0.28 | 0 | 0 |
| kf_lin_fin | −1451.46 | 0.38 | −1450.63 | 0.63 | −0.83 | −1.12 | −5.77 | −4.73 |
| kf_cfix_fin | −1468.11 | 0.38 | −1468.37 | 0.33 | 0.26 | 0.52 | −22.42 | −22.47 |
| kf_cfree_fin | −1465.83 | 0.41 | −1465.62 | 0.43 | −0.22 | −0.36 | −20.14 | −19.71 |

Log marginal likelihoods in nats; z, greta − Stan over the combined SE. The ranking and the differences from the
spline agree: the spline model has the highest evidence by about 5-6 nats over the linear and about 20 over both
Churcher forms. Per step, 5 of the 80 step z-scores are beyond 2 (4 expected), largest kf_cfree_fin's first step
(t = 0 to 0.000125, the prior: z = 5.0, −0.358 against −0.395), where greta rejected 89 of 2,400 proposals (Stan: 116
divergent transitions) with an ESS of 222: its SE is likely optimistic, and the step is 0.04 nats. greta's numerical
rejections over all steps: 0 (spline), 0 (linear), 83 (Churcher fixed), 191 (Churcher refitted), all at small t, where
the Churcher priors (N(0, 10^2)) dominate (steps 1-5, t up to 0.008); Stan had 113 and 264 divergent transitions in
all.

## Sampler tuning

By the mcmc-sampler-tuning skill. Measure: the smallest bulk ESS over the main parameters (every parameter but the
latent blocks of more than 15 elements) per second of the whole run, warmup included; 4 chains x 2000 draws, greta's
`hmc(Lmin, Lmax)`, 2 TensorFlow threads; `analyse_fit.R` (`outputs/tuning_table.csv`, the sampler's state per fit in
`outputs/state_<job>.csv`). The box was shared with other sessions (load 1-16), and the time per leapfrog step ranged
8-25 ms for the same model, so seconds compare runs only roughly; "per 1000 steps" (min ESS per 1000 sampling
leapfrog steps per chain) does not depend on load. Only exact reparameterisations were tried; no prior was changed and
none is proposed.

**k-form models.** No tuning needed: with Stan's parameterisation, warmup 2000, L 30-60, min ESS 1637-2063 of 8000
draws, R-hat at most 1.01, 0-1 numerical rejections; trajectories 3.3-4.8 posterior SDs; no correlated block limits
them (kf_cfree_fin's Churcher parameters correlate, chf_al1 with chf_al2 r = −0.96 and chf_a with chf_b 0.89, but its
lowest ESS is sigma_c's).

**feedfin.** 937 free coordinates.

| run | change | warmup s | sampling s | min ESS (parameter) | median ESS | min ESS/s | per 1000 steps | R-hat max |
|---|---|---|---|---|---|---|---|---|
| b1 | Stan's parameterisation (after the x^g fix), warmup 2000, L 30-60 | 2286 | 1338 | 455 (sigma_ct) | 1834 | 0.126 | 5.1 | 1.01 |
| b2 | b1 + feeding and entering SDs as V and s, single-trial sites rotated | 2105 | 1339 | 594 (s_c) | 1624 | 0.173 | 6.6 | 1.01 |
| b3 | b2 + feeding and entering insecticide terms centred | 2222 | 2226 | 513 (s_c) | 1491 | 0.115 | 5.7 | 1.01 |
| b4 | b2, warmup 4000 | 3775 | 1085 | 643 (s_c) | 2146 | 0.132 | 7.1 | 1.01 |
| L60_120_b2 | b2, L 60-120 | 3875 | 3757 | 99 (beta_f[3]) | 468 | 0.013 | 0.5 | 1.04 |
| b5 | b2 + six free coordinates shifted | 2533 | 1440 | 1027 (sigma_ct) | 2900 | 0.259 | 11.4 | 1.004 |
| L15_30_b5 | b5, L 15-30 | 759 | 483 | 390 (lr_feed) | 998 | 0.314 | 8.7 | 1.016 |
| W1000_b5 | b5, warmup 1000 | 701 | 742 | 866 (sigma_ct) | 2914 | 0.600 | 9.6 | 1.007 |

Columns: seconds of the whole 4-chain run; ESS of 8000 draws; min ESS/s, min ESS over warmup + sampling seconds.

What the sampler's state showed in b1: within-chain correlated blocks lam_fed, zeta_fc[1], lr_feed, ell_B and phi
(|r| up to 0.91); alpha with the mean of z_r0 (−0.72); V_x with the size of z_rx (−0.66); beta_f (0.65); lam_det with
lr_enter (0.64); sigma_c0 with sigma_ct (−0.54); the lowest ESS the feeding and entering SDs. b2 gave those SDs
Stan's own treatment of the mortality SDs (+37% min ESS/s), and was kept. b3 centred x^zeta on the Stan fit's
typical x (lam' (x / c)^zeta, exact): the lam-zeta correlation fell (0.91 to 0.72) but min ESS per step fell too; it
was reverted. The step size stayed small (whitened 0.03) because greta's mass matrix was wrong for six parameters: its
tuned scale was 2.4-6.2 times their posterior SD (logit rho_h 6.2, isp_det 5.5, logit rho_fed[1] 4.8, logit
rho_fed[2] 2.9, zeta_dc[1] 2.7, alpha 2.7, tau_s 2.4). greta's warmup estimates the mass matrix from every warmup draw
from the first (its Welford sums are never reset), so it includes the walk in from greta's initial values near 0 on
the free scale, which for these parameters is far from the posterior (logit rho_h: posterior mean −3.66, SD 0.12). b5
shifts their free coordinates to near the posterior (exact; above): the tuned scales of the six fell to 0.95-2.8 times
the posterior SD, the whitened step size rose from 0.033 to 0.046, the trajectory from 1.4 to 2.1 posterior SDs, and min
ESS per step doubled (6.6 to 11.4); kept. With the shifts warmup is shorter: 1000 iterations give 9.6 per 1000 steps
(against 11.4 with 2000) at half the warmup, and all R-hat below 1.01. L: 60-120 was much worse (step size halved
in warmup, 19-42% of early warmup proposals rejected, R-hat up to 1.04), 15-30 gave fewer ESS per step (8.7 against
11.4) and R-hat 1.016. Chosen: b5's parameterisation (now `model.R`), warmup 1000, L 30-60.

The shift constants are the Stan fit's posterior means of the six free coordinates (`shift_constants.R`). Used without
Stan, they would come from a short pilot fit; any value near the posterior does.

**Head to head** (04:14-05:02 AWST, box otherwise quiet, load 1-5): the final model (warmup 1000, L 30-60, seed 2)
and Stan (`stan_reference.R`, seed 11, 4 cores) at the same time, then Stan's parameterisation in greta (b1's
model.R with the final x^g; warmup 2000, L 30-60, seed 2).

| run | warmup s | sampling s | min bulk ESS | min ESS/s | R-hat max | numerical rejections / divergences |
|---|---|---|---|---|---|---|
| greta, final (h2h_final) | 840 | 1009 | 1043 (lr_feed) | 0.564 | 1.004 | 0 |
| Stan (seed 11; wall) | | | 870 (sigma_ct) | 0.438 (1985 s) | | 2 divergent |
| greta, Stan's parameterisation (h2h_before2) | 884 | 646 | | | 1.075 | 2000: one chain stuck |

min bulk ESS: over the parameters `compare.R` compares (Stan's: over the parameters its reference run keeps). In
h2h_before2 one chain never left its initial values (mean log density −2.3e8: all 2000 sampling proposals rejected);
a first attempt with b1's model.R as it was (h2h_before) had 28% of proposals rejected in sampling and was stopped. So
with Stan's parameterisation greta's warmup can fail outright; b1 (seed 1, 4 chains fine) is the before case: 0.126
min ESS/s on the loaded box, 5.1 per 1000 steps, against 11.6 per 1000 steps for the final model here. The final
model's posterior against Stan (h2h_final against Stan seed 2026, `compare.R`): 4 of 234 z-scores beyond 2, none
beyond 3, largest 2.6.

**Efficiency against Stan** (Stan: `stan_reference.R`, 4 chains x (1000 warmup + 2000 draws), 4 cores; greta 2
threads), min ESS per second of the whole run, from `compare.R` (`outputs/efficiency.csv`):

| model | greta | Stan |
|---|---|---|
| kf_spl_fin | 0.51 | 0.42 |
| kf_lin_fin | 0.74 | 2.25 |
| kf_cfix_fin | 0.75 | 3.03 |
| kf_cfree_fin | 0.65 | 2.23 |

| feedfin, Stan's parameterisation (b1) | 0.126 | 0.228 |
| feedfin, final (b5; h2h_final, head to head) | 0.259; 0.564 | 0.228; 0.438 |

Runs at different times of the night under different load, except the head-to-head pair. The k-form models in
greta are warmup 2000, L 30-60, Stan's parameterisation, not tuned further; Stan is 3-4 times faster on three of them
(the shifts that helped feedfin could be added to their data: their alpha and logit rho_h had tuned scales 1.5 and 2.5
times their posterior SDs).
