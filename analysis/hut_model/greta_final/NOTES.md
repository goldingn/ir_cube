# The final hut model in greta: port, exactness, posterior and evidence against Stan, sampler tuning (6-7 Dec 2026)

The final hut model, feedfin (Stan fit `f3a_splPDENL_v7_feedfin`: spline k form, killing, feeding and entering
jointly), and the k-form comparison models (`kf_spl_fin`, `kf_lin_fin`, `kf_cfix_fin`, `kf_cfree_fin`: mortality only,
PBO arms excluded, feedfin's killing terms; spline, linear, Churcher et al. fixed at their medians, Churcher et al.
refitted with their priors) ported from `../share_v1/joint_cond.stan` to greta 0.6 (`~/R/greta06-lib`, the ir_cube
repository's `R/greta_setup.R`), sampled with greta's `hmc()`. Nothing in the Stan code or the epi-impact worktree was
edited. Everything ran on the Linux box (no RunPod). Times are AWST. Outputs (data, fits, logs) are under
`~/ir_cube_checks/2026-11-30_epi_impact/dual_ai/greta_final/`, not in git.

## Result in brief

RESULTS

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
indicator `positive` is 0 (the power underflows to 0); see the rejections below.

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
maxima both times. FINAL_CHECK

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

Columns: elements, parameter elements compared (every Stan parameter with a greta counterpart, scalar and vector
elements; m without its fixed reference; derived ones such as sigma_0 and c_spl included); z-scores, 3 per element;
beyond 2 and 3, the count with |z| above 2 and 3 (about 5% and 0.3% expected by chance). The k-form z-scores beyond 3 are
quantiles of a scale whose posterior reaches zero (sigma_nu's 2.5%), a prior-only element (beta_f[3], the PBO share in
a model without PBO arms, 97.5%: Stan's ESS of 15,970 from 8,000 draws makes its MCSE optimistic) and mu[4]'s 97.5%.

POSTERIOR_FEEDFIN

## Log marginal likelihoods against Stan

ML

## Sampler tuning

TUNING
