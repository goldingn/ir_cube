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
| `fit.R` | one greta fit: 4 chains, `hmc(Lmin, Lmax)`, warmup timed apart from sampling, `check_chains()` |
| `stepping_stone.R` | the stepping-stone log marginal likelihood, as `pod_ss_cond.R` |
| `stan_reference.R` | the Stan fits rerun with chains kept (same seed, the same draws as the saved fits), for Monte Carlo SEs and timing |
| `compare.R` | greta against Stan: z-scores of means and quantiles, efficiency (`outputs/compare_*.csv`, `outputs/efficiency.csv`) |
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
with 0 at x = 0 (Stan's `powz`) as positive × (x + 1 − positive)^g with the data indicator `positive`.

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

EXACTNESS

## Posteriors against Stan

POSTERIORS

## Log marginal likelihoods against Stan

ML

## Sampler tuning

TUNING
