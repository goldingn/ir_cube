# One exponential insecticidal decay per draw, net type and k (4 Dec 2026)

Purpose: inputs to the malariasimulation re-runs behind Fig 5. malariasimulation 3.0.1 gives each net one decay rate
(gamman) for both killing and repelling (../SIM_ALIGNMENT.md, section 2). This folder finds, for every posterior draw,
net type and bioassay mortality k, the gamman whose exponential best approximates the hut model's decline of killing
with net age.

Script: decay.R (run with `systemd-run --user --scope -p MemoryMax=6G -p CPUQuota=400% Rscript decay.R [h] [kappa] [tag]`;
about 2 min on 4 cores). Log: run.log.

## Method

1. Draws: 200 draws evenly spaced through the 8000 of share_v1/fits/f3a_splPDENL_v7.rds (indices
   round(seq(1, 8000, length.out = 200))). k = 0, 0.01, ..., 1. Net age t = 0, 0.01, ..., 3 years.
2. Hut mortality m(t), as share_v1/plot_ratio.R: 72 h, background hazard exp(alpha) included, typical trial (site,
   trial and arm effects 0, exposure 1), current trials (era 0). Each net type's m(t) is the survey-weighted average
   over its products of the product's mortality (product effect nu scales the whole net hazard, prod_net = 1;
   products not in the hut data draw nu ~ N(0, sigma_nu^2), seed 11). No deltamethrin term (the fit has none).
   Hazards (doc/supp_hut_trial_model.md; g(k) and g(1) - g(k) from share_v1/pyr_hazard.R):

   Pyrethroid-only net:

$$
\Lambda^{P}(k, t) = g(k)\, 2^{-t / T_{\mathrm{pyr}}}
$$

   Pyrethroid-PBO net, region r (West and Central: phi; East: phi_E; both reported):

$$
\Lambda^{B}(k, t) = \ell_{B}\, g(k)\, 2^{-t / T_{\mathrm{pyr}}} + \phi_{r} \left(g(1) - g(k)\right) 2^{-t / T_{\mathrm{PBO}}}
$$

   Dual-AI net (ell_D = 1 in this fit; product Interceptor G2 only):

$$
\Lambda^{D}(k, t) = \ell_{D}\, g(k)\, 2^{-t / T_{\mathrm{pyr}}} + \eta_{\mathrm{chl}}\, 2^{-t / T_{\mathrm{chl}}}
$$

   Hut mortality of net type n:

$$
m(t) = \sum_{p} w_{p} \left(1 - \exp\left(-e^{\alpha} - e^{\nu_{p}}\, \Lambda^{n}(k, t)\right)\right)
$$

3. dn(t), rn(t) = net_params(m(t)) (mint_sim/common.R, Churcher's chain). dn0 = dn(0), rn0 = rn(0).
4. Weights over 0-3 y: trapezoid weights times retention S(t), normalised to sum 1. S(t) is the MITN compact sigmoid
   with half-life h = 1.58 y and kappa = 20 (SIM_ALIGNMENT.md row 3; **pending Nick's decision**; script arguments
   h and kappa, kappa = "exp" for an exponential of mean h years). Mean age of held nets over 0-3 y: 0.99 y.

$$
S(t) = \exp\left(\kappa \left(1 - \frac{1}{1 - (t / l)^{2}}\right)\right), \quad t < l; \qquad l = h \left(\frac{\log 2}{\kappa + \log 2}\right)^{-1/2}
$$

5. Fits, dn0 fixed at the new-net value, gamman searched on [1, 1e6] days (no fit hit a bound):
   - least squares (main): gamman minimising the weighted sum of squares of dn0 exp(-t/gamman) - dn(t);
   - mean matched (alternative): gamman such that the weighted mean of dn0 exp(-t/gamman) equals that of dn(t).
6. Errors over 0-3 y, per draw: max absolute error and weighted RMS error (weights of step 4) of the fitted
   exponential against the model, in dn; in hut mortality m (the fitted dn inverted through net_params, which is
   increasing in m); and in rn, the sim's rn(t) = (rn0 - 0.24) exp(-t/gamman) + 0.24 against net_params' rn(m(t)).

## Files and columns

decay_draws.csv, one row per draw x net type x k (200 x 4 x 101 = 80800):

| Column | Definition | Units |
|---|---|---|
| draw | row of the fit's draws (1-8000) | index |
| net_type | pyrethroid (pyrethroid-only), pbo_east (PBO, phi_E), pbo_west (PBO, phi), dual (dual-AI) | — |
| k | bioassay mortality | proportion |
| m0 | hut mortality of a new net, 72 h, background included | proportion |
| dn0, rn0 | net_params(m0): probability killed, probability repelled (malariasimulation dn0, rn0) | probability |
| gamman_days | least-squares gamman: mean lifetime of the exponential (decay exp(-t/gamman)) | days |
| half_life_years | gamman_days x log 2 / 365 | years |
| err_max_dn, err_rms_dn | max and weighted RMS absolute error in dn over 0-3 y, least-squares fit | probability |
| m3 | hut mortality at net age 3 y | proportion |
| dn_floor | dn at background mortality only, 1 - exp(-exp(alpha)): the model's dn as t goes to infinity | probability |
| w_mean_dn | weighted mean of the model's dn over 0-3 y | probability |
| gamman_mean_days, half_life_mean_years | mean-matched fit | days, years |
| err_max_m, err_rms_m | errors in implied hut mortality, least-squares fit | proportion |
| err_max_rn, err_rms_rn | errors in rn, least-squares fit | probability |
| err_*_mean | the same errors for the mean-matched fit | as above |
| at_bound | fit at a search bound (none) | logical |

decay_summary.csv, one row per net type x k: medians of m0 and dn0 (proportion, probability); median and 2.5% and
97.5% quantiles over draws of half-life (years) for each fit (half_life_*, half_life_mean_*); median and 97.5% quantile
of each error column (*_median, *_q975; units as above).

Figures: half_life_by_k.png (half-life of killing, years, log scale, against k; posterior median and 95% interval);
dn_fit_examples.png (dn against net age, years, at k = 10%, 50%, 90%, for the draw with the median least-squares gamman
of each net type and k: model solid, least squares dashed, mean matched dotted).

## Results (h = 1.58 y, kappa = 20)

Half-life of dn, years, least squares: median (95% interval over draws).

| Net type | k = 0.1 | k = 0.5 | k = 0.9 |
|---|---|---|---|
| Pyrethroid-only | 13.2 (6.5-45.5) | 11.1 (5.9-39.8) | 10.4 (5.4-41.6) |
| PBO, East (phi_E) | 2.18 (1.14-4.55) | 2.83 (1.66-5.25) | 6.84 (3.74-14.8) |
| PBO, West (phi) | 3.37 (2.04-5.78) | 4.39 (2.76-7.59) | 8.61 (5.06-22.0) |
| Dual-AI | 2.02 (1.39-2.82) | 2.26 (1.72-3.21) | 3.63 (2.33-8.27) |

Mean-matched half-lives are within 6% of these (medians 13.1, 11.0, 10.5; 2.12, 2.74, 6.64; 3.19, 4.21, 8.48; 2.01,
2.24, 3.58).

Fit error, least squares, medians over draws (97.5% quantile), at k = 0.1, 0.5, 0.9: max |error| in dn: pyrethroid
< 0.001 (< 0.004); PBO East 0.020, 0.020, 0.007 (0.070, 0.068, 0.028); PBO West 0.013, 0.011, 0.003 (0.036, 0.032,
0.013); dual-AI 0.011, 0.012, 0.012 (0.032, 0.036, 0.032). Weighted RMS error in dn ≤ 0.005 (medians). Max |error|
in implied hut mortality: pyrethroid < 0.001; PBO East about 0.03 (0.11); PBO West about 0.02 (0.06); dual-AI about
0.02 (0.05). Worst single draw over all k: m error 0.12 (PBO East). The exponential is too low at 3 y: the model's
dn flattens towards a floor (below).

rn error is large: max |error| 0.08-0.38, weighted RMS 0.03-0.20 (medians), largest for dual-AI and PBO at low k.

## Caveats

- Background floor: m includes background mortality (median 1 - exp(-exp(alpha)) = 0.079), so the model's dn decays
  towards dn_floor (median 0.050), not 0; the sim's dn decays to 0. The floor is 15-45% of dn0 (45% for
  pyrethroid-only at k = 0.1). This lengthens the fitted half-lives, especially for pyrethroid-only nets (dn
  half-lives 10-13 y against the pyrethroid hazard half-life T_pyr, median 6.4 y). Saturation of 1 - exp(-H) also makes
  mortality decline more slowly than hazard. MINT feeds the same background-inclusive m to net_params at m0, so dn0 is
  consistent with Fig 5's draws; only the decay shape is affected over 0-3 y, and the fit errors above measure it.
- rn: net_params gives rn falling as m rises (rn about 0.75 at m = 0, 0.41 at m = 1), so as a net ages the chain's
  rn(m(t)) rises, while the sim decays rn from rn0 towards rnm = 0.24. One gamman cannot match both; the rn errors
  above show the size of the mismatch. This is a property of malariasimulation's net mechanics with Churcher's chain,
  not of the fit.
- Retention weights are pending Nick's choice (h = 1.58 y, kappa = 20 here). Re-run with other values via the
  arguments.
- PBO: both regional phi are given; which to use in Fig 5 is a choice. At k = 1 both equal the pyrethroid-only
  hazard scaled by ell_B (no PBO-restored hazard).
- Pyrethroid-only and PBO upper intervals are wide (up to 76 y at k = 1): over 0-3 y the decline is small, so
  gamman is poorly determined; the sims are insensitive to its value there.
- The example figure uses a different draw per panel (each panel's median-gamman draw).
- m0 is not capped at 0.95 (the emulator's m_max); m0 medians reach 0.76 (dual-AI, k = 1).

# Net-attributable fit (suffix _net; Nick, 4 Dec 2026) — use this one

Why: in malariasimulation background mosquito mortality is a separate daily hazard (mum), not part of the net's
per-feeding-attempt dn. So gamman is fitted to the net's own contribution, not through the background floor. dn0 is
unchanged, net_params(m0)$dn0 (MINT convention: raw 72 h hut mortality, control not subtracted).

Run: `DECAY_FIT=net Rscript decay.R` (same scope, retention h = 1.58 y, kappa = 20, grids and draws as above). Log:
run_net.log. Files: decay_draws_net.csv, decay_summary_net.csv, half_life_by_k_net.png, dn_fit_examples_net.png
(the latter plots dn(t) - dn_bg and (dn0 - dn_bg) exp(-t/gamman)). Columns as above, without the rn columns (rn not
assessed).

Definitions:
- dn_bg (column dn_floor): net_params(m_bg)$dn0, m_bg = 1 - exp(-exp(alpha)), the hut mortality of a net with zero
  insecticidal hazard at the same draw (probability; median 0.050).
- Net-attributable killing: dn_net(t) = dn(t) - dn_bg (probability).

Least squares (main): gamman minimising the weighted sum of squares (same weights as above):

$$
\sum_{t} w(t) \left( (dn_{0} - dn_{\mathrm{bg}})\, e^{-t / \gamma_{n}} - \left(dn(t) - dn_{\mathrm{bg}}\right) \right)^{2}
$$

Mean matched (alternative): weighted mean of (dn0 - dn_bg) exp(-t/gamman) equal to that of dn(t) - dn_bg.

Errors: of dn_bg + (dn0 - dn_bg) exp(-t/gamman) against dn(t), identical to the error in the net-attributable part
(probability); m error from inverting that through net_params (proportion).

## Results (_net)

Half-life of net-attributable dn, years: least squares median (95% interval); mean matched median (95% interval).

| Net type | k = 0.1 | k = 0.5 | k = 0.9 |
|---|---|---|---|
| Pyrethroid-only, LS | 6.40 (3.39-27.2) | 6.69 (3.50-28.0) | 8.59 (4.02-33.5) |
| Pyrethroid-only, mean | 6.41 (3.39-27.2) | 6.70 (3.51-28.1) | 8.63 (4.04-33.5) |
| PBO East, LS | 1.57 (0.78-3.10) | 2.19 (1.19-3.93) | 5.80 (2.91-13.2) |
| PBO East, mean | 1.56 (0.76-3.10) | 2.13 (1.10-3.89) | 5.61 (2.93-12.9) |
| PBO West, LS | 2.21 (1.26-3.79) | 3.24 (1.86-5.32) | 7.28 (4.00-19.4) |
| PBO West, mean | 2.14 (1.12-3.71) | 3.08 (1.73-5.23) | 7.09 (3.88-18.2) |
| Dual-AI, LS | 1.60 (1.10-2.28) | 1.84 (1.37-2.64) | 3.10 (1.92-7.50) |
| Dual-AI, mean | 1.61 (1.10-2.30) | 1.84 (1.36-2.66) | 3.09 (1.89-7.36) |

Fit error, least squares, median over draws (97.5% quantile), k = 0.1, 0.5, 0.9:

| Net type | max abs error in dn | max abs error in m | weighted RMS in dn (median) |
|---|---|---|---|
| Pyrethroid-only | 0.00005, 0.0001, 0.0008 (0.0002, 0.0006, 0.005) | 0.0001, 0.0002, 0.0013 (0.0003, 0.001, 0.008) | ≤ 0.0002 |
| PBO East | 0.011, 0.013, 0.005 (0.046, 0.055, 0.027) | 0.017, 0.021, 0.009 (0.072, 0.086, 0.047) | ≤ 0.004 |
| PBO West | 0.008, 0.008, 0.003 (0.029, 0.028, 0.011) | 0.013, 0.013, 0.005 (0.045, 0.045, 0.019) | ≤ 0.003 |
| Dual-AI | 0.004, 0.006, 0.009 (0.016, 0.025, 0.029) | 0.006, 0.010, 0.014 (0.025, 0.040, 0.048) | ≤ 0.002 |

Worst single draw over all k: dn error 0.063, m error 0.10 (PBO East). The exponential falls below the model by 3 y
for PBO and dual-AI nets (their fast component is spent, leaving the slow pyrethroid part).

Hazard half-lives over the same 200 draws, median (95% interval): T_pyr 6.05 (3.2-25.2) y, T_PBO 0.81 (0.20-1.90) y,
T_chl 0.98 (0.64-1.43) y.

Comparison (median over draws of the per-draw ratio, fitted half-life / hazard half-life):
- Pyrethroid-only: 1.05, 1.10, 1.33 x T_pyr at k = 0.1, 0.5, 0.9. Near T_pyr at low k (killing proportional to hazard
  when small); longer at high k because 1 - exp(-H) saturates and net_params is concave.
- Dual-AI: 1.6, 1.9, 3.1 x T_chl. Between T_chl and T_pyr: the slow pyrethroid part makes up more of the killing as
  k rises.
- PBO: 2.0, 2.7, 7.2 x T_PBO (East); 2.8, 4.0, 9.3 x T_PBO (West). Between T_PBO and T_pyr, nearer T_pyr at high k,
  where the PBO-restored hazard g(1) - g(k) is small; West is longer than East because phi < phi_E.

Compared with the raw fit above, removing the floor shortens the half-lives: pyrethroid-only from 10-13 y to 6.4-8.6 y;
PBO and dual-AI by 0.4-1.4 y. Fit errors are smaller for PBO and dual-AI nets; for pyrethroid-only they stay below 0.001 in dn (median).

# Run for the second simulation design (_net_tan; 4 Dec 2026, Nick's agreed setup) — the one Fig 5 uses

Retention: the Africa-wide MITN curve (../loss_curve/africa_loss_curve.csv), h = 1.7775 y, kappa = 18.603; S(3) = 0.12,
mean age of held nets over 0-3 y 1.08 y. Net-attributable least-squares fit as above:
`DECAY_FIT=net Rscript decay.R 1.777518945739618 18.602930195299088 _net_tan` (log run_net_tan.log). Files
decay_draws_net_tan.csv, decay_summary_net_tan.csv, half_life_by_k_net_tan.png, dn_fit_examples_net_tan.png. No fit at a
search bound. mint_sim/make_net_draws.R reshapes decay_draws_net_tan.csv into mint_sim/results/net_draws_f3a_splPDENL_v7.csv.

Half-life of net-attributable dn, years, least squares: median (95% interval over draws); max |error| in implied hut
mortality m, median (97.5% quantile).

| Net type | k | m0 median | half-life | max error in m |
|---|---|---|---|---|
| Pyrethroid-only | 0.1 / 0.5 / 0.9 | 0.17 / 0.24 / 0.44 | 6.40 (3.39-27.2) / 6.69 (3.50-28.0) / 8.57 (4.01-33.5) | < 0.001 (≤ 0.007) |
| PBO East | 0.1 / 0.5 / 0.9 | 0.39 / 0.43 / 0.56 | 1.58 (0.80-3.12) / 2.23 (1.23-3.95) / 5.88 (2.91-13.5) | 0.016 / 0.020 / 0.008 (≤ 0.085) |
| PBO West | 0.1 / 0.5 / 0.9 | 0.28 / 0.33 / 0.53 | 2.26 (1.28-3.81) / 3.27 (1.89-5.36) / 7.33 (4.04-19.7) | 0.012 / 0.012 / 0.004 (≤ 0.042) |
| Dual-AI | 0.1 / 0.5 / 0.9 | 0.54 / 0.57 / 0.68 | 1.60 (1.10-2.27) / 1.84 (1.38-2.64) / 3.12 (1.93-7.54) | 0.006 / 0.009 / 0.013 (≤ 0.044) |

Within 0.02 y of the h = 1.58, kappa = 20 run: the fit hardly depends on the retention weights. Range over all draws,
net types and k: half-life 0.29-545 y; below 0.5 y 0.14% of PBO East values; above 25 y 5.0% of pyrethroid-only values,
0.6-0.8% of PBO, 0.07% of dual-AI (the sim design's range is 0.5-25 y; values outside are clamped).
