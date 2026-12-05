## Bioassay vs EHT mortality: replication of the published fits (runs 30 Nov, 12:00–12:22 AWST)

Only Churcher 2016's α2 reproduces. The Churcher 2024 code and data reproduce the authors' own saved fit and Fig S1A, but not the shape and scale printed in the paper. Nash / Sherrard-Smith 2022 cannot be matched from the public rows.

Everything is in `/home/nick/ir_cube_checks/2026-11-30_epi_impact/nash_replicate/`. No git repository was modified; the fresh clone of Mosq-Net-Efficacy (057ac81) is untouched.

In the tables, each cell is the posterior median with its 95% interval. Shape and slope have no units; location and scale are on the bioassay-mortality proportion scale (0–1).

**1. Churcher 2024 (Part 1 log-logistic script): not reproduced** (`churcher2024_shape_scale.csv`)

| Parameter | Published | Rerun of distributed code | Fit object distributed in the repo |
|---|---|---|---|
| shape a | 0.27 (0.15–0.40) | 0.53 (0.14–0.98); 90%: 0.19–0.89 | 0.54 (0.16–0.95) |
| scale b | 0.86 (0.33–2.33) | 0.70 (0.21–3.04); 90%: 0.26–2.20 | 0.70 (0.21–3.24) |

- **How it was run:** the script's own data, Stan model and settings (4 chains, 2000 iterations, 1000 warm-up, adapt_delta 0.8, max_treedepth 20). The script sets no seed; rstan picked 59282858. The fit used 51 rows and 13 sites.
- **Changes needed to run:**
  - old Stan array syntax converted (`churcher2024_stan_syntax.diff`);
  - `adegenet::transp` replaced by `adjustcolor`, which gives the same colour, because adegenet isn't installed (`churcher2024_script.diff`).
- **Saved fit in the repo:** `stan model outputs/log_logistic_fit.RDS` (8 May 2022, 51 rows, 13 sites). My rerun matches it.
- **Fig S1A:** the repo's plotting code applied to that saved fit redraws the published Fig S1A. The curve is at 45% hut survival at 0% bioassay survival and the band is the same (`churcher2024_figS1A_comparison.png`).
  - The band in my rerun differs because the script shades between two fixed draw numbers (2625 and 3995). Draw order is shuffled differently in each run, so those numbers pick different draws.

**2a. Sherrard-Smith 2022 Supplementary Table 2 / Nash 2021 Table S8: not reproduced** (`nash_ss2022_published_vs_reproduced.csv`)

- **How it was run:** Nash Supplementary files 4 and 5, array syntax converted only (`nash_stan_syntax.diff`). 4 chains × 4000 iterations with 2000 warm-up, as Nash states.
- **Data:** the 77 public East/West rows of Nash's Database A1. This is not the same set: Nash used 107 rows and no Sherrard-Smith repo holds the rest. Adding the 3 unpublished-trial rows from Mosq-Net-Efficacy (80 rows) changes nothing material.

All-huts results:

| Parameter | Published, SS2022 (Nash mean) | 77-row fit |
|---|---|---|
| logistic slope | 3.57 (3.09–4.04) (3.57) | 0.91 (0.11–1.76) |
| logistic location | 0.70 (0.60–0.82) (0.70) | 0.57 (−0.46–1.58) |
| log-logistic scale | 0.77 (0.33–1.84) (0.89) | 0.64 (0.14–4.19) |
| log-logistic shape | 0.47 (0.40–0.55) (0.47) | 0.31 (0.06–0.62) |

- The West and East splits are just as far off and are in the CSV.
- The fitted logistic curves are nearly flat, and the intervals are 3–10 times wider than published.
- The published Fig 3A also shows a cluster of points at about 100% bioassay survival. Only 8 of the 77 public rows are at 97% or above.

**2b. Churcher 2016 eLife: α2 reproduced, α1 close** (`churcher2016_alpha.csv`)

| Parameter | Published | JAGS long run |
|---|---|---|
| α1 | 0.634 (0.012–1.29) | 0.47 (−0.14–1.08) |
| α2 | 3.99 (3.171–5.12) | 4.03 (3.21–5.10) |

- **How it was run:** OpenBUGS isn't available, so I ran the code in JAGS 5.0.2 from a local, no-root install.
- **Changes needed to run** (`churcher2016_jags_changes.diff`):
  - only the Fig 2A block, which shares no parameters with the Fig 2B block;
  - JAGS rejects the flat `dnorm(0,0)` priors, so they became `dnorm(0,1.0E-6)`.
- **Data:** the 20-row eLife source data; my CSV copy matches it. The data list wasn't distributed, so I grouped the random effect by Paper_Reference (12 studies).
- **Settings:** the paper's 3 chains, 5000 burn-in and 10,000 iterations gave 0.47 and 4.02, but mixed poorly. The long run (3 × 200,000, thinned by 20) gives the table above.
- Grouping by study × country instead (14 groups) does not converge: Rhat 1.36 and a mode with α2 ≈ −2.3.

**Convergence** (`*_convergence.csv`)
- **Churcher 2024 rerun:** max Rhat 1.007, min ESS 712 bulk and 1143 tail, no divergences.
- **Nash fits (12):** Rhat ≤ 1.006 and bulk ESS ≥ 789. The East logistic fits had 11 and 14 divergences out of 8000; the rest had none.
- **Churcher 2016:** the run at the paper's length had Rhat 1.03 and bulk ESS 74 for α1. The long run has Rhat 1.001 and ESS ≥ 1349.

**Latent bioassay uncertainty** (widths on the 0–1 survival scale; `*_latent_bioassay_intervals.csv`)
- **Churcher 2024 Fig S1A has no error bars**, only points, so there is nothing to compare. In my rerun the latent 95% intervals have median width 0.57; exact binomial 95% intervals on the observed proportions have 0.13.
- **Nash Fig 3A:** the bars are captioned "95% confidence interval estimates for each data point". Read off the figure they are about 5–30 points wide, like binomial intervals. My reproduced latent intervals are much wider: median 0.60 against 0.13 binomial, and 95% of rows are more than twice as wide. `nash_fig3A_comparison.png` shows the three versions side by side.
  - The cause is the bioassay site-effect SD of about 2.5–2.75 on the logit scale.
- **Churcher 2016**, which has no bioassay site effect: latent 0.11 against binomial 0.15.

The table of all three verdicts is `replication_summary.csv`, and the scripts are in `scripts/`. The saved Nash fits in `nash_fits/` take 747 MB.