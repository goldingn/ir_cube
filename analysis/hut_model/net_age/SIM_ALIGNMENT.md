Aligning the Fig 5 malariasimulation nets with MITN (Tan et al. 2026) — 4 Dec 2026

Read-only. Sources:
- [T] Tan E, van den Berg M, Saddler A, Vargas C, Weiss DJ, Bertozzi-Villa A, Bhatt S, Symons TL. Spatiotemporal
  analysis of insecticide-treated bednet coverage, age and type in Africa from 2006-2024. Nat Commun 2026,
  doi:10.1038/s41467-026-78456-2. Main text and Methods read on nature.com.
- [TSI] Its Supplementary Information, MOESM1 (static-content.springer.com/esm/art%3A10.1038%2Fs41467-026-78456-2/
  MediaObjects/41467_2026_78456_MOESM1_ESM.pdf). Section numbers below are the SI's.
- [TC] github.com/eugenetkj98/MITN-Public-v2-DEMO: the MITN code, read 4 Dec 2026. Its README also cites the
  stock-and-flow technical preprint, medRxiv 10.1101/2025.09.04.25335145 (J R Soc Interface 2026). I did not read that.
- [MS] malariasimulation 3.0.1, as installed on the Linux box. Function bodies were printed with
  malariasimulation:::<name>; help from set_bednets.Rd.
- [NA] NOTES.md in this folder: the net-age analysis and the digitised half-lives
  (tan2026_si_fig4_halflives_digitised.csv).
- [CALC] sim_alignment_calcs.R in this folder; its output is quoted where used.
- Our code: ir_cube_epi_impact/analysis/hut_model/mint_sim/common.R ("nets" section) and sim_malariasimulation.R;
  ir_cube_sim_curves/R/net_effectiveness.R, fig_ento_epi_impact.R and prep_net_use_pyrethroid.R.

# 1. What MITN estimates

Key to the "Published" column:
- **numbers**: given in the text.
- **figure**: shown in a figure only.
- **runs**: held only in MAP run outputs (Eugene Tan's EFS: /mnt/efs/userdata/etan/mitn_outputs/MITN_RUN_08/outputs/...).
  Files are named where the code or README names them.

| Quantity | Spatial | Temporal | By type | Published | Notes and source |
|---|---|---|---|---|---|
| LLIN deliveries (manufacturer to country) | country | annual (input) | LLIN only | input data, AMP Net Mapping | [TSI 2.1] |
| ITN distributions (to households) | country, then admin1 | annual input, split into months by fitted proportions ρ(n,m) summing to 1 | cITN/LLIN; PBO and DAI from WHO data after 2020 | runs (per-month draws); admin1 input from the AMP campaign tracker | No campaign/routine split. Deliveries "arrive in full at the start of each calendar year" [T Methods]. Admin1 distributions were imputed from AMP data [T]. A redistribution constant ϕ per country handles excess stock [TSI 3.1] |
| Net crop (stock) | country; admin1 (subnational SNF, scaled to country) | monthly | cITN, LLIN, PBO, DAI | runs: coverage_timeseries/netcrop_multitype_timeseries.csv. **We hold it** (net_use_20261130: 44 countries, 582 admin1, 2000-2025, columns Total Nets, cITN, LLIN, PBO, DAI) | Crop is the sum over cohorts of distribution × attrition, f(t) [TSI 3.1] |
| Attrition (loss) function f(t) | τ and κ per country, then per admin1 with the country value as prior | fixed over time | one curve per type, but PBO and DAI take the LLIN curve | Form: numbers [TSI 3, equation]. LLIN half-life by country: SI Fig. 4 only (digitised [NA]). τ and κ: runs only, net_attrition_posteriors.csv [TC SummariseNationalMITN_attrition.jl] | Compact sigmoid with t in months. Bhatt-BV had fixed κ = 20; MITN fits κ. Data-country half-lives: median 1.58 y, range 0.35-4.17 y [NA] |
| Net age (crop) | admin1 and country; continent | monthly (age bins in months) | by type | Continent: figure plus a few numbers [T Fig. 4]. Mean-age map: figure [T Fig. 6]. Country panels: figure [TSI 6]. Full table: runs only, coverage_timeseries/agebreakdown_multitype_timeseries.csv [TC generate_efficacy_rasters.jl]; country means: snf_mean_netage.csv [TC extract_netage_timeseries.jl] | Continental mean age ≈ 1.25 y since about 2015. 52% under 1 y at end 2024 (61% at end 2018). About 10% over 2 y. The DHS-reported mean is about 1.48 y [T]. **Not in our repo** |
| Nets per capita (NPC) | country/admin1 (SNF); 5 km pixel | pixel regression annual; SNF monthly | no | Rasters: runs. **We hold MAP NPC rasters** to 2023 (itn/nets_per_capita, an older run) | [T; TSI 4.2] |
| Access (share of people with a net in the household, at 2 per net) | country (NPC-to-access model); 5 km pixel | monthly (SNF); annual rasters | no | Continent 2024: 48% (45-51%) [T]. Rasters: runs | One global NPC-to-access model (zero-truncated-Poisson household distribution, NUTS fit). Linear slope about 1.8, bending from NPC ≈ 0.4 [T] |
| Use (share sleeping under an ITN last night) | 5 km pixel; country | use-access deviation regressed monthly; we hold annual means | no | Continent 2024: 40% (35-46%) [T]. **We hold the run 08 annual use rasters 2000-2025** (use_<year>_mean.tif) | [TSI 4.2 "use-access deviation"] |
| Use rate (use given access) | pixel, country | monthly | no | Figures; text says "stationary" [T abstract] | |
| Utilisation (users per net, relative to 2) | country, pixel | annual | no | Continent: 68% (53-69%) of the ideal of 2 users per net [T] | Text says it is trending down [T abstract] |
| Type shares | admin1/country; continent | monthly | by type | Continent figure [T Fig. 5]. PBO + DAI ≈ 34% of the crop in 2024 [T]. Admin1: in our netcrop file | |
| Insecticidal decay / bioefficacy | — | — | — | **None in the paper** [T: "further work is needed to better quantify the effects of age on net bioefficacy"] | Unpublished code exists in [TC] (PenalisedUse/generate_efficacy_rasters.jl, Nov 2025). See the end of this section |

Unpublished bioefficacy code [TC]:
- Bioefficacy model: exp(-(t/2.45)^3.8), t in years.
- Bioassay mortality: that bioefficacy × IR susceptibility, applied to cITN and LLIN only. PBO and DAI are taken as unaffected by IR.
- Conversion: Nash et al. 2021 killing and deterrence curves. It reads "VAP_susceptibility/ir_<year>_susceptibility.tif".
- Output: monthly admin1 rasters of killing and deterrence, weighted by MITN's age × type crop.

This is not in the Nat Commun paper; treat it as work in progress.

What our repo holds, all MITN run 08 (README): annual use rasters 2000-2025, and the monthly admin1 crop by type. There
is also an older-run NPC raster set (to 2023) and older use rasters (net_use, to 2024).

What only MAP's run outputs hold:
- net_attrition_posteriors.csv (τ and κ by country);
- the admin1 τ and κ;
- agebreakdown_multitype_timeseries.csv (age × type × admin1 × month);
- distribution draws;
- access and use-rate rasters.

Ask Eugene Tan for the first three if we align closely.

# 2. malariasimulation 3.0.1: how nets work [MS]

**Retention.** set_bednets() takes either `retention` or both `logistic_half_life` and `logistic_k`, not both.
- `retention`: log_uniform(n, retention) = -retention × log(U), so an exponential time to loss with mean `retention`
  timesteps (days). The help says removal per timestep is 1 - exp(-1/retention).
- logistic_net_retention_time(n, half_life, k): l = half_life / sqrt(1 - k/(k - log 0.5)), a = -log(U)/k ~ Exp(rate k),
  T = l sqrt(a/(1+a)), returned as min(T, l). Then:

$$
P(T > t) = P\left(a > \frac{u^{2}}{1 - u^{2}}\right) = \exp\left(-\frac{k u^{2}}{1 - u^{2}}\right) = \exp\left(k - \frac{k}{1 - u^{2}}\right), \quad u = t / l
$$

  This is exactly the Bhatt/MITN f(t), with κ = k and l = 12τ (MITN's τ in years).
  - l comes out in the same units as half_life, so give half_life in days.
  - In MITN terms the formula is l = h (log 2 / (κ + log 2))^(-1/2).
  - So a MITN half-life h (years) and κ map to logistic_half_life = 365 h and logistic_k = κ.
  - Equivalently, given τ: logistic_half_life = 365 τ √(log 2 / (κ + log 2)).

**Insecticidal decay.** bednet_decay(t, gamma) = exp(-t/gamma). prob_survives_bednets: dn = dn0 × exp(-t/gamman).
prob_repelled_bednets: rn = (rn - rnm) × exp(-t/gamman) + rnm.
- t = timestep - net_time, the age of that person's net in days.
- gamman is indexed by the distribution the net came from (`matches`), so there is one gamman per distribution
  timestep. dn and rn share it, as do all species.
- dn0, rn and rnm are per distribution × species.
- So gamman can differ between distributions and between simulations, but not between two net types given out at
  the same timestep. A dual-AI net is one dn0/rn0 pair decaying at one rate.

**Coverage.** At each distribution timestep, sample_intervention() draws `coverages` × population at random from the
whole population.
- The draw is independent between rounds unless an inter-round correlation is set with the correlations object.
- The draw ignores whether a person already holds a net. Anyone drawn gets a new net, resets their net time, and has
  their old net's removal schedule cleared.
- So one round to c gives exactly c holding nets. A later round gives c + (1 - c) × (share still holding among
  those not drawn).

**Use = holding.** The help says "All of the sample "use" their bed nets on the timestep after they are
distributed. Incomplete usage is not part of this model."
- prob_bitten() applies net protection to everyone with net_time ≠ -1, every night.
- The n_use_net output is the number holding a net.
- So `coverages`, and the share holding afterwards, is MITN's **use** (people under a net last night), not access.
  The common.R comment already treats it so (net_use 0.6).
- There is no access-to-use step. Holding declines only by retention, whereas MITN's use declines with the crop
  through the nonlinear NPC-to-access curve and the use rate.

# 3. Alignment table: each sim setting against MITN

These are options; nothing is decided. "Rec" marks my recommendation for each row.

**1. Distribution schedule.**
- Now: one mass round at t_dist, after a 6-year burn-in with no nets.
- MITN: annual distributions per admin1, split into months, campaign and routine not separated [T, TSI 3.1]. The
  continental crop age (mean 1.25 y) reflects both.
- Options:
  - (a) Keep the single round. This matches MINT and Churcher 2024, which define e(k) in net_effectiveness.R.
  - (b) Repeated 3-year rounds from the burn-in on (Nick's cycle), averaging cases over one cycle in steady state.
  - (c) Per-country inflow schedules from MITN distributions. These need the runs or a deconvolution of the crop;
    not feasible per cell except as emulator inputs.
- Rec: (a) for Fig 5's e(k), which is a per-campaign effect, and keep it comparable with MINT. Add (b) as a
  sensitivity if the use level of panel A is meant to be the steady-state mean.

**2. Coverage level.**
- Now: coverages = 0.6 (MINT's reference use).
- MITN: use by 5 km cell and year (we hold 2000-2025). Continent 2024: use 40%, access 48% [T].
- Options:
  - (a) Keep 0.6. e(k) is then relative effectiveness at 60% use, and panel A multiplies MITN use by it.
  - (b) A continental mean use (about 0.40-0.45).
  - (c) Per-cell use as an emulator input.
- Under a steady 3-year cycle the campaign coverage is not the mean use [CALC], with the MITN curve (h = 1.58 y, κ = 20):
  - a round to 0.6 gives a cycle-mean use of 0.33; with exponential mean 5 y it gives 0.58;
  - a cycle-mean use of 0.40 needs rounds to 0.735.
- Rec: (a), plus a check of e(k) at 0.4. MINT itself tabulates 20-100% use, so the dependence of e on use can be read
  there.

**3. Retention: function and parameters.**
- Now: `retention` = 5 y × 365, exponential (africa_LSM_impact). That is a half-life of 3.47 y and S(3) = 0.55.
- MITN: compact sigmoid; maps exactly onto logistic_half_life / logistic_k. LLIN half-life by country 0.35-4.17 y,
  median of the 34 data countries 1.58 y [NA, digitised from TSI Fig. 4]. κ is unpublished; Bhatt-BV used κ = 20.
- Options:
  - (a) Africa-wide: logistic_half_life = 365 × 1.58 = 577 d, logistic_k = 20 (or Tan's pooled κ once obtained).
  - (b) Per country: 34 half-lives (and κ) as an emulator dimension, or one set of sims per country.
  - (c) Per admin1: needs the runs.
  - (d) Keep the exponential.
- Caveat: MITN attrition is loss of crop (all causes, including distribution shortfalls). The sim's retention is
  loss of use per person. With the compact curve, 0-3 y mean use is 0.54 × the round coverage, against 0.75 with the
  exponential [CALC].
- Rec: (a), with κ = 20 until Tan's κ arrives (half-life matters, κ ≥ 5 hardly does [NA]). (b) as a sensitivity on
  the country spread.

**4. Net age structure.**
- Now: single cohort. All nets are aged t - t_dist; cases over 0-3 y.
- MITN: crop age by admin1 × month × type (runs only). Continental mean about 1.25 y [T].
- The single round's implied mean age over 0-3 y, weighting by nets present [CALC]:
  - exponential mean 5 y: 1.35 y;
  - compact h = 1.58: 0.99 y (κ = 20) or 0.95 y (κ = 5).
  - Nick's no-attrition fallback is 1.5 y.
- Options:
  - (a) Accept the cohort age that the retention implies (row 3).
  - (b) Steady cycle (row 1b): mean 0.99 y, density g(a) ∝ S(a) on 0-3 y.
  - (c) Reweight sim outputs by MITN's age distribution (agebreakdown file, runs only). This needs sims at a fixed
    age, not possible with one campaign, so it means post-hoc averaging of per-age protection.
- Rec: (a) with the row 3 retention, which gives about 1.0 y. Say in the text that MITN's crop mean is 1.25 y
  because of continuous flows.

**5. Net type.**
- Now: one net per run. Hut mortality m is stratified over [0, 0.95]; e(k) per type comes from MINT.
- MITN: type shares by admin1 and month (we hold them). Attrition is the same for all types [TSI 1].
- Options:
  - (a) Separate sims per type, with the same retention for all types (as MITN).
  - (b) Mixed types in one sim. Not possible at one timestep (one dn0/gamman per round); approximate with two rounds
    on adjacent days, but the second replaces nets drawn in both.
- Rec: (a). Panel A already weights types by MITN shares.

**6. Insecticidal decay.**
- Now: one gamman = 365 × 2.64 / ln 2 d for every net (MINT pyrethroid at k = 1).
- MITN: none [T]. Our hut model gives per-type killing by age, roughly:
  - pyrethroid half-life about 6 y;
  - chlorfenapyr about 1 y;
  - PBO about 0.8 y.
  - A dual-AI net's killing is 1 - (1 - m_p)(1 - m_c), not one exponential.
- Options:
  - (a) One gamman per type (and per new-net m0, i.e. per k, since the shape depends on the balance of components),
    with m0 at the new-net value. Choose gamman so the exposure-weighted mean killing over the cases window (weights
    S(a) on 0-3 y) matches the hut model. Map m(a) to dn and rn through net_params() before matching, because that
    map is nonlinear.
  - (b) Free fit of dn0 and gamman (least squares, S-weighted).
  - (c) Patch: assignInNamespace("prob_survives_bednets" / "prob_repelled_bednets") in each worker, with a lookup of
    dn(a) and rn(a) per distribution from the hut model. Exact, but non-standard, version-locked and untestable
    against MINT.
- Error of (a)/(b), illustrative only [CALC]: a dual-AI-like curve with m_p0 = 0.3 (pyrethroid, half-life 6 y) and
  m_c0 = 0.6 (chlorfenapyr, half-life 1 y).
  - (a): half-life 1.82 y; matches mean m exactly; max |error| 0.041 (at 3 y).
  - (b): m0 0.706 against 0.720; half-life 1.95 y; mean m 0.510 against 0.511; max |error| 0.029.
  - Single-component nets (pyrethroid-only, PBO's PBO part) are near-exponential if the hut model's component is.
- Rec: (a) per type × m0 grid, run with the cases window. Use (c) only if a check of a few settings shows case
  differences above the emulator noise.

**7. rnm.**
- Now: 0.24 (MINT, africa_LSM_impact).
- MITN: nothing.
- Rec: keep.

**8. Cases-averaging window.**
- Now: 3 y after the round (MINT).
- MITN: annual use (we use annual rasters).
- Options:
  - (a) 3 y after the round (MINT; matches a 3-year cycle).
  - (b) One steady-state cycle with repeated rounds (row 1b).
  - (c) Year-specific windows; not meaningful for e(k).
- Rec: (a).

**9. Use given access / coverage meaning.**
- Now: coverages is used as use.
- MITN: use = access × use rate [TSI 4.2].
- The sim has no access-to-use step. coverages = use is right [MS help].
- Rec: no change. Note that retention then stands in for the decline of use, not of crop.

Summary of what is needed from MAP to align beyond the Africa-wide level (Eugene Tan, run 08):
- net_attrition_posteriors.csv (τ and κ by country and type);
- the admin1 attrition parameters;
- agebreakdown_multitype_timeseries.csv.

None are public.
