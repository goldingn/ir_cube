net_retention: how long campaign ITNs are retained in African households, and what retention to give
malariasimulation for the Fig 5 runs (4 Dec 2026)

Read-only. No code, figures or simulation settings were changed. PDFs are in sources/. curves.R (this folder) computes
the comparison table in section 4 (curves.csv).

Sections 1 and 3 come from two literature agents; their key numbers were spot-checked against the saved sources
(Griffin 2016 appendix, Churcher 2024 appendix, Glover 2026, Martin 2024 Tables 2-3, Ngufor 2024 Tables 2-3,
Mechan 2025). Items not checked are marked "agent". Section 4 is curves.R.

# 1. Where malariasimulation's 5 years comes from

malariasimulation 3.0.1 has no default retention: set_bednets() requires `retention` (exponential, mean in days) or
logistic_half_life + logistic_k. The help's pointer for the net model (Sherrard-Smith et al. 2018 Nat Commun SI) has no
retention value. The vignette's `retention = 5 * year` came in with commit 46ae711e (21 Sep 2020) with no
justification; the comment "Nets are kept on average 5 years" was added in 940179f3 (Feb 2023) (agent, via gh).

The chain ends in an uncited assumption:
- Griffin et al. 2010 PLoS Med (doi:10.1371/journal.pmed.1000324), Methods: "we assumed an exponential decay at a rate
  0.2 per year so that after 5 y effective coverage is approximately 37% of the baseline level". No citation (agent).
- Griffin et al. 2016 Lancet Infect Dis (doi:10.1016/S1473-3099(15)00423-5), appendix section 3.4.1, PDF p. 19:
  "usage falls at a constant rate with a mean duration of usage of 5 years". No citation (checked).
- Sherrard-Smith et al. 2019 PNAS (doi:10.1073/pnas.1820646116), SI p. 2: use 75% "declines exponentially to 41.2% 3
  years after the mass distribution" (0.20 per year, mean 5 y). No citation (agent).
- Copied from the vignette into africa_LSM_impact, RTSS-CE (Topazian et al. 2023 Vaccine), malariasimple's vignette,
  and training repos (agent).

No data source in the chain reports a mean retention near 5 years. In every case the parameter is the decline of USE
(person stops sleeping under the campaign net), not physical loss.

Published analyses with the Imperial model that set or estimated a value:
| Paper | Value | Form | Quantity | Basis |
|---|---|---|---|---|
| Griffin 2010 PLoS Med | mean 5 y (rate 0.2 per year) | exponential | use | assumption, uncited |
| Griffin 2016 Lancet Infect Dis | mean 5 y | exponential | use | assumption, uncited |
| Sherrard-Smith 2019 PNAS | mean 5 y (75% to 41.2% at 3 y) | exponential | use | assumption, uncited |
| Winskill 2017 BMJ Glob Health | half-life 3 y (2-3) for net costing only | Bhatt sigmoid | net loss | Bhatt 2015 (agent) |
| Sherrard-Smith 2022 Lancet Planet Health (MINT) | trial fits: mean about 2.6-4.4 y (τ = 1/3.208, range 1/2.575-1/4.430, Tanzania; units inferred by agent); tool value not stated | exponential | use of trial nets | fitted to trial use data; cites Lorenz 2020 (agent) |
| Churcher 2024 Lancet Glob Health (doi:10.1016/S2214-109X(24)00329-2) | r fitted per trial arm; prior Gamma(10, 4), mean 2.5 y | exponential | use of trial nets | appendix 1.5.3: prior "similar to the retention time assumed by the WHO (3 years) and the recently estimated overall median values across sub-Saharan Africa (1.64 years)" (checked) |
| Topazian 2023 Vaccine | 5 y in transmission code; half-life 1.64 y, k 20 for net costing | exponential / sigmoid | use / net loss | vignette / Bertozzi-Villa 2021 (agent) |
| Glover 2026 eLife (doi:10.7554/eLife.108745) | estimated: mean duration of use 21.0 months, of access 26.8 months (population-weighted, 146 regions in BFA, GHA, MWI, MLI, MOZ, SEN; regional retention 14.8-41.5 months; 23 of 146 regions over 3 y) | exponential | use and access | DHS use/access fitted against time since inferred campaign dates (checked) |
| mrc-ide site / foresite | MAP country half-lives, logistic_k 20 | sigmoid | net loss | Bertozzi-Villa 2021 (agent) |


# 2. Tan et al. 2026 (MITN) and its predecessors: what their "attrition" is

Tan E et al. Spatiotemporal analysis of insecticide-treated bednet coverage, age and type in Africa from 2006-2024.
Nat Commun 2026;17:11819, doi:10.1038/s41467-026-78456-2 (sources/tan2026.pdf, SI sources/tan2026_SI.pdf).

- Data. Three inputs (Methods, "Data"): national annual LLIN deliveries (AMP Net Mapping, NMCP, ALMA, PMI MOPs),
  national annual distributions "given to the community" (WHO, NMCP, ALMA, PMI), and household survey net crop
  (DHS, MIS, MICS; Bhatt-BV data "extended to include recent surveys up to 2022"). "Net attrition parameters were
  calibrated using household surveys up to 2022."
- Quantity. SI section 3 "Net Attrition": "Net attrition refers to the removal of nets from the observed net crop of a
  population that cause of which is non-specific and can be attributed to a variety of factors such as natural wear
  and tear, disposal, random losses or improper usage." The survey crop is Γ = NPC × population; the model crop is the
  convolution of the inferred distributions with f(t). So f is whatever makes reported distributions match surveyed
  crops: it is not observed on any net.
- Model. Compact sigmoid f(t) = exp(κ(1 - 1/(1 - (t/12τ)^2))), t in months (Methods eq. 7; SI section 3). Bhatt-BV
  fixed κ = 20; MITN fits τ and κ per country, then per admin1 with the national values as priors (EM + Metropolis-
  Hastings). Distributions = min(stock, reported distributions) + ϕ × excess stock (ϕ a per-country redistribution
  constant), so stock not reported as distributed can be pushed out, but reported distributions are always assumed
  to reach households in full.
- Next-generation nets: "we assume that they inherit similar values of attrition parameters to their regular LLIN
  counterparts" (Results; SI section 1), justified by refs 15, 16, 26, 27 (Raharinjatovo 2024 Burkina Faso;
  Martin 2024 Tanzania; Mechan 2022 Uganda LLINEUP; Oyweri 2025 Kenya): "next-generation nets exhibit comparable
  attrition rates after 3 years."
- Estimates. Not tabulated in the paper; LLIN half-lives per country only in SI Fig. 4 (page 19). Run 08 posteriors
  (data/raw/itn/net_use_20261130/net_attrition_posteriors.csv): crop-weighted median half-life 1.78 y, κ 18.6
  (net_age/loss_curve/africa_loss_curve.csv). Data countries' median of the digitised SI Fig. 4 half-lives: 1.58 y
  (range 0.35 MRT to 4.17 CMR; net_age/NOTES.md). SI p. 16: MITN "tends to produce more extreme half-life estimates"
  than Bhatt-BV; identifiability problems for MRT, BEN, MLI, GNB, CMR "due to a lack of surveys or large gaps of
  missing distribution data that require imputation".
- Ten countries have no household data and show only the prior (SI Fig. 4 caption).

Predecessors, the same kind of estimate (crop reconciliation):
- Bhatt S et al. Coverage and system efficiencies of insecticide-treated nets in Africa from 2000 to 2017. eLife
  2015;4:e09672 (PMC4758960). "Averaged over all years and all countries, we found the median retention time for
  LLINs in households was 23 (20-28) months." Data: "560 country-years of distribution data triangulated against
  the 102 survey-derived national net crop values". Prior on L allowed "half-lives from 0.7 to 5 years". No
  continent-wide temporal trend. Reviewers objected that the model "only estimates ITN retention indirectly while
  the six studies that Flaxman depended on were directly measuring it."
- Bertozzi-Villa A et al. Maps and metrics of insecticide-treated net access, use, and nets-per-capita in Africa
  from 2000-2020. Nat Commun 2021;12:3589 (doi:10.1038/s41467-021-23707-7, PMC8196080). 161 surveys, 40 countries.
  "35 show LLIN median retention times of under 3 years, with an overall median value of 1.64 years" (IQR
  1.33-2.37); Cameroon the only one over 3 years (3.49). "The model prior on retention time was bounded at 1 year."
  "Many of the countries with the most extreme retention times are also those with the fewest surveys". Caveat in
  their Discussion: "we assume that all nets reported as distributed by NMCPs are successfully provided to
  households"; if "the net distribution pipeline is leaky ... net crop will be overestimated in some years, leading to
  an underestimate of net retention times."
- Koenker H et al. How many mosquito nets are needed to maintain universal coverage: an update. Malar J
  2023;22:200 (doi:10.1186/s12936-023-04609-z, PMC10314435). Uses the MAP country retention times for
  quantification; Discussion: "ITN durability studies typically observe longer median lifespans compared to the
  MAP-estimated ITN retention times", "the divergence is striking" (Liberia MAP 1.0 y against a DM median survival in
  serviceable condition of 4 y); offered reasons: subnational differences, analytical problems in the retention
  estimates, or a Hawthorne effect in DM.

# 2b. PMI durability monitoring cohorts held locally (data/raw/durability; analysis in ../net_age/survival.R)

13 PMI DM sites (Burkina Faso, Burundi, DRC, Ghana, Kenya, Liberia, Madagascar, Mozambique, Niger, Nigeria, Rwanda,
Sierra Leone, Zanzibar), 14,307 labelled campaign cohort nets followed at about 0, 12, 24, 36 months. Interval-censored
compact-sigmoid fit; 95% CI from a cluster bootstrap (pooled: countries, then clusters). From ../net_age/survival_fits.csv:

All-cause loss from the household (given away, discarded/destroyed, used by family elsewhere, lost unknown):
| site | nets (count) | S(1 y) (share present) | S(2 y) (share present) | S(3 y) (share present) | median (years) |
|---|---|---|---|---|---|
| pooled | 14307 | 0.895 (0.867-0.917) | 0.641 (0.565-0.708) | 0.368 (0.277-0.460) | 2.50 (2.20-2.84) |
| lowest: DRC | 810 | 0.807 | 0.428 | 0.149 | 1.81 (1.63-2.02) |
| Kenya | 874 | 0.829 | 0.472 | 0.185 | 1.92 |
| highest: Rwanda | 2130 | 0.944 | 0.795 | 0.597 | 3.48 (3.17-3.79) |

Wear and tear only (discarded; other losses censored): pooled median 4.07 y (3.13-5.27), S(3) 0.687 (0.550-0.799).
The pooled all-cause fit runs to κ → ∞ (a half-Gaussian, S(t) = exp(-log 2 (t / 2.5)^2)); κ = 20 with half-life 2.5 y
reproduces S(1), S(2), S(3) within 0.01.

Reasons for loss at the last round (10 sites whose tables are in ../net_age/survival.log; share of all nets lost):
given away 46%, discarded or used otherwise 41%, lost for unknown reason 12%, used by family elsewhere 1%. Given
away ranges 28% (Madagascar) to 72% (Rwanda).

# 3. Field evidence: prospective cohorts of labelled nets (from the durability agent; key rows checked)

Quantities: (a) all-cause loss from the household (given away, discarded, repurposed, stolen, lost); (b) "functional
survival in serviceable condition" (WHO 2013/PMI): serviceable nets / (distributed - given away/stolen/sold), so it
CENSORS give-aways and can exceed (a); (c) loss to wear and tear only; (d) use.

| Source | Design | Data years | Nets (count) | Present at 1 / 2 / 3 y (% of cohort) | Median (years) |
|---|---|---|---|---|---|
| PMI DM, 13 sites held locally (section 2b) | campaign cohorts | campaigns about 2015-2020 | 14307 | 90 / 64 / 37 (all-cause) | 2.50 all-cause |
| PMI DM, 34 site estimates in published reports (agent) | campaign cohorts | 2015-2023 | - | 3 y: median about 38 (IQR about 25-50) | functional 1.1-5.3; all over about 3 y extrapolated |
| Kilian 2021 Malar J, 10 PMI sites pooled (doi:10.1186/s12936-020-03549-2) | campaign cohorts | 2014-2019 | 4672 | serviceable at 3 y: 17-80, median 51 | functional, median of sites 2.9 (IQR 2.4-3.2) |
| Mechan 2025 bioRxiv, 37 PMI sites, 15 countries (doi:10.1101/2025.03.02.641027) | pooled DM | 2015-2023 | about 10000 | - | "median ITN survival time ... 2.7 years" (functional) |
| Martin 2024 Insects, Tanzania (doi:10.3390/insects15020108), Tables 2-3 | cohort in cRCT | 2019-2022 | 3072 | Interceptor 84/59/37; IG2 79/57/37; Royal Guard 70/40/18; Olyset Plus 49/18/10 (all-cause) | all-cause 2.4 / 2.4 / 1.9 / 1.9 |
| Ngufor 2024 Parasit Vectors, Benin (doi:10.1186/s13071-024-06504-1), Tables 2-3 | cohort in cRCT | 2020-2023 | 2428 | Interceptor 74/53/19; IG2 70/44/20; Royal Guard 57/34/7 (all-cause) | 2.3 / 2.1 / 1.6 |
| Mvungi 2025 Malar J, Tanzania PBO (doi:10.1186/s12936-025-05704-z) | household-randomised | 2020-2023 | 2514 | 80 / 47 / 17 (all-cause) | - |
| Lorenz 2020 PLoS Med, Tanzania (doi:10.1371/journal.pmed.1003248) | randomised cohorts | 2013-2016 | 10571 | 3 y: 45-58 (give-aways censored, so (c)) | functional 2.0-2.6 |
| Briet 2020 Malar J, 7 countries (doi:10.1186/s12936-020-03383-6) | mostly cohorts | 2008-2014 | 12866 | 2 y: 69-98 ((c): destroyed/repurposed only); in use at 2 y: 32-80 | - |

Points:
- Give-aways are a large share of all-cause loss: 46% in the local DM sites; in Benin by 36 months 495 of 638
  Interceptor and 540 of 655 IG2 losses were given away (Ngufor Table 2). Given-away nets mostly stay in the
  community and may still be used.
- New nets: IG2 is like Interceptor (Tanzania 37 vs 37% present at 3 y; Benin 20 vs 19%). Royal Guard and Olyset
  Plus (polyethylene) were lost faster in the trials. Site explains more variance than brand (Briet: country variance
  4.6 × brand variance).
- No era trend: Bhatt 2015 found none 2000-2013; the 2019-2023 PMI cohorts fall in the range of the 2015-2019 ones.
- Biases. DM: the cohort is the nets found at baseline (1-8 months after the campaign), so earlier losses are
  missed; Hawthorne effect (households expect visits) raises retention; sites are purposive; only definite outcomes
  counted. Trials: households had many nets (2.6-2.8 per household in Misungwi), which encourages giving away.
  Retrospective designs (Kilian 2015 Nigeria, Massue 2016) under-count loss through recall.

# 4. Curves compared (curves.R, curves.csv)

S(t): share of one campaign's nets (or users) still held at t years. Mean S 0-3 y: average of S over the 3-year cases
window (no units). Mean retention: integral of S (years). Compact curves use κ = 20 unless stated.

| Curve | S(1 y) | S(2 y) | S(3 y) | mean S 0-3 y | mean retention (years) |
|---|---|---|---|---|---|
| malariasimulation 5 y exponential (first design) | 0.82 | 0.67 | 0.55 | 0.75 | 4.99 |
| Tan 2026 Africa, h 1.78 y, κ 18.6 (second design) | 0.81 | 0.41 | 0.12 | 0.60 | 1.86 |
| Bertozzi-Villa 2021 median 1.64 y | 0.78 | 0.35 | 0.08 | 0.56 | 1.72 |
| Bhatt 2015 median 23 months | 0.83 | 0.47 | 0.17 | 0.63 | 2.00 |
| PMI DM all-cause pooled, h 2.50 y | 0.90 | 0.65 | 0.36 | 0.75 | 2.61 |
| PMI DM all-cause DRC, h 1.81 y | 0.81 | 0.43 | 0.13 | 0.61 | 1.89 |
| PMI DM all-cause Rwanda, h 3.48 y | 0.95 | 0.80 | 0.60 | 0.85 | 3.64 |
| PMI DM wear and tear only, h 4.07 y | 0.96 | 0.85 | 0.69 | 0.89 | 4.26 |
| exponential, median 2.5 y | 0.76 | 0.57 | 0.44 | 0.68 | 3.61 |
| Glover 2026 use, exponential mean 21.0 months | 0.56 | 0.32 | 0.18 | 0.48 | 1.75 |
| Glover 2026 access, exponential mean 26.8 months | 0.64 | 0.41 | 0.26 | 0.55 | 2.23 |

The 5 y exponential and the DM pooled curve give the same mean coverage over 0-3 y (0.75), by coincidence; their
shapes differ (S(1) 0.82 vs 0.90, S(3) 0.55 vs 0.36), so the 5 y exponential has too many old nets.

# 5. Why 5 y and Tan's 1.78 y differ

1. The 5 y is not an estimate. It is Griffin 2010's uncited use-decay rate, carried through the vignette.
2. Tan's attrition is a residual, not an observation: whatever reconciles reported distributions with survey crops.
   Reported distributions are assumed to reach households in full (Bertozzi-Villa 2021 states this, and that a leaky
   pipeline "leading to an underestimate of net retention times"). Under steady inflow the crop is inflow × mean
   retention, so a share of reported nets that never appears in survey crops (leakage, over-reported
   distributions, nets uncounted by surveys, denominator errors) comes out as shorter retention. Tan's mean
   retention 1.86 y is 0.71 × the DM all-cause 2.61 y: equivalent to about 29% of reported nets never being counted.
3. That gap is a lower bound. The national crop loses a net only when it leaves the population; a net given to a
   neighbour stays in the crop. The field quantity matching a national crop is closer to the wear-and-tear curve
   (S(3) 0.69) than to all-cause (0.37), against Tan's 0.12.
4. Identifiability: Tan SI p. 16-17 notes extreme half-lives and identifiability problems where surveys are few or
   distribution data are imputed; 10 countries show only the prior; Bertozzi-Villa bounded the prior at 1 y.
5. Era and nets are not the explanation: no trend 2000-2022, and 2019-2023 cohorts of current and dual-AI nets
   match earlier ones.
6. Genuine disagreement remains on USE: Glover 2026, from DHS use against time since campaign, gets a mean duration
   of use of 21 months (exponential). That is lower than physical presence, consistent with Briet's "in use" falling
   faster than presence, but its exponential form and inferred campaign dates make its early loss (44% in year 1)
   implausible against the cohorts (S(1) 0.70-0.95, except Royal Guard in Benin 0.57 and Olyset Plus in Tanzania
   0.49).

# 6. Recommendation for a continental run of campaign nets (2025 on)

- Quantity wanted: share of people covered by the campaign who are still covered by that net. Best direct evidence:
  prospective cohorts of labelled campaign nets, all-cause loss. Give-aways (upward: the net is often used by someone
  else) and falling use among nets still present (downward) roughly offset; this is an assumption, not measured.
- Central: compact sigmoid (logistic option), half-life 2.5 y, κ 20: logistic_half_life = 912.5 d, logistic_k = 20.
  S(1, 2, 3 y) = 0.90, 0.65, 0.36; pooled DM 95% CI on the half-life 2.2-2.8 y.
- Form: sigmoid, not exponential. Cohorts lose few nets in year 1 (S(1) 0.80-0.95 in DM) and many in years 2-3;
  an exponential cannot fit both. κ ≥ 5 all fit; the DM pooled fit runs to κ → ∞.
- Uncertainty for sensitivity: half-life 1.8-3.5 y (κ 20), the spread of country-level all-cause estimates
  (DRC 1.81, Kenya 1.92, Benin trial IG2 about 2.1 to Rwanda 3.48), which also brackets the dual-AI trial medians
  (1.6-2.4) and Tan's crop curve (1.78) at the low end.
- Not recommended: the 5 y exponential (no data basis; S(3) 0.55) and Tan's curve as the central value (a crop
  residual that absorbs distribution losses; fine as a low-end sensitivity, and consistent with Fig 5's MITN
  use rasters if that consistency is wanted).
- Thin evidence: few cohorts in Nigeria, DRC, Ethiopia, Sudan, Uganda relative to their net volumes; dual-AI
  all-cause data only from two trials (Tanzania, Benin) and three PMI sites (Burkina Faso, Rwanda, Cameroon); no
  cohort measures use of the campaign net by anyone in the community after a give-away.

# 7. Follow-up (5 Dec 2026): the inflow assumption, post-distribution data, and the effect on MITN use

## 7.1 Where the inflow comes from, and the modelling decision

In all three model generations the inflow to households is the REPORTED distribution, capped by stock, and it can only
be revised upward. No parameter lets reported nets fail to arrive.

| Model | Inflow to households | Downward (loss/over-report) parameter? | Source |
|---|---|---|---|
| Flaxman 2010 PLoS Med (doi:10.1371/journal.pmed.1000328) | NMCP reports scaled by a bias parameter | YES: "We include a parameter that captures the relative bias in NMCP reports"; empirical prior that "NMCP reports overestimate the number of nets" "by approximately two-and-a-half times"; loss prior "around 4% of nets are discarded per year", LLINs inactive after 3 y | Methods, "Statistical Model" (quotes via the PLoS page; fragments, not full sentences) |
| Bhatt 2015 eLife (doi:10.7554/eLife.09672; the ITN model behind Bhatt 2015 Nature) | between NMCP-reported (minimum) and all available stock (maximum) | NO, by decision (quote below) | Methods "Estimating national net crops through time"; Appendix 3.2.2.1 |
| Bertozzi-Villa 2021 Nat Commun SI | d̂ ~ N(reported per capita, σ ≤ 0.03 nets per person) × population; then δ = d̂ + φ(stock - d̂), φ ~ Beta(2, β) truncated at 0.25 | NO (only noise of SD up to 0.03 nets per person) | SI Note 1.4.2: "no more LLINs could be distributed than the available stock αy, and no fewer could be distributed than d̂y" |
| Tan 2026 MITN (SI section 3; code src/CropModel/National/NetCropModel.jl, github.com/eugenetkj98/MITN-Public-v2-DEMO) | δ = min(stock, reported) + ϕ(stock - that); ϕ ~ Beta(2, β) truncated at 0.25, β ~ U(20, 24); attrition priors τ ~ U(0.1, 20.7) y, κ ~ U(1, 30) | NO; reported distributions enter without a noise term in the code (line 215: min(stock, sum(DISTRIBUTION_ANNUAL))) | Methods eq. 2; SI section 3.1; code read 5 Dec 2026 |

The decision was made in Bhatt 2015 eLife, against Flaxman 2010 (Methods, "Estimating national net crops through
time"): Flaxman's six-study loss function made the data fail to triangulate, "net crops observed in surveys were too
small, given the data on nets distributed to households and their modelled rate of loss. Their interpretation was that
the number of ITNs distributed each year may be systematically over-reported by NMCPs, and a 'bias parameter' was
included ... As described above, we took a different approach: with no a priori expectation that NMCP distribution
reports exaggerate distribution levels. Rather than fitting the loss function to a small external dataset, we fitted
this function directly to the distribution and net crop data". Appendix 3.2.1.3: "the NMCP reports were assumed to be
of reasonably high fidelity".

Tested? Partly, in the eLife author response (round 2): they regressed survey counts of nets aged < 1, 1-2, 2-3 y on the
NMCP distributions of the matching years and argued that a constant over-report would give equal intercepts; the
intercepts were 5.15, 6.35, 7.75 (log scale; Author response image 1, saved as
sources/bhatt2015_figs/resp_fig1.jpg). They concluded "the sole purpose of Flaxman et al. bias parameter is to
compensate for the deficiencies in their poorly characterised loss function". This shows that loss rises with net age.
It cannot rule out a constant leakage: the intercepts' absolute level is on the survey-sample scale (5.15 on the log
scale would otherwise mean 170 reported nets per counted net), so a constant share of nets never counted is absorbed
into the < 1 y intercept and is not identified. The reviewers had objected that the model "only estimates ITN retention
indirectly".

Bertozzi-Villa 2021 kept the decision and named it as a limitation (main text Discussion): "we assume that all nets
reported as distributed by NMCPs are successfully provided to households"; a leaky pipeline means "net crop will be
overestimated in some years, leading to an underestimate of net retention times." SI 1.3.2: "The values presented here
may not reflect nets lost in the process of distribution, or nets acquired through the private market. To reflect this
uncertainty, wide priors were placed on ITN distribution counts" (the prior SD is at most 0.03 nets per person, about
5% of a campaign of 0.55 nets per person). Tan 2026 does not discuss leakage or over-reporting (main text and SI
searched). Tan's technical paper (J R Soc Interface 2026, doi:10.1098/rsif.2025.0916) could not be read (medRxiv and
publisher returned 403); its abstract does not mention distribution losses.

So, confirmed: reported distributions are the model's inflow floor; any reported nets that never enter (or are never
counted in) surveyed households can only be explained by faster loss. The opposite error also enters: nets bought
privately or given outside reported channels are not in the inflow, which would lengthen fitted retention, so the
fitted half-life is the net of the two.

## 7.2 Post-distribution data

- Tan/MITN uses no post-distribution monitoring (PDM) data, as data or to set an inflow efficiency: the inputs are
  deliveries, reported distributions, AMP campaign trackers (only to split distributions by admin1: "Whilst not
  necessarily accurate, they provide a reasonable prior estimate of subnational level distribution", SI 2.1.2), and
  DHS/MIS/MICS crop data (SI 2.2). Bertozzi-Villa 2021 likewise.
- PMI durability monitoring starts from nets found in households after the campaign, so losses before the household
  are excluded by design. Abílio 2020 (Mozambique): "representative samples of households ... recruited at baseline, 1
  to 6 months after the mass campaign"; "1988 campaign LLIN labelled for follow up". The same design in Obi 2020,
  Haji 2020 (4 months), Mansiangi 2020 (2 months), Raharinjatovo 2024 (1-6 months). Their sample-size calculations
  ASSUME "an initial loss between campaign and baseline survey of 8% of the campaign nets" (Obi 2020, Haji 2020,
  Mansiangi 2020, Methods); this is not measured.
- Whole-population checks of reported campaign nets against nets found in homes:

| Source | Setting, years | Nets recorded as distributed (count) | Found later (count, share) | Time after distribution | Note |
|---|---|---|---|---|---|
| Fernández Montoya et al. 2023 PLoS ONE (doi:10.1371/journal.pone.0282209) | Magude district, Mozambique; campaigns May 2014 and Dec 2017 | 35432 (2014); 44400 (2017) | 2014 nets: at least 31.4% lost by the 2015 census; 2017 nets: 31.8% lost within a year | 2015 census (8-13 months); 2018 survey (about 9-12 months) | District census, so no sampling error. "At least 31% of the nets distributed during the 2014 and 2017 campaigns were lost during the first year post-distribution." Minimum, since nets from other channels are counted too |
| Stabler et al. 2026 Malar J 25:287 (PMC13449829) | Bioko Island, Equatorial Guinea; campaign Oct 2014-Jul 2015, MIS Aug-Sep 2015 | 11599 coded nets to 5101 surveyed houses | 7274 (62.7%) observed; 4325 (37.3%) not observed | under 1 year | Campaign register to the same houses; fate of missing nets unknown |
| PMI DM cohorts (local, section 2b) | 13 sites, campaigns about 2015-2020 | nets found at baseline | 89.5% present at 1 y | from distribution | starts after any pre-household loss |

  Both whole-population studies lose about 31-37% of recorded nets within a year, against about 10% in the cohorts.
  The extra 20-27 points is leakage, register over-counting, sale or departure from the area soon after handover, or
  Hawthorne effects in the cohorts; the studies cannot separate these. Tan's implied share (0.71 of reported nets
  counted over a net's life, section 5) is of the same size.
- Programme reports (not verified; search snippets only): a DRC 2018-2021 campaign report gives 94% of ordered nets
  distributed and 91.3% of households served in PDM; a Global Fund OIG audit (GF-OIG-23-002, 2023) reports nets from
  Guinea's 2019 campaign diverted to Mali (over 10,000) and districts recording more nets distributed than coupons
  served. PDMs usually report households reached, not nets reaching households, so they do not give an inflow
  efficiency directly.

## 7.3 Does this bias MITN access and use?

Mechanism. The MITN crop is anchored to survey crops at survey times; between and after surveys its shape comes from
reported inflow × the fitted loss curve. If truly only a share p of reported nets is counted and counted nets follow the
cohort curve, the fitted (p = 1, fast loss) model matches the long-run crop but gives each campaign too high a peak and
too fast a fall. Access is concave in NPC, so the peak is partly wasted and the trough is not: cycle-mean access is
slightly UNDER-estimated.

Illustration (cycle_bias.R, cycle_bias.csv): steady campaigns of 0.556 reported nets per person; MITN curve (h 1.78 y,
κ 18.6) with p = 1 against the DM curve (h 2.5 y, κ 20) with p = 0.711 (equal long-run crop); access = 1 - exp(-1.8 NPC),
an illustrative map with Tan's slope of 1.8 at zero.
| Scenario | Time since campaign (years) | NPC, MITN (nets per person) | NPC, alternative (nets per person) | Access, MITN (share of people) | Access, alternative (share of people) |
|---|---|---|---|---|---|
| 3-y campaigns | 0 | 0.62 | 0.54 | 0.67 | 0.62 |
| 3-y campaigns | 1 | 0.46 | 0.42 | 0.56 | 0.53 |
| 3-y campaigns | 2 | 0.23 | 0.27 | 0.34 | 0.39 |
| 3-y campaigns | 3 | 0.07 | 0.15 | 0.12 | 0.23 |
| 3-y campaigns | cycle mean | 0.34 | 0.34 | 0.435 | 0.450 |
| 3-y + routine 0.05 nets per person per year | cycle mean | 0.44 | 0.44 | 0.522 | 0.535 |
| 4-y gap (late campaign) | cycle mean | 0.26 | 0.26 | 0.334 | 0.356 |
| 4-y gap (late campaign) | 4 | 0.01 | 0.06 | 0.02 | 0.10 |

- At survey times: anchored, no bias beyond the fit.
- Between surveys: about +5 points (8% relative) of access just after a campaign, -5 points at 2 y, -11 points at
  3 y (half). Use follows access through the use rate, so the same shape.
- Continental annual averages, 2017-2025: countries are at different cycle phases, so the bias is near the cycle mean:
  about -1.5 points of access (-3% relative), -2 points (-6%) where campaigns are late. Small next to the CrI of
  Tan's continental access (48%, 45-51%) and use (40%, 35-46%).
- Projection years (no surveys: attrition calibrated on surveys to 2022, inflows to 2024; our use rasters run to 2025;
  any extension to 2030): the same distortion with no anchor, and it grows when campaigns are delayed or volumes change
  (the model over-reacts to recent inflow). If programmes reduce leakage (for example digital campaign tracking),
  the fitted fast loss would then under-state crop throughout.
- Not covered: survey timing. If surveys cluster early in the cycle (MIS soon after campaigns), the fit weights peaks
  and the bias pattern shifts; Glover 2026 shows survey timing relative to campaigns matters.

Recommendation: no adjustment to the MITN use rasters for Fig 5's continental averages; the mean bias (about -3%
relative, toward lower use) is within the published uncertainty. State it as a limitation. A real fix would refit the
SNF with the loss curve informed by the cohorts (prior from DM) and a per-country inflow efficiency p (prior centred
near 0.7-0.8 from the census studies), calibrated to the same surveys. That needs MITN's distribution inputs and a
rerun of MAP's model; our files (crop by admin1 and month, use rasters) do not identify p and the loss curve
separately. It matters for country-years late in a cycle and for projections, not for continental means.
