net_age: average age of ITNs in household use, for averaging hut mortality over net age (4 Dec 2026)

Read-only use of data/raw; nothing in the repo was changed.

# 1. Primary source: Tan et al. 2026 (MITN, the model behind the IR cube's net-use covariate)

Tan E, van den Berg M, Saddler A, Vargas C, Weiss DJ, Bertozzi-Villa A, Bhatt S, Symons TL. Spatiotemporal analysis
of insecticide-treated bednet coverage, age and type in Africa from 2006-2024. Nat Commun 2026,
doi:10.1038/s41467-026-78456-2 (preprint medRxiv 10.1101/2025.11.25.25341025). The Supplementary Information was read
from static-content.springer.com/esm/art%3A10.1038%2Fs41467-026-78456-2/MediaObjects/41467_2026_78456_MOESM1_ESM.pdf.
Code: github.com/eugenetkj98/MITN-Public-v2-DEMO (no fitted parameters in it).

Loss function (SI section 3, "Net Attrition"), with t in months and τ in years:

$$
f(t) = \exp\left(\kappa\left(1 - \frac{1}{1 - \left(t / 12\tau\right)^{2}}\right)\right), \quad 0 < t < 12\tau; \qquad f(t) = 0 \text{ otherwise}
$$

This is the two-parameter compact sigmoid of Bhatt et al. 2015. Bhatt-BV (Bertozzi-Villa et al. 2021) fixed κ = 20;
MITN estimates both τ and κ, first nationally and then per admin1 with the national values as priors (EM fit, then MCMC).
PBO and dual-AI nets are given the LLIN parameters. Removal covers all causes, not only wear and tear.

Published parameter values: the paper and SI do not tabulate τ or κ. They show only the LLIN attrition half-life
(time to f = 0.5, years), median and 95% CrI per country, in SI Fig. 4 (page 19), beside Bhatt-BV 2021.
- tan2026_si_fig4_halflives_digitised.csv: the values read from the figure's vector graphics (marker and bar
  coordinates, calibrated on the y tick labels; accuracy about ±0.03 years). Columns: iso3;
  mitn_halflife_median_y, mitn_lo_y, mitn_hi_y (years, MITN median and 95% CrI); bv2021_* (years, the same for
  Bhatt-BV 2021, blank where BV did not model the country).
- Ten countries have CrIs wider than 1.5 years: ETH, SWZ, SSD, DJI, ERI, SDN, BWA, GNQ, SOM and NAM. The SI says
  that wide intervals mean no household data, so only the prior is shown. They are flagged prior_only and left out.
- For the 34 countries with data, the median half-life is 1.58 years (range 0.35 MRT to 4.17 CMR).
- The fitted national and admin1 τ and κ are written by Tan's SummariseNationalMITN_attrition.jl to
  net_attrition_posteriors.csv (MITN outputs on MAP's EFS, not public). Ask Eugene Tan for that file (run 08) to get
  the exact curves.

Published net-age results (main text, Fig. 4). These are for the net crop (all nets owned), not for nets in use. The
model has no age effect on use.
- The continental mean age of the crop fell during the scale-up before about 2015, then stabilised at about
  1.25 years.
- The paper states the mean net age from DHS reports for 2015 onwards as about 1.48 years. It attributes the
  difference to errors in household-reported ages.
- End of 2024: 52% of the crop is under 1 year old (61% at end 2018), and about 10% is over 2 years old.
- Country maps of mean age are in Fig. 6 (2010, 2015, 2020, 2023), and country age-demography panels are in SI
  section 6. Neither is given as numbers.

# 2. Mean age of nets under Nick's 3-year cycle, using the MITN loss function

Script: mean_age_tan.R. Outputs: mean_age_tan_by_country.csv, mean_age_tan_summary.csv and
age_density_0_3_tan_median.csv.

Nets enter as one campaign pulse every 3 years, and nets older than 3 years are dropped, as Nick specified. The age
density among nets present at a random time in the cycle, and its mean, are:

$$
g(a) = \frac{f(a)}{\int_0^3 f(s)\, ds}, \qquad 0 \le a \le 3
$$

$$
\bar a = \frac{\int_0^3 a\, f(a)\, da}{\int_0^3 f(a)\, da}
$$

Here a is the net's age in years and f is the loss function with t = 12a. κ is not published, so τ is solved from each
half-life h for a given κ:

$$
\tau = h \left(\frac{\log 2}{\kappa + \log 2}\right)^{-1/2}
$$

κ = 1, 5, 20 (Bhatt-BV) and 10^4 (the half-Gaussian limit) were tried.

Mean age ā (years) for the 34 countries with data:
| kappa | at median half-life 1.58 y | median over countries | 10th-90th percentile | min-max |
|-------|----------------------------|-----------------------|----------------------|---------|
| 1     | 0.83 | 0.83 | 0.52-1.33 | 0.18-1.44 |
| 5     | 0.95 | 0.95 | 0.60-1.32 | 0.21-1.42 |
| 20    | 0.99 | 0.99 | 0.65-1.31 | 0.23-1.41 |
| 1e4   | 1.01 | 1.01 | 0.68-1.31 | 0.24-1.41 |

Per-country values with the half-life CrI propagated are in mean_age_tan_by_country.csv: mean_age_0_3_lo and _hi
(years) are ā at the CrI ends; S3 is f at 3 years (no units). Removing the 3-year truncation changes ā by 0.05 years
or less at the median half-life (mean_age_untrunc). Only 2-8% of nets survive to 3 years.

age_density_0_3_tan_median.csv gives the density table at h = 1.58 years. Columns: kappa; age_y (years); S (share
of a campaign's nets still present, no units); g_per_year (density, per year, integrating to 1 over 0-3 years). For
κ = 20, g falls from 0.61 per year at age 0 to 0.47 at 1 year, 0.20 at 2 years and 0.04 at 3 years.

Nick's fallback of 1.5 years (uniform ages over 0-3 years) assumes no attrition. With the MITN half-lives the 3-cycle
mean is about 1.0 year (country range about 0.65-1.3). Continuous flows (routine and school nets) put the published
crop mean at about 1.25 years.

# 3. Cross-check: PMI durability monitoring cohorts (data/raw/durability, 13 countries)

No codebook is included. The codes were read from the DRC master file, which stores labels as text, and checked
against the numeric files by cross-tabulation (xtab.txt).
- attr: 0 = net present; 1 = given away; 2 = discarded or used otherwise (wear and tear, also surv = 0);
  3 = used by family elsewhere; 4 = household moved or refused; 5 = net lost, unknown reason; 9 = unknown.
- tdistr = months since the campaign distribution at that round (household level).

Several csvs contain unquoted "Month D, YYYY" dates. read_dm.R rejoins them before parsing.

Script: survival.R. Outputs: survival_fits.csv, survival_draws.csv and survival_observed.csv.
- Data: one row per cohort net in the cnet master files (files.R), with status at rounds 0-3 (Burundi 0-2).
- Each net is interval-censored between the last round it was seen present and the first round it was lost.
  - Wear-and-tear definition (the PMI DM one): attr 2 is a failure; other losses are right-censored at the last
    round present.
  - All-cause sensitivity: attr 1, 2, 3 and 5 are failures.
  - attr 4 and 9 (household lost to follow-up, unknown) are right-censored.
- The curve is the same compact sigmoid with free κ and τ, fitted by maximum likelihood per country and pooled.
- 95% intervals come from a 200-draw cluster bootstrap; the pooled fit resamples countries, then clusters.

Median survival (years; from survival.log, intervals in survival_fits.csv, stat = "median"):
- Wear and tear: pooled 4.07 (95% CI 3.13-5.27); countries 2.67 (DRC) to 9.30 (Rwanda); medians beyond about 3.5 years are
  extrapolations.
- All causes: pooled 2.50 (2.20-2.84); countries 1.81 (DRC) to 3.48 (Rwanda).

Mean age on 0-3 years under the 3-year cycle (stat = "mean_age_0_3"): wear and tear pooled 1.41 (95% CI 1.36-1.44; countries
1.30-1.48); all causes pooled 1.27 (95% CI 1.21-1.32; countries 1.10-1.38).

The κ estimates often run to the boundary (very large), meaning near-Gaussian curves. Within 0-3 years the data fix
S(t); κ and τ separately are not identified.

Net survival is clearly longer in the DM cohorts than in MITN: the all-cause median is 2.5 years, against MITN's
1.58-year half-life. Likely reasons:
- MITN's attrition is the net removal implied by reconciling distribution counts with survey net crops. It
  includes distribution losses and over-reported distributions.
- The DM cohorts are nets confirmed received and labelled at baseline.

The DM figures therefore bound the mean age from above (1.3-1.4 years).

Not done (time): the observed ages of all nets in DM households by round, and use-weighting by uselast
(observed_age.R is written but fails on a column-name difference in one country's cohort file). The deconvolution of
netcrop_multitype_timeseries.csv into inflows and age structure was also not done. It needs the admin1 τ and κ,
which are not public, and the paper already reports the crop's mean age (1.25 years).

# 4. Other files in data/raw (no age information)

- nets_by_ingredients_20240625.csv: brand and active-ingredient counts per survey.
- itn/nets_per_capita and itn/net_use: annual mean rasters.
- itn/net_use_20261130/netcrop_multitype_timeseries.csv: monthly net crop by type and admin1. It has no ages, but
  ages could be reconstructed by deconvolution if the loss function were known.

# 5. Recommendation

Average hut mortality over g(a) rather than using a single mean age. Hut mortality falls non-linearly with age, and
g is skewed (most mass under 1.5 years, a thin tail to 3 years), so mortality at the mean age is not the mean
mortality.

Use the MITN loss function at the median data-country half-life of 1.58 years with κ = 20, which is close to all κ ≥ 5:
- mean age 0.99 years;
- country spread 0.65-1.31 years (10th-90th percentile).

If a single static number is needed, use about 1.0 year. 1.25 years (MITN crop, continuous flows) and 1.3-1.4 years
(DM cohorts) are upper sensitivities; Nick's 1.5 years is the no-attrition limit.

Caveats:
- MITN κ is unpublished (the shape matters little: ā 0.95-1.01 for κ ≥ 5).
- Half-lives were digitised from a figure.
- Use is not weighted by age; MITN assumes none, and the DM uselast check was not finished.
- Real distributions are not strict 3-year pulses.
