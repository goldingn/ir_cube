# Epi impact (#75, PR #76): methods text and figure captions

Draft text for the paper, written 30 Nov 2026 for an agent updating the manuscript. It describes the code on branch `epi-impact` at commit a815895 or later (`R/net_effectiveness.R`, `R/fig_ento_epi_impact.R`, `R/fig_effectiveness_curves.R`, `R/fig_mint_smoothing.R`). The PR #76 description holds the full methods and the numbers; this file adds paper-ready wording for the parts that are new. Numbers come from the figure scripts' logs; check them against the PR before use.

## Methods

### Effectiveness of pyrethroid-only nets against resistance

We took the effectiveness of a pyrethroid-only net against resistance from the simulations of the MINT malaria transmission model behind Churcher et al. (2024), which the authors released publicly (MINT-data-v20230208; Zenodo, doi:10.5281/zenodo.8344312).

- **The simulations.** We used the runs of a mass distribution of pyrethroid-only nets at 60% use, compared with none, in settings with no prior nets or indoor residual spraying. There are 56 settings: prevalence in children under 5 of 5, 10, 20, 30, 40, 50 or 60%; human biting high or low; indoor biting high or low; and seasonal or perennial transmission. Each setting is simulated at bioassay mortality of 0, 20, 40, 60, 80 and 100%.
- **The effect.** We measured the nets' effect as the clinical cases they avert: the mean clinical cases per person per year over the three years after distribution, without nets minus with them.
- **Effectiveness.** We expressed it relative to the cases averted against a fully susceptible population in the same setting, and interpolated linearly between the simulated mortalities.

### Smoothing the simulations

Each row of the MINT output is the mean of three stochastic simulations, and each resistance level was calibrated separately. Their cases therefore carry noise, which we estimated in two independent ways:
- the six simulations of a setting without nets, one for each resistance level, which resistance cannot affect, differ by a median coefficient of variation of 1.7%;
- cases with nets deviate from a smooth curve in net use by 2.1% (residual SD of log cases).

Because effectiveness is a ratio of differences between cases, this noise propagates strongly. Unsmoothed, 24 of the 280 values exceeded 1, and 38 of the 56 curves fell as mortality rose at some point.

We therefore smoothed the cases before computing effectiveness:
- **Without nets:** the mean of each setting's six simulations.
- **With nets at 60% use:** the fitted value of a quadratic regression of log cases on net use. We fitted it to the nine net-use levels (20–100%) simulated for each setting and resistance level. A cubic left the same residual noise.

After smoothing, no value exceeded 1 and one curve was non-monotone. Simulating the noise remaining after smoothing moved the break-even bioassay mortality (below) by 0.7–2.6 percentage points (SD), so we treated the smoothed curves as known.

### Conditioning on prevalence

The effect of resistance on nets depends on transmission intensity in MINT. We therefore assigned each map cell the MINT settings of the prevalence nearest its *P. falciparum* parasite rate in 2000 (PfPR2–10; Malaria Atlas Project), with breaks at the midpoints between MINT's levels. PfPR in 2000, before nets were scaled up, stands in for MINT's prevalence without interventions, which is measured in children under 5. A cell's biting behaviour and seasonality are unknown, so we treated its prevalence band's eight settings as equally likely:
- the effectiveness at a cell is the mean of their curves;
- the probability that pyrethroid-only nets are the more cost-effective (below) is the mean of the probabilities under each setting.

### Most cost-effective net (panel C)

For each cell we computed the posterior probability p that a pyrethroid-only net's effectiveness in 2025 exceeds the break-even effectiveness, averaged over the cell's eight settings. We computed it from the 1000 posterior draws of 2025 susceptibility.

We classed cells as follows:
- pyrethroid-only nets most cost-effective where p ≥ 0.9, or probably so where p ≥ 0.75;
- dual-AI nets likewise where 1 − p ≥ 0.9 or ≥ 0.75;
- uncertain otherwise.

The break-even bioassay mortality of each prevalence band's mean curve rose with prevalence, from 27.6% at 5% prevalence to 48.9% at 60%: 3.7 percentage points per 10 points of prevalence.

## Figure captions

### Fig. 5 (`figures/epi_impact.png`)

**The impact of pyrethroid resistance on insecticide-treated nets across Africa.**

**(A)** Effective coverage of insecticide-treated nets, 2000–2025: the fraction of the population at risk using a net, weighted by the net's effectiveness, averaged over the population at risk of each year (population × *Pf*PR in 2000). Effective coverage is stacked by net type: dual-AI, PBO, then pyrethroid-only nets. PBO and dual-AI nets are assumed to lose no effectiveness to resistance. Dotted lines show effective coverage without resistance; the gap between the top dotted line and the stack is the coverage lost to resistance.

**(B)** Effectiveness of a pyrethroid-only LLIN, relative to a fully susceptible mosquito population, averaged over the population at risk in 2000, 2000–2030 (2026–2030 projected, faded). Effectiveness is the share of clinical cases averted that the net keeps against resistance, from the MINT simulations of Churcher et al. (2024) for each cell's prevalence. The dashed line is the break-even effectiveness (0.829), above which pyrethroid-only nets give more effective coverage than dual-AI nets for the same budget.

**(C)** The most cost-effective net type in 2025, by the posterior probability that pyrethroid-only nets give more effective coverage than dual-AI nets for the same budget (≥ 90% or ≥ 75%; likewise for dual-AI nets; uncertain where neither reaches 75%). The map is masked to the limits of stable transmission.

Ribbons and probabilities are from the posterior of the IR cube model (95% credible intervals). Costs: Global Fund 2026 reference prices and the mean delivery cost of two mass campaigns in Mali (Scates et al. 2020).

### Supplementary: effectiveness curves (`figures/effectiveness_curves.png`)

**Effectiveness of a pyrethroid-only LLIN against bioassay mortality, by prevalence.** Each curve is the mean of the eight MINT settings (Churcher et al. 2024) at one prevalence in children under 5 (PfPR, colour), after smoothing the simulations (Supplementary Figs [smoothing]). Effectiveness is the share of clinical cases averted that the net keeps relative to a fully susceptible mosquito population. Points are the simulated levels of resistance; curves are linear between them. The dashed horizontal line is the break-even effectiveness (0.829). Above it pyrethroid-only nets are more cost-effective than dual-AI nets; below it dual-AI nets are. Dotted vertical lines mark where each curve crosses the break-even. Their labels give the break-even bioassay mortality with its 95% interval from the simulation noise remaining after smoothing.

### Supplementary: smoothing fits (`figures/mint_smoothing_fits.png`)

**Clinical cases in the MINT simulations, against net use.** Panels are the 56 settings: rows by prevalence in children under 5 (PfPR), columns by human and indoor biting and seasonality. Points are mean clinical cases per person per year over the three years after a mass distribution of pyrethroid-only nets, coloured by bioassay mortality. Lines are quadratic fits of log cases on net use for each setting and resistance level. Points at net use 0 are the simulations without nets, one for each resistance level; crosses are their mean. The dashed line marks the 60% use at which effectiveness is computed. The y axis is logarithmic.

### Supplementary: effectiveness by setting (`figures/mint_smoothing_effectiveness.png`)

**Effectiveness of a pyrethroid-only LLIN against bioassay mortality in each MINT setting, before and after smoothing.** Panels as in Supplementary Fig. [smoothing fits]. Grey points are effectiveness from the simulations as published, with 95% intervals from the simulations' run-to-run noise. Black lines are effectiveness from the smoothed cases, with grey ribbons for the 95% interval of the noise remaining after smoothing. The solid horizontal line is full effectiveness and the dashed line the break-even effectiveness (0.829).
