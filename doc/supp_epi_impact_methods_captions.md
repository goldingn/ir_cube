# Fig. 5 (#75, PR #76): methods text and figure captions

Draft text for the paper and supplement. It describes `R/fig_ento_epi_impact.R`, `R/net_effectiveness.R` and `analysis/hut_model/simulation/` (`curves.R`, `ratio_panel.R`, `tornado.R`). The hut-trial model is in `doc/supp_hut_trial_model.md` and the transmission simulations in `doc/supp_net_simulation_draft.md`. Numbers are from the run logs in `HUT_OUT/logs` (`fig5_render.log`, `fig5_curves_<region>.log`, `fig5_ratio_panel.log`, `fig5_tornado.log`).

<!-- PENDING (Nick): which of the two figures, the single map (epi_impact.png) or the two maps (epi_impact_pinned.png),
is Fig. 5; the other goes to the supplement. -->

## Methods

### Effectiveness of nets against resistance

We took the effectiveness of each type of net against resistance from our own simulations with malariasimulation, the transmission model behind MINT (Churcher et al. 2024), with the nets described by our hut-trial model (Supplementary methods). Effectiveness is the share of clinical cases a net averts over the 3 years after a mass distribution to 60% use, relative to the cases a pyrethroid-only net averts against a fully susceptible mosquito population in the same setting.
- e(k): pyrethroid-only nets at bioassay mortality k, 1 at k = 1.
- `e_d(k)`: dual-AI (pyrethroid-chlorfenapyr) nets.
- `e_B(k)`: pyrethroid-PBO nets.

There are eight settings at each prevalence: human biting high or low, indoor biting high or low, and seasonal or perennial transmission, as in MINT. Each curve is computed for 200 draws from the hut-model posterior, at k = 0, 0.01, …, 1, and taken as linear between these points.

### Regions

The hut model estimates how much of the pyrethroid's effect resistance removes separately for East Africa and for West and Central Africa, and the share of it that PBO restores. Each map cell therefore takes the curves of its region: East is Eastern and Southern Africa (UN M49 intermediate regions) and Sudan; West and Central is the rest. In the panels over Africa, the two regions' curves are mixed within each prevalence band in proportion to the band's weights in each region: its net use of each type (panel A) or its population at risk (panel C).

### Conditioning on prevalence

The effect of resistance on nets depends on transmission intensity. We therefore assigned each map cell the curves of the prevalence nearest its *P. falciparum* parasite rate in 2000 (PfPR2–10; Malaria Atlas Project), with breaks at the midpoints between the simulated levels of 5, 10, 20, 30, 40, 50 and 60%. PfPR in 2000, before nets were scaled up, stands in for prevalence without interventions; the simulations' prevalence is the annual mean PfPR2–10 in the year before the distribution. A cell's biting behaviour and seasonality are unknown, so we treated its prevalence band's eight settings as equally likely.

### Break-even

For a fixed budget, a net of price P with delivery cost D buys budget / (P + D) nets. A pyrethroid-only net then gives more effective coverage than a dual-AI net where

$$
e(k) > e^{*}(D)\, e_{d}(k), \qquad e^{*}(D) = \frac{P_{\mathrm{pyr}} + D}{P_{\mathrm{dual}} + D}
$$

where `P_pyr` and `P_dual` are the prices of pyrethroid-only and dual-AI nets and D the cost of delivering a net, excluding the net. The rule assumes a fixed budget, the same delivery cost for every net type, and effective coverage as the outcome. We used Global Fund reference prices for 2026 (USD 1.63 for a pyrethroid-only net and USD 2.35 for a pyrethroid-chlorfenapyr net) and the mean delivery cost of two mass campaigns in Mali in 2015 (Scates et al. 2020), USD 1.87 per net in 2026 dollars, so e*(D) = 0.829.

The break-even bioassay mortality k* is where e(k) = e*(D) `e_d(k)`: above it pyrethroid-only nets are more cost-effective. At PfPR2–10 30%, its posterior median over the hut-model draws was 51.9% (95% interval 7.4–74.5%) with the East's curves and 54.4% (36.3–76.4%) with West and Central's.

### Effective coverage (panel A)

Effective coverage is net use times effectiveness, summed over three groups of nets: pyrethroid-only nets (LLINs, and conventional ITNs counting as 0.25 of an LLIN), PBO nets and dual-AI nets. Net use is that of the Malaria Atlas Project's net model, divided between the groups by their shares of the net crop in each first-level administrative unit. Each group's effectiveness is its own curve at the cell's susceptibility. Effective coverage is averaged across Africa over the population at risk of each year: that year's population times PfPR in 2000. The counterfactual without resistance takes every net at its effectiveness against fully susceptible mosquitoes (1 for pyrethroid-only nets, 1.00–1.04 for PBO and dual-AI nets).

### Ratio of dual-AI to pyrethroid-only nets (panel B)

Panel B shows `e_d(k)` / e(k), the effective coverage dual-AI nets give relative to the same number of pyrethroid-only nets, against bioassay mortality. It is drawn at one prevalence, PfPR2–10 50.4%, the mean PfPR in 2000 over the population at risk in 2025, with the two regions' curves mixed draw by draw by their shares of that population (East 29.9%). Dual-AI nets are more cost-effective where the ratio exceeds 1 / e*(D) = 1.21. The posterior mean of the ratio crosses this break-even at 58% bioassay mortality (95% interval 37–79%).

### Effectiveness over time (panel C)

Panel C shows the effectiveness that a pyrethroid-only LLIN would have for each person at risk, whether or not nets are in use there, so that its trend is that of resistance alone. It is averaged over the population at risk in 2000, held fixed over time, and projected to 2030 from the two-stage model's forecasts. The break-even e*(D) `e_d(k)` is averaged in the same way. Its 95% credible interval over the hut-trial model is taken after the averaging, as panel B's band is: for each hut-model draw, the difference e(k) − e*(D) `e_d(k)` is averaged as the panel's lines are (over each band's eight settings, the two regions mixed, over the population at risk in 2000, at the posterior mean over susceptibility); the interval's lines are the posterior-mean effectiveness minus the 97.5% and 2.5% quantiles of this average over the draws.

### Most cost-effective net (maps)

For each cell we computed the posterior probability p that pyrethroid-only nets are more cost-effective than dual-AI nets in 2025, that is, that e(k) > e*(D) `e_d(k)`, averaged over the cell's settings. We computed it from the 1000 posterior draws of the cell's 2025 susceptibility, with k taken as uniform within each 1% interval.

We classed cells as follows:
- pyrethroid-only nets most cost-effective where p ≥ 0.9, or probably so where p ≥ 0.75;
- dual-AI nets likewise where 1 − p ≥ 0.9 or ≥ 0.75;
- uncertain otherwise.

There are two versions of the map:
- **Averaged.** Each of the 200 hut-model draws in each of the eight settings is a setting, equally likely, so p averages over the posteriors of both susceptibility and the hut-trial model.
- **Pinned.** The hut model is held at a percentile of its posterior: for each of the eight settings, the difference e(k) − e*(D) `e_d(k)` at its 10th or 90th percentile over the hut-model draws, pointwise in k. p then comes from the posterior of susceptibility alone. The 10th percentile is the hut model's lower bound on the advantage of pyrethroid-only nets, the 90th its upper bound.

The maps are masked to the limits of transmission.

### Uncertainty

The ribbons are 95% credible intervals from the posterior of the IR cube two-stage model: the 1000 joint draws of each LLIN pyrethroid that the published maps summarise. The three pyrethroids are combined as perfectly correlated, as in the published standard deviation map of susceptibility to the pyrethroids used in LLINs. In panels A and C, the effectiveness curves are their posterior means over the hut-model draws, taken as known. Panel B and the break-even's interval in panel C show the uncertainty of the hut-trial model alone.

### Sensitivity

We varied one input at a time and recomputed the maps' classes from the saved emulator and hut-model draws:
- **settings:** only the settings with high, or low, human biting; likewise for indoor biting and for seasonality;
- **prevalence:** every cell at PfPR2–10 5%, or at 60%;
- **break-even e\*(D):** 0.80 or 0.90, against 0.829 in Fig. 5; and 0.855, about the break-even when freight and procurement fees are added to both net prices, or when cases averted rise less than in proportion to the number of nets;
- **dual-AI product:** PermaNet Dual alone, in place of the survey-weighted mix of dual-AI products;
- **dual-AI decay:** the dual-AI net's insecticidal decay set to the pyrethroid-only net's, as MINT assumes;
- **emulator error:** a normal error with the emulator's held-out root mean square error added to the log ratio of cases with and without nets, independently for each setting, prevalence level, hut-model draw and net type, the same in both regions;
- **resistance scalings:** the East's curves everywhere, or West and Central's everywhere.

## Figure captions

### Fig. 5, single map (`figures/epi_impact.png`)

**The impact of pyrethroid resistance on insecticide-treated nets across Africa.**

**(A)** Effective coverage of insecticide-treated nets, 2000–2025: the fraction of the population at risk using a net, weighted by the net's effectiveness, averaged over the population at risk of each year (population × *Pf*PR in 2000). Effective coverage is stacked by net type: dual-AI, PBO, then pyrethroid-only nets. Each type's effectiveness against resistance is from our transmission simulations, with nets from the hut-trial model. Dotted lines show effective coverage without resistance; the gap between the top dotted line and the stack is the coverage lost to resistance.

**(B)** Effective coverage of dual-AI nets relative to the same number of pyrethroid-only nets, against bioassay mortality, at *Pf*PR 50%, the mean over the population at risk in 2025. Line: posterior mean; band: 95% credible interval over the hut-trial model. The horizontal line is the break-even (1.21), above which dual-AI nets give more effective coverage than pyrethroid-only nets for the same budget. Dashed and dotted drop lines: where the mean and the edges of the band cross it.

**(C)** Effectiveness of a pyrethroid-only LLIN, relative to a fully susceptible mosquito population, averaged over the population at risk in 2000, 2000–2030 (2026–2030 projected, faded). Effectiveness is the share of clinical cases averted that the net keeps against resistance, from our transmission simulations for each cell's prevalence and region. The dashed line is the break-even, above which pyrethroid-only nets give more effective coverage than dual-AI nets for the same budget; dotted lines: its 95% credible interval over the hut-trial model.

**(D)** The most cost-effective net type in 2025, by the posterior probability that pyrethroid-only nets give more effective coverage than dual-AI nets for the same budget (≥ 90% or ≥ 75%; likewise for dual-AI nets; uncertain where neither reaches 75%). The probability averages over the posteriors of susceptibility and of the hut-trial model, and over the settings of biting and seasonality. The map is masked to the limits of stable transmission.

Ribbons in A and C are 95% credible intervals from the posterior of the IR cube model. Costs: Global Fund 2026 reference prices and the mean delivery cost of two mass campaigns in Mali (Scates et al. 2020).

### Fig. 5, two maps (`figures/epi_impact_pinned.png`)

**The impact of pyrethroid resistance on insecticide-treated nets across Africa.**

**(A)** As in the single-map figure.

**(B)** Effective coverage of dual-AI nets relative to the same number of pyrethroid-only nets, against bioassay mortality, at *Pf*PR 50%, the mean over the population at risk in 2025. Dashed lines: the 90th and 10th percentiles over the hut-trial model, which match maps D and E; band: 95% credible interval. The dotted horizontal line is the break-even (1.21), above which dual-AI nets give more effective coverage than pyrethroid-only nets for the same budget. Drop lines: where each percentile crosses it.

**(C)** Effectiveness of a pyrethroid-only LLIN, as in the single-map figure. Dashed lines: the break-even with the hut-trial model at the percentiles of maps D (upper line) and E (lower line).

**(D, E)** The most cost-effective net type in 2025, by the posterior probability that pyrethroid-only nets give more effective coverage than dual-AI nets for the same budget (≥ 90% or ≥ 75%; likewise for dual-AI nets; uncertain where neither reaches 75%), with the hut-trial model at the 10th (D) and 90th (E) percentile of the advantage of pyrethroid-only nets. The probability is over the posterior of susceptibility, averaged over the settings of biting and seasonality. The maps are masked to the limits of stable transmission.

Ribbons in A and C are 95% credible intervals from the posterior of the IR cube model. Costs: Global Fund 2026 reference prices and the mean delivery cost of two mass campaigns in Mali (Scates et al. 2020).

### Supplementary: sensitivity of the maps (`tornado.png`; `tornado.R`)

**Sensitivity of the most cost-effective net type in 2025 to one input at a time.** Each bar shows the shares of the population at risk in 2025, within the limits of transmission, in the maps' five classes, from pyrethroid-only nets most cost-effective (≥ 90%, left) to dual-AI nets (≥ 90%, right). Columns: the map with the hut-trial model at its 10th percentile, the map averaged over it, and the map at its 90th percentile. Rows: one input changed (Methods), ranked by the mean class in the averaged map (pyrethroid-only ≥ 90% scored −2 to dual-AI ≥ 90% scored 2, weighted by the shares), with dual-AI nets most cost-effective at the top. Bold: Fig. 5.

## Numbers for the text

From `fig5_render.log` and `fig5_ratio_panel.log`.

**Effective coverage across Africa (panel A)**

| Year | Pyrethroid-only | PBO | Dual-AI | Total | No resistance | Lost (points) | Lost (%) |
|---|---|---|---|---|---|---|---|
| 2017 | 28.3 | 0.0 | 0.0 | 28.3 [27.6, 29.0] | 40.3 | 12.0 [11.3, 12.7] | 29.8 [28.1, 31.5] |
| 2024 | 11.3 | 8.1 | 4.1 | 23.4 [22.6, 24.4] | 34.7 | 11.3 [10.3, 12.1] | 32.5 [29.7, 34.9] |

- Pyrethroid-only, PBO, Dual-AI: each group's effective coverage, % of the population at risk; posterior means.
- Total: their sum, %. No resistance: the same with every net at its effectiveness against susceptible mosquitoes, %.
- Lost (points): No resistance − Total, percentage points. Lost (%): Lost (points) as % of No resistance.
- Brackets: 95% credible intervals.

**Effectiveness of a pyrethroid-only LLIN (panel C)**, % (posterior mean [95% credible interval]): 71.3 [69.5, 73.0] in 2017; 63.8 [60.9, 67.1] in 2024; 61.2 [56.1, 67.3] in 2030.

**Break-even of panel C (single map)**, % (posterior mean [95% credible interval over the hut-trial model]): 70.3 [64.7, 78.0] in 2017; 67.2 [61.5, 75.1] in 2024; 66.2 [60.9, 74.2] in 2030.

**Classes of the maps**

| Map | Pyrethroid-only ≥ 90% | ≥ 75% | Uncertain | Dual-AI ≥ 75% | ≥ 90% |
|---|---|---|---|---|---|
| Averaged | 6.3 | 6.0 | 36.6 | 20.3 | 30.8 |
| Pinned, 10th percentile | 2.8 | 3.1 | 14.7 | 14.7 | 64.7 |
| Pinned, 90th percentile | 19.8 | 12.2 | 35.3 | 12.8 | 19.9 |

- Each class's share of the population at risk in 2025 (2025 population × PfPR in 2000) within the limits of transmission, %.

**Ratio panel (B).** Break-even ratio 1 / e*(D) = 1.206. The posterior mean crosses it at 58.3% bioassay mortality, the 95% band's edges at 36.8% and 79.4%; the 10th and 90th percentiles at 45.2% and 71.8%.

## References

- Churcher TS, Stopard IJ, Hamlet A, et al. The epidemiological benefit of pyrethroid–pyrrole insecticide treated nets against malaria: an individual-based malaria transmission dynamics modelling study. Lancet Glob Health 2024; 12: e1973–e1983.
- Scates SS, Finn TP, Wisniewski J, et al. Costs of insecticide-treated bed net distribution systems in sub-Saharan Africa. Malar J 2020; 19: 105.
