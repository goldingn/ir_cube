# Fig. 5 (#75, PR #76): methods text and figure captions

Draft text for the paper and supplement. Fig. 5 is the single-map figure (`figures/epi_impact.png`); the two-map figure (`figures/epi_impact/epi_impact_pinned.png`), the sensitivity figure (`figures/epi_impact/tornado.png`) and the sensitivity maps (`figures/epi_impact/sensitivity_dual_decay_map.png`, `figures/epi_impact/sensitivity_churcher_nets_map.png`) are supplementary. The text describes `R/fig_ento_epi_impact.R`, `R/net_effectiveness.R`, `R/cost_effective_maps.R` and the simulation code (`R/net_sim_emulator.R`: `curves`, `ratio_panel`; `R/fig_epi_impact_supplement.R`: `tornado`, `sensitivity_maps`). The hazard model is in `doc/supp_hut_trial_model.md` and the transmission simulations in `doc/supp_net_simulation_draft.md`. Numbers are from the run logs and tables in `outputs/epi_impact/` (`fig5_render.log`, `fig5_curves_<region>.log`, `fig5_ratio_panel.log`, `fig5_tornado.log`, `class_shares.csv`, `tornado.csv`, `tornado_pinned.csv`).

## Methods

### Effectiveness of nets against resistance

We took the effectiveness of each type of net against resistance from our own simulations with malariasimulation, the transmission model behind MINT (Churcher et al. 2024), with the nets described by our hazard model (Supplementary methods). The simulations follow Churcher et al. (2024): a history of mass campaigns of pyrethroid-only nets, then a mass campaign of the net being evaluated to 70% use. Effectiveness is the share of clinical cases this campaign averts over the 3 years after it, against no new campaign, relative to the share a campaign of pyrethroid-only nets averts against a fully susceptible mosquito population in the same setting.
- e(k): pyrethroid-only nets at bioassay mortality k, 1 at k = 1.
- `e_d(k)`: dual-AI (pyrethroid-chlorfenapyr) nets.
- `e_B(k)`: pyrethroid-PBO nets.

There are eight settings at each prevalence: human biting high or low, indoor biting high or low, and seasonal or perennial transmission, as in MINT's settings (Churcher et al. 2024, appendix 6). Each curve is computed for 200 draws from the hazard-model posterior, at k = 0, 0.01, …, 1, and taken as linear between these points.

### Regions

The hazard model estimates how much of the pyrethroid's effect resistance removes separately for East Africa and for West and Central Africa, and the share of it that PBO restores. Each map cell therefore takes the curves of its region: East is Eastern and Southern Africa (UN M49 intermediate regions) and Sudan; West and Central is the rest. In the panels over Africa, the two regions' curves are mixed within each prevalence band in proportion to the band's weights in each region: its net use of each type (panel A) or its population at risk (panel C).

### Conditioning on prevalence

The effect of resistance on nets depends on transmission intensity. We therefore assigned each map cell the curves of the prevalence nearest its *P. falciparum* parasite rate in 2000 (PfPR2–10; Malaria Atlas Project), with breaks at the midpoints between the simulated levels of 5, 10, 20, 30, 40, 50 and 60%. PfPR in 2000, before nets were scaled up, stands for prevalence without vector control: a cell's PfPR2–10 in 2000 is taken as its prevalence at the no-intervention equilibrium. The simulations take it to the setting's no-intervention entomological inoculation rate (EIR), its receptivity: malariasimulation's `init_EIR`, the EIR at equilibrium without vector control, which fixes the mosquito population for the whole simulation. They do so by the relation between the no-intervention EIR and annual mean PfPR2–10 in simulations without nets, which include treatment as all the simulations do. At that EIR, the simulations with the history of pyrethroid-only nets give the effect of the new campaign. Churcher et al. (2024) used prevalence in children under 5 years towards the end of the transmission season (appendix 6). A cell's biting behaviour and seasonality are unknown, so we treated its prevalence band's eight settings as equally likely.

### Break-even

For a fixed budget, a net of price `p_net` with delivery cost `c_del` buys budget / (`p_net` + `c_del`) nets. A pyrethroid-only net then gives more effective coverage than a dual-AI net where

$$
e(k) > e^{*}\, e_{d}(k), \qquad e^{*} = \frac{p_{\mathrm{net,\, pyr}} + c_{\mathrm{del}}}{p_{\mathrm{net,\, dual}} + c_{\mathrm{del}}}
$$

where `p_net,pyr` and `p_net,dual` are the prices of pyrethroid-only and dual-AI nets, `c_del` is the cost of delivering a net, excluding the net, and e* is the break-even effectiveness. The rule assumes a fixed budget, the same delivery cost for every net type, and effective coverage as the outcome. Churcher et al. (2024) instead ranked nets by cost per case averted. We used Global Fund reference prices for 2026 (USD 1.63 for a pyrethroid-only net and USD 2.35 for a pyrethroid-chlorfenapyr net) and the mean delivery cost of two mass campaigns in Mali in 2015 (Scates et al. 2020), USD 1.87 per net in 2026 dollars, so e* = 0.829.

The break-even bioassay mortality k* is where e(k) = e* `e_d(k)`: above it pyrethroid-only nets are more cost-effective. At PfPR2–10 30%, its posterior median over the hazard-model draws was 51.8% (95% interval 15.3–80.3%) with the East's curves and 55.3% (34.8–82.7%) with West and Central's.

### Effective coverage (panel A)

Effective coverage is net use times effectiveness, summed over three groups of nets: pyrethroid-only nets (LLINs, and conventional ITNs counting as 0.25 of an LLIN), PBO nets and dual-AI nets. Net use is that of the Malaria Atlas Project's net model, divided between the groups by their shares of the net crop in each first-level administrative unit. Each group's effectiveness is its own curve at the cell's susceptibility. Effective coverage is averaged across Africa over the population at risk of each year: that year's population times PfPR in 2000. The counterfactual without resistance takes every net at its effectiveness against fully susceptible mosquitoes (1 for pyrethroid-only nets, 1.00–1.03 for PBO and dual-AI nets).

### Ratio of dual-AI to pyrethroid-only nets (panel B)

Panel B shows `e_d(k)` / e(k), the effective coverage dual-AI nets give relative to the same number of pyrethroid-only nets, against bioassay mortality. It is drawn at one prevalence, PfPR2–10 50.4%, the mean PfPR in 2000 over the population at risk in 2025, with the two regions' curves mixed draw by draw by their shares of that population (East 29.9%). Dual-AI nets are more cost-effective where the ratio exceeds 1 / e* = 1.21. The posterior mean of the ratio crosses this break-even at 61% bioassay mortality. The edges of its 95% credible band cross it at 41% and 87%.

### Effectiveness over time (panel C)

Panel C shows the effectiveness that a pyrethroid-only LLIN would have for each person at risk, whether or not nets are in use there, so that its trend is that of resistance alone. It is averaged over the population at risk in 2000, held fixed over time, and projected to 2030 from the two-stage model's forecasts. The break-even e* `e_d(k)` is averaged in the same way. Its 95% credible interval over the hazard model is taken after the averaging, as panel B's band is. For each hazard-model draw, the difference e(k) − e* `e_d(k)` is averaged as the panel's lines are: over each band's eight settings, with the two regions mixed, over the population at risk in 2000, and at the posterior mean over susceptibility. The interval's lines are the posterior-mean effectiveness minus the 97.5% and 2.5% quantiles of this average over the draws.

### Most cost-effective net (maps)

For each cell we computed the posterior probability p that pyrethroid-only nets are more cost-effective than dual-AI nets in 2025, that is, that e(k) > e* `e_d(k)`, averaged over the cell's settings. We computed it from the 1000 posterior draws of the cell's 2025 susceptibility, with k taken as uniform within each 1% interval.

We classed cells as follows:
- pyrethroid-only nets most cost-effective where p ≥ 0.9, or probably so where p ≥ 0.75;
- dual-AI nets likewise where 1 − p ≥ 0.9 or ≥ 0.75;
- uncertain otherwise.

There are two versions of the map:
- **Marginal** (Fig. 5, panel D; the left column of the sensitivity figure). Each of the 1600 combinations of the 200 hazard-model draws and the eight settings is equally likely, so p averages over the posteriors of both susceptibility and the hazard model.
- **Pinned** (the supplementary two-map figure). The hazard model is held at a percentile of its posterior: for each of the eight settings, the difference e(k) − e* `e_d(k)` at its 2.5th or 97.5th percentile over the hazard-model draws, pointwise in k. These are the bounds of the 95% interval, as in panel B of Fig. 5. p then comes from the posterior of susceptibility alone, averaged over the cell's settings. The 2.5th percentile is the hazard model's lower bound on the advantage of pyrethroid-only nets, the 97.5th its upper bound.

The maps are masked to the limits of transmission.

### Uncertainty

Panel A shows posterior means. The ribbon in panel C is the 95% credible interval from the posterior of the IR cube two-stage model: the 1000 joint draws of each LLIN pyrethroid that the published maps summarise. The three pyrethroids are combined as perfectly correlated, as in the published standard deviation map of susceptibility to the pyrethroids used in LLINs. In panels A and C, the effectiveness curves are their posterior means over the hazard-model draws, taken as known. Panel B and the break-even's interval in panel C show the uncertainty of the hazard model alone.

### Sensitivity

We varied one input at a time and recomputed, from the saved emulator and hazard-model draws, the classes of the marginal map and of the two pinned maps:
- **settings:** only the settings with high, or low, human biting; likewise for indoor biting and for seasonality;
- **prevalence:** every cell at PfPR2–10 5%, or at 60%;
- **break-even e\*:** 0.80 or 0.90, against 0.829 in Fig. 5; and 0.855, about the break-even when freight and procurement fees are added to both net prices, or when cases averted rise less than in proportion to the number of nets;
- **dual-AI product:** PermaNet Dual alone, in place of the survey-weighted mix of dual-AI products;
- **dual-AI decay:** the dual-AI net's insecticidal lifetime set to Churcher et al. (2024)'s value for pyrethroid-pyrrole nets at the same bioassay mortality (their appendix 5), which they take to wane as a pyrethroid-only net's with the same hut-trial mortality;
- **nets:** both net types in the evaluated campaign set to Churcher et al. (2024)'s pyrethroid-only and pyrethroid-pyrrole nets at the same bioassay mortality (their appendices 3 and 5), with their repelling of a net with no insecticide left, 0.24; the history's nets are unchanged. These nets have no posterior uncertainty, so this item's class probabilities come from the posterior of susceptibility and the eight settings alone;
- **emulator error:** a normal error with the emulator's held-out root mean square error added to the log ratio of cases with and without the campaign, independently for each setting, prevalence level, hazard-model draw and net type, the same in both regions;
- **resistance scalings:** the East's curves everywhere, or West and Central's everywhere.

We also drew the marginal map under the dual-AI decay item and under the nets item.

We ranked the inputs by the mean class in the marginal map. Each class was scored from −2 (pyrethroid-only nets most cost-effective, p ≥ 0.9) through −1, 0 (uncertain) and 1 to 2 (dual-AI nets, 1 − p ≥ 0.9), and the scores were weighted by the classes' shares of the population at risk in 2025.

## Figure captions

### Fig. 5 (`figures/epi_impact.png`)

**The impact of pyrethroid resistance on insecticide-treated nets across Africa.**

**(A)** Effective coverage of insecticide-treated nets, 2000–2025: the fraction of the population at risk using a net, weighted by the net's effectiveness, averaged over the population at risk of each year (population × *Pf*PR in 2000). Effective coverage is stacked by net type: dual-AI, PBO, then pyrethroid-only nets. Each type's effectiveness against resistance is from our transmission simulations, with nets from the hazard model. Dotted lines show effective coverage without resistance. The top dotted line is all nets; the gap between it and the stack is the coverage lost to resistance. The lower dotted lines are the tops of the dual-AI and PBO layers without resistance, where those nets are in use.

**(B)** Effective coverage of dual-AI nets relative to the same number of pyrethroid-only nets, against bioassay mortality, at *Pf*PR 50%, the mean over the population at risk in 2025. Line: posterior mean; band: 95% credible interval over the hazard model. The horizontal line is the break-even (1.21), above which dual-AI nets give more effective coverage than pyrethroid-only nets for the same budget. Dashed and dotted drop lines: where the mean and the edges of the band cross it.

**(C)** Effectiveness of a pyrethroid-only LLIN, relative to a fully susceptible mosquito population, averaged over the population at risk in 2000, 2000–2030 (2026–2030 projected, faded). Effectiveness is the share of clinical cases averted that the net keeps against resistance, from our transmission simulations for each cell's prevalence and region. The dashed line is the break-even, above which pyrethroid-only nets give more effective coverage than dual-AI nets for the same budget; dotted lines: its 95% credible interval over the hazard model.

**(D)** The most cost-effective net type in 2025, by the posterior probability that pyrethroid-only nets give more effective coverage than dual-AI nets for the same budget (≥ 90% or ≥ 75%; likewise for dual-AI nets; uncertain where neither reaches 75%). The probability averages over the posteriors of susceptibility and of the hazard model, and over the settings of biting and seasonality. The map is masked to the limits of transmission.

A shows posterior means. The ribbon in C is the 95% credible interval from the posterior of the IR cube model. Costs: Global Fund 2026 reference prices and the mean delivery cost of two mass campaigns in Mali (Scates et al. 2020).

### Supplementary: two maps (`figures/epi_impact/epi_impact_pinned.png`)

**The most cost-effective net type in 2025, with the hazard model at the bounds of its 95% interval.**

**(A)** The hazard model at the 2.5th percentile of the advantage of pyrethroid-only nets. **(B)** At the 97.5th percentile. Colours show the posterior probability that pyrethroid-only nets give more effective coverage than dual-AI nets for the same budget: ≥ 90% or ≥ 75%, likewise for dual-AI nets, and uncertain where neither reaches 75%. The maps are masked to the limits of transmission.

### Supplementary: sensitivity of the maps (`figures/epi_impact/tornado.png`; `R/fig_epi_impact_supplement.R tornado`)

**Sensitivity of the most cost-effective net type in 2025 to one input at a time.** Each bar shows the shares of the population at risk in 2025 in the maps' five classes, within the limits of transmission. The classes run from pyrethroid-only nets most cost-effective (≥ 90%, left) to dual-AI nets most cost-effective (≥ 90%, right). The left column is the marginal map. The other columns, in lighter colours, are the maps with the hazard model at the 2.5th and 97.5th percentiles of its posterior. Each row changes one input (Methods). Rows are ranked by the mean class in the marginal map, with dual-AI nets most cost-effective at the top. The row in bold, with the taller bars, changes no input: its marginal column is the map of Fig. 5, panel D, and its percentile columns are the maps of the two-map figure.

### Supplementary: the map with Churcher et al. (2024)'s dual-AI decay (`figures/epi_impact/sensitivity_dual_decay_map.png`; `R/fig_epi_impact_supplement.R sensitivity_maps`)

**The most cost-effective net type in 2025, with the dual-AI net's insecticidal lifetime from Churcher et al. (2024).** The map of Fig. 5, panel D, recomputed with this lifetime (Methods). Colours show the posterior probability that pyrethroid-only nets give more effective coverage than dual-AI nets for the same budget: ≥ 90% or ≥ 75%, likewise for dual-AI nets, and uncertain where neither reaches 75%. The map is masked to the limits of transmission.

### Supplementary: the map with Churcher et al. (2024)'s nets (`figures/epi_impact/sensitivity_churcher_nets_map.png`; `R/fig_epi_impact_supplement.R sensitivity_maps`)

**The most cost-effective net type in 2025, with the new nets of both types from Churcher et al. (2024).** The map of Fig. 5, panel D, recomputed with Churcher et al.'s pyrethroid-only and pyrethroid-pyrrole nets in the new campaign (Methods). Colours show the posterior probability that pyrethroid-only nets give more effective coverage than dual-AI nets for the same budget: ≥ 90% or ≥ 75%, likewise for dual-AI nets, and uncertain where neither reaches 75%. The map is masked to the limits of transmission.

## Numbers for the text

From `fig5_render.log` and `fig5_ratio_panel.log`.

**Effective coverage across Africa (panel A)**

| Year | Pyrethroid-only | PBO | Dual-AI | Total | No resistance | Lost (points) | Lost (%) |
|---|---|---|---|---|---|---|---|
| 2017 | 28.9 | 0.0 | 0.0 | 28.9 [28.2, 29.5] | 40.3 | 11.4 [10.7, 12.1] | 28.4 [26.7, 30.1] |
| 2024 | 11.5 | 8.2 | 4.2 | 24.0 [23.1, 24.9] | 34.6 | 10.6 [9.6, 11.4] | 30.7 [27.9, 33.1] |

- Pyrethroid-only, PBO, Dual-AI: each group's effective coverage, % of the population at risk; posterior means.
- Total: their sum, %. No resistance: the same with every net at its effectiveness against susceptible mosquitoes, %.
- Lost (points): No resistance − Total, percentage points. Lost (%): Lost (points) as % of No resistance.
- Brackets: 95% credible intervals.

**Effectiveness of a pyrethroid-only LLIN (panel C)**, % (posterior mean [95% credible interval]): 72.7 [70.8, 74.4] in 2017; 65.1 [62.1, 68.4] in 2024; 62.5 [57.3, 68.7] in 2030.

**Break-even of panel C**, % (posterior mean [95% credible interval over the hazard model]): 72.4 [66.4, 80.4] in 2017; 69.6 [63.5, 77.4] in 2024; 68.7 [63.0, 76.4] in 2030.

**Classes of the maps**

| Map | Pyrethroid-only ≥ 90% | ≥ 75% | Uncertain | Dual-AI ≥ 75% | ≥ 90% |
|---|---|---|---|---|---|
| Marginal | 5.7 | 5.2 | 33.6 | 19.6 | 35.9 |
| Pinned, 2.5th percentile | 1.4 | 1.1 | 5.9 | 6.6 | 85.0 |
| Pinned, 97.5th percentile | 29.5 | 14.4 | 31.6 | 7.7 | 16.7 |

- Each class's share of the population at risk in 2025 (2025 population × PfPR in 2000) within the limits of transmission, %.

**Ratio panel (B).** Break-even ratio 1 / e* = 1.206. The posterior mean crosses it at 60.9% bioassay mortality, the 95% band's edges at 40.5% and 87.0%.

## References

- Churcher TS, Stopard IJ, Hamlet A, et al. The epidemiological benefit of pyrethroid–pyrrole insecticide treated nets against malaria: an individual-based malaria transmission dynamics modelling study. Lancet Glob Health 2024; 12: e1973–e1983.
- Scates SS, Finn TP, Wisniewski J, et al. Costs of insecticide-treated bed net distribution systems in sub-Saharan Africa. Malar J 2020; 19: 105.
