# Supplementary methods: transmission simulations behind Fig. 5 (draft text)

We follow Churcher et al. (2024). Where their description is unclear, we follow MINT's current simulation code (CosmoNaught/MINT, `src/simulation_controller/set_bednets.R`, commit d1bef8d).

Draft text for `doc/supp.qmd`, for the section on the simulations behind the effectiveness curves of Fig. 5. Code: `R/net_sim_functions.R` (settings and the malariasimulation runs), `R/net_sim_setup.R` (`retention`, `nets`, `design`), `R/net_sim_runs.R` (`burn_in`, `no_nets`), `R/net_sim_emulator.R` (the emulator and `curves`) and `R/fig_epi_impact_supplement.R` (`net_decay`). Numbers are from the run logs and tables in `outputs/epi_impact/` (`no_nets.log`, `fig5_emulator.log`, `emulator_validation.csv`, `emulator_validation_bands.csv`, `net_decay_misfit.csv`, `fig5_net_draws_<region>.log`, `fig5_curves_<region>.log`, `k_star_<region>.csv`).

## Transmission model and settings

We simulated malaria transmission with malariasimulation 3.0.1, the individual-based model of Imperial College London that underlies MINT (Churcher et al. 2024), as released (100,000 people; three vector species, *An. gambiae* s.s., *An. arabiensis* and *An. funestus*, in proportions 50%, 25% and 25%, as in MINT). Mosquitoes were modelled as compartments, not individuals. Treatment follows MINT's settings (Churcher et al. 2024, appendix 6), with values from MINT's simulation code (mrc-ide/africa_LSM_impact): 41.6% of clinical cases were treated, with artemether-lumefantrine (24.2% of cases) or sulfadoxine-pyrimethamine with amodiaquine (17.4%).

The eight settings other than prevalence follow MINT's settings (Churcher et al. 2024, appendix 6): human biting high or low, indoor biting high or low, seasonal or perennial transmission.
- **Human biting.** 94% (high) or 61% (low) of bites are taken on humans: the mean of the species' anthropophagy Q₀, weighted by their proportions.
- **Indoor biting.** 97% (high) or 78% (low) of bites are taken while people are indoors: the weighted mean of the species' `φ_indoors`.
- **Seasonality.** MINT's seasonal or perennial Fourier coefficients of mosquito abundance, from MINT's simulation code (CosmoNaught/MINT).

MINT's values for each species are not public. So in each setting the three species' default values were moved to the setting's weighted mean by one shift on the logit scale, common to the species, which keeps each value between 0 and 1 and keeps their order:

$$
\mathrm{logit}\, x'_{v} = \mathrm{logit}\, x_{v} + \delta, \qquad \sum_{v} w_{v}\, x'_{v} = \bar{x}
$$

Here `x_v` is the malariasimulation default of species v for Q₀ or `φ_indoors`, `x′_v` its value in the setting, `w_v` the species' proportion, x̄ the setting's target and δ the shift. MINT's indoor biting is one input, so each species' share of bites taken in bed, `φ_bednets`, kept its default ratio to `φ_indoors`.

Each simulation started from equilibrium without nets at its no-intervention entomological inoculation rate (EIR): malariasimulation's `init_EIR`, the EIR at equilibrium without vector control, which fixes the mosquito population for the whole run. The EIR people experience during and after the history is lower, and is an output. Below, EIR means the no-intervention EIR. Day 1 is 1 January of year 0.
- **History.** Mass campaigns of pyrethroid-only nets on 1 January of years 0, 3 and 6, as in MINT's code. There was no routine distribution: Churcher et al. (2024) assume that all nets are distributed through mass campaigns (appendix 6).
- **Switch.** A mass campaign on 1 January of year 9, of the net being evaluated.
- **Counterfactual.** No campaign in year 9. The history's nets keep ageing and being lost.
- **Window.** Clinical cases (all ages) were averaged over the 3 years after the switch, years 9–12, as in MINT.

There was no indoor residual spraying.

## Net distribution and use

At each campaign a share c of the population, drawn at random, received a new net (malariasimulation's default, as in MINT's code). A person who already held a net swapped it for the new one. In malariasimulation every person holding a net sleeps under it, so net use is the share holding a net.

Each campaign brings net use up to a target:
- **History.** 40% after each campaign.
- **Switch.** 70% after the campaign.

The share given nets follows the top-up rule of MINT's code:

$$
c_{i} = \frac{U^{*}_{i} - U_{i}}{1 - U_{i}}
$$

$$
U_{i} = \sum_{j < i} c_{j} \prod_{j < l < i} \left(1 - c_{l}\right) S\left(t_{i} - t_{j}\right)
$$

where `U*_i` is the target of campaign i, `U_i` the expected use just before it, `t_i` its time and S the retention below. A person uses the net from the last campaign that gave them one, if they still hold it. MINT's code computes `U_i` with its own exponential retention; we used ours. This gives c = 0.40, 0.30 and 0.33 at years 0, 3 and 6, and 0.66 at the switch.

The switch's 70% is the mean access to a net at the time of the campaign in 13 PMI ITN durability-monitoring cohorts (campaigns 2015–2020; US President's Malaria Initiative), back-cast from the first survey and multiplied by the share of people with access who used a net, which matches national estimates of that share (Koenker and Kilian 2014; Tan et al. 2026). Churcher et al. (2024) assumed 80% use.

## Net retention

People lose their nets over time. The share of nets still held at time t (years) after a campaign follows the compact sigmoid of Bhatt et al. (2015), malariasimulation's logistic retention:

$$
S(t) = \exp\left(\kappa - \frac{\kappa}{1 - (t / l)^{2}}\right), \quad 0 \le t < l; \qquad S(t) = 0, \quad t \ge l
$$

$$
l = h \left(\frac{\log 2}{\kappa + \log 2}\right)^{-1/2}
$$

where h is the half-life of retention (years), κ the shape parameter, and l the time at which all nets have been lost. In malariasimulation, `logistic_half_life` = 365h days and `logistic_k` = κ.

We used one curve for all settings and for every net, of the history and of the switch:

$$
h = 2.5, \qquad \kappa = 20
$$

These come from the President's Malaria Initiative durability-monitoring cohorts at 13 sites (Burkina Faso, Burundi, the Democratic Republic of the Congo, Ghana, Kenya, Liberia, Madagascar, Mozambique, Niger, Nigeria, Rwanda, Sierra Leone and Zanzibar), which followed labelled campaign nets at rounds about 12, 24 and 36 months after distribution (US President's Malaria Initiative; Kilian et al. 2021). We used them because they observe the loss of individual nets, whereas national estimates of net loss are inferred by reconciling reported distributions with the net crop in household surveys. Churcher et al. (2024) instead assumed that about half as many people use nets 3 years after the campaign as just after it (appendix 6), and MINT's code loses nets at a constant rate, with a mean of 2.1 years.
- **Loss.** A net was counted as lost when it was no longer in the household for any reason: given away, discarded or used otherwise, used by family elsewhere, or lost. Nets in households that moved away or refused were censored.
- **Fit.** Each loss time is interval-censored between the last round at which the net was present and the round at which it was found gone. S(t) was fitted to them by maximum likelihood, pooling the sites.
- **Values.** h is the median of the pooled fit, rounded to 2.5 years. The pooled fit's κ runs to the top of its range, where the curve becomes exp(−log 2 (t/h)²), with no time at which all nets are lost; κ = 20 is within 0.005 of that curve up to 3 years, and with h = 2.5 years reproduces the cohorts' shares of nets held at 1, 2 and 3 years within 0.01.

## Net efficacy

malariasimulation describes a net by the probabilities that a mosquito attempting to feed on a person under it is killed (dₙ) or repelled (rₙ), each declining with the net's age a (days) at one rate set by γₙ, the mean lifetime of the net's insecticidal effect (Griffin et al. 2010; Churcher et al. 2024):

$$
d_{n}(a) = d_{n0}\, e^{-a / \gamma_{n}}
$$

$$
r_{n}(a) = \left(r_{n0} - r_{nm}\right) e^{-a / \gamma_{n}} + r_{nm}
$$

where dₙ₀ and rₙ₀ are the probabilities for a new net and rₙₘ is the probability that a net with no insecticidal effect repels a mosquito. Under a new net the mosquito feeds successfully with probability sₙ₀ = 1 − dₙ₀ − rₙ₀.

rₙₘ differs between nets. For the hazard model's nets it was fitted together with γₙ (Insecticidal decay); in the simulation design it is an input of each net (Simulation design).

A net's repelling when new can be below rₙₘ: on a dual-AI net, chlorfenapyr kills mosquitoes that the untreated net would repel. malariasimulation 3.0.1's `set_bednets()` requires rₙₘ < rₙ₀, so for such nets the check was passed with a smaller value and rₙₘ set after it. The decay of rₙ above is valid either way, and dₙ₀ + rₙ₀ ≤ 1 keeps dₙ + rₙ ≤ 1 at every age.

### New nets

dₙ₀, rₙ₀ and sₙ₀ come from the hazard model, as set out in its section "Probabilities that a net kills, repels or allows feeding": unused nets in East African huts at a typical site and trial (exposure 1), with the resistance scalings of the *An. gambiae* complex. They were computed for 200 evenly spaced posterior draws and for bioassay mortality

$$
k = 0,\ 0.01,\ \ldots,\ 1
$$

Each net type's probabilities are the average over its products, weighted by their shares among the nets of that type recorded in the Demographic and Health Surveys and Malaria Indicator Surveys of 2017–2022. Each product's whole net hazard is multiplied by its effect e^ν; products without hut trials take one new draw of ν from its fitted distribution for each posterior draw.

### Net types and regions

We simulated four net types, with the same distribution and retention:
- **pyrethroid-only** nets;
- **pyrethroid-PBO** nets, in two versions: with the PBO share and resistance scalings of East Africa, and with those of West and Central Africa;
- **dual-AI** nets (pyrethroid-chlorfenapyr).

The resistance scalings differ between the regions, so pyrethroid-only and dual-AI nets have one set of draws for each region. East is Eastern and Southern Africa (UN M49 intermediate regions) and Sudan; West and Central is the rest of Africa.

### The history's nets

The history's nets are pyrethroid-only nets at the setting's bioassay mortality k: the hazard model's posterior mean, the mean over the posterior draws of dₙ₀, rₙ₀ and rₙₘ. γₙ is the inverse of the posterior mean of the decay rate 1/γₙ. The two regions' posterior means differ by at most 0.013 in dₙ₀ and 0.008 in sₙ₀ at any k, so the history uses their average.

### Insecticidal decay

In the hazard model each insecticide on a net loses its hazard at its own rate. The pyrethroid part of a net barely decays; chlorfenapyr and the PBO part decay faster. One exponential cannot follow a net whose insecticides decay at different rates, so for each net type, bioassay mortality and posterior draw we fitted γₙ and rₙₘ together, to both killing and repelling. rₙₘ is then each net type's own end point. This fit departs from Churcher et al. (2024). They scaled the decay by the killing of nets washed 20 times (appendix 1, eqs S26–S27), from a half-life of 2.64 years against susceptible mosquitoes, following Churcher et al. (2016) and Griffin et al. (2010), and set rₙₘ = 0.24, following Griffin et al. (2010).

The hazards at net age t (years), each decayed at its own half-life, give the hazard model's killing d̃ₙ(t) and repelling r̃ₙ(t), with d̃ₙ(0) = dₙ₀ and r̃ₙ(0) = rₙ₀. dₙ₀ and rₙ₀ were kept at these new-net values. γₙ and rₙₘ were fitted by least squares over the first 3 years:

$$
\left(\hat{\gamma}_{n},\ \hat{r}_{nm}\right) = \underset{\gamma_{n},\ r_{nm}}{\arg\min} \sum_{t} w(t) \left[\left(d_{n}(365\, t) - \tilde{d}_{n}(t)\right)^{2} + \left(r_{n}(365\, t) - \tilde{r}_{n}(t)\right)^{2}\right]
$$

$$
w(t) \propto \delta(t)\, S(t), \qquad \sum_{t} w(t) = 1
$$

where dₙ(a) and rₙ(a) are malariasimulation's killing and repelling at age a days (Net efficacy), t = 0, 0.01, …, 3 years, δ(t) are the trapezoid weights of that grid, and S(t) is the share of nets still held (Net retention). The fit is weighted towards the earlier years, in proportion to the share of nets still in use. rₙₘ was bounded to the simulation design's range, 0.20–0.95, and γₙ to 1–10⁶ days. d̃ₙ(t) counts only mosquitoes killed by the insecticides; malariasimulation has its own background mortality, so nothing is subtracted from it.

The fit follows the hazard model closely (Supplementary Fig. Sx, `net_decay.png`). At bioassay mortality 20%, 50% and 80%, the weighted root mean square difference over age had a median over posterior draws of at most 0.013 in killing, 0.0082 in repelling and 0.0038 in feeding, for every net type and region (PBO nets with the PBO share of East Africa at 20%; 97.5% quantiles at most 0.046, 0.028 and 0.021).

The fitted rₙₘ had posterior medians of 0.72–0.79 for pyrethroid-only nets and 0.76–0.82 for PBO and dual-AI nets at these bioassay mortalities. These are above the repelling of an untreated net in the hazard model, 0.637 (95% interval 0.445–0.793). The fitted half-lives of insecticidal decay, H = γₙ log 2 / 365 years, had posterior medians at bioassay mortality 50% of 15.3–15.8 years for pyrethroid-only nets, 4.0–4.9 years for PBO nets and 2.4–2.5 years for dual-AI nets (ranges over the regions and PBO versions). rₙₘ was at a bound in 1.3% of fits, mostly at 0.20, all at bioassay mortality above 65% and most above 80%, where the hazard model's killing barely declines over 3 years; γₙ was then at its upper bound in most of them.

## Simulation design

The simulations were run as a design over the inputs that vary, then emulated.

**Transmission intensity and resistance.** For each of the eight settings, 80 simulations of the 9 years before the switch, the burn-ins, ran at log EIRs and bioassay mortalities k from a scrambled two-dimensional Sobol sequence (Owen's nested uniform scrambling; Owen 1995): EIR 0.4–1000 infectious bites per person per year in seasonal settings and 0.3–600 in perennial ones, and k from 0 to 1. k sets the history's nets. With the history's nets, this gives annual mean prevalence in children aged 2–10 years (PfPR2–10) in the year before the switch from 0.02–0.85% at the lowest to 77–83% at the highest, by setting (`fig5_emulator.log`).

**Nets.** Each of these 640 simulations continued for 3 years without the switch's campaign and with each of 48 nets at the switch, from the same state and with the same random numbers. The 48 nets were the first 48 points of a scrambled four-dimensional Sobol sequence over

$$
s_{n0} \in [0,\ 0.5], \qquad q \in [0,\ 0.8], \qquad \log H \in [\log 0.5,\ \log 25], \qquad r_{nm} \in [0.20,\ 0.95]
$$

$$
d_{n0} = q\,(1 - s_{n0}), \qquad r_{n0} = (1 - q)(1 - s_{n0}), \qquad \gamma_{n} = \frac{365\, H}{\log 2}
$$

where q is the share of blocked attempts that are killed and H the half-life of insecticidal decay (years). This parameterisation gives dₙ₀ + rₙ₀ ≤ 1 by construction. The ranges of sₙ₀ and q cover the hut model's draws for every net type, region and bioassay mortality: sₙ₀ was at most 0.36 and q at most 0.73. The fit of rₙₘ to the hazard model's nets was bounded to the same range (Insecticidal decay), which includes Churcher et al.'s (2024) value of 0.24. In all, the design has 30,720 simulations with nets.

**Prevalence without nets.** A map cell enters the simulations through its prevalence without vector control, PfPR2–10 in 2000 (Fig. 5 methods). The burn-ins are indexed by the no-intervention EIR, which measures the setting's receptivity. A cell's PfPR2–10 in 2000 is taken as its prevalence at the no-intervention equilibrium. So we ran simulations without any nets to relate the EIR to prevalence at that equilibrium. Each started from equilibrium without nets and ran for 6 years, with the same settings, treatment and seasonality as the burn-ins. Its prevalence is the annual mean PfPR2–10 in the last year. Each setting has 50 such simulations, at EIRs evenly spaced in log from 0.02 to 1000 infectious bites per person per year. This is wider than the burn-ins' range, because prevalence without nets is higher than under the history at the same EIR. The settings of each seasonality share their EIRs and random numbers. Biting on people changes prevalence without nets at the same EIR (indoor biting alone does not, without nets), so each setting has its own relation. Between the last two years, logit prevalence changed by −0.008 on average (SD 0.041, largest absolute change 0.23). Each prevalence level's EIR lies within the burn-ins' range. Without nets, PfPR2–10 is 5% at EIRs of 0.38–0.65 across the settings, 10% at 1.0–1.6 and 60% at 47–92; the burn-ins' EIRs start at 0.30–0.43 and end at 553–988.

## Emulator

For each setting, the simulations were emulated by two smooths in mgcv (Wood 2017).

The effect of the switch's campaign was emulated as a tensor-product spline of six inputs, with cubic regression spline bases of dimension 4, 3, 4, 3, 4 and 3, in the order below. It was fitted by fast restricted maximum likelihood with discretised covariates (mgcv's `bam`; Wood et al. 2017), or by restricted maximum likelihood without discretising (`gam`) where that did not converge:

$$
y = \log \frac{C_{1}}{C_{0}} = f\left(\log \mathrm{EIR},\ k,\ s_{n0},\ q,\ \log \gamma_{n},\ r_{nm}\right)
$$

Here C₁ is the clinical cases per person per year over the 3 years after the switch, with the campaign of the net. C₀ is the same without a campaign at the switch, from the same burn-in. k is the bioassay mortality, which sets the history's nets. The other inputs describe the switch's net (Simulation design). Cases were floored at one case in the simulated population over the 3 years, so that a simulation without cases keeps a finite y.

Prevalence without nets was emulated for each setting on the logit scale as a cubic regression spline of log EIR (basis dimension 10), fitted by restricted maximum likelihood to the simulations without nets. It takes prevalence without vector control to log EIR.

In 5-fold cross-validation, each fold leaving out a fifth of the burn-ins with all their branches, or a fifth of the simulations without nets, the held-out root mean square error was:
- 0.071 in y over all settings (0.037–0.143 by setting);
- 0.016 in the share of cases averted, 1 − exp(y), with 95% of absolute errors below 0.030 and the largest 0.74;
- 0.060 in logit prevalence without nets (0.046–0.068 by setting).

The largest errors are in one setting (perennial, high biting on people and indoors) at its lowest EIRs, below the EIR of its 5% prevalence level, which the curves do not use.

By prevalence band (each burn-in at its prevalence without nets, in the band of the nearest prevalence level, as the map's cells take them; the settings pooled), the root mean square error in the share of cases averted was 0.029 in the 5% band (74 burn-ins; 95% of absolute errors below 0.054), 0.009–0.015 in the bands from 10% to 60%, and 0.016 above 65% (173 burn-ins). No burn-in is below 2.5%.

## Effectiveness curves

The effectiveness curves were computed at the prevalence levels

$$
P = 5\%,\ 10\%,\ 20\%,\ 30\%,\ 40\%,\ 50\%,\ 60\%
$$

each read as prevalence without vector control, the annual mean PfPR2–10 without nets. Each setting's log EIR at each level comes from inverting its spline of prevalence without nets. The simulations at that log EIR, with the history's nets, then give the effect of the switch's campaign at each bioassay mortality k. The share of clinical cases it averts, against no campaign at the switch, is

$$
A = 1 - e^{y}
$$

The effectiveness of each net type at bioassay mortality k is its share of cases averted relative to that of a pyrethroid-only net against fully susceptible mosquitoes (k = 1), for each posterior draw, setting, prevalence level and region:

$$
e(k) = \frac{A_{\mathrm{pyr}}(k)}{A_{\mathrm{pyr}}(1)}, \qquad e_{d}(k) = \frac{A_{\mathrm{dual}}(k)}{A_{\mathrm{pyr}}(1)}, \qquad e_{B}(k) = \frac{A_{\mathrm{PBO}}(k)}{A_{\mathrm{pyr}}(1)}
$$

where `A_pyr`, `A_dual` and `A_PBO` are the shares of cases averted by pyrethroid-only, dual-AI and PBO nets. Each is evaluated at the hazard model's sₙ₀, q, γₙ and rₙₘ for that net type, draw and k, with the history's nets at the same k, at the prevalence level's log EIR. So the reference, `A_pyr`(1), is the same setting with fully susceptible mosquitoes, for both the history's nets and the new nets. The eight settings were averaged with equal weight.

The emulator was not extrapolated: draws outside the design were set to its nearest bound. No values of sₙ₀, q or rₙₘ lay outside it. Half-lives above 25 years were set to 25 years: 34% of the pyrethroid-only nets' values in each region, 10% of the PBO nets' with the PBO share of East Africa and 11% with that of West and Central Africa, and 2% of the dual-AI nets'. Half-lives below 0.5 years were 0.06% of the values of PBO nets with the PBO share of East Africa.

The break-even bioassay mortality k* of each draw, above which pyrethroid-only nets are more cost-effective than dual-AI nets, is where e(k) = e* `e_d(k)` (Fig. 5 methods):

| PfPR2–10 | k*, East | k*, West and Central |
|---|---|---|
| 5 | 26.0 (0.0–57.3) | 32.2 (10.6–53.5) |
| 10 | 38.3 (0.0–62.5) | 41.6 (22.4–61.1) |
| 20 | 46.8 (6.9–72.3) | 50.6 (31.4–74.2) |
| 30 | 51.8 (15.3–80.3) | 55.3 (34.8–82.7) |
| 40 | 54.9 (18.2–85.6) | 58.3 (37.7–85.8) |
| 50 | 57.0 (23.0–86.7) | 60.3 (38.7–87.2) |
| 60 | 58.6 (25.2–86.8) | 61.3 (39.6–87.9) |

- PfPR2–10: the prevalence level, %.
- k*: break-even bioassay mortality, %: the posterior median over the hazard-model draws (eight settings averaged), with its 95% interval.
- In no draw were dual-AI nets more cost-effective at every k.

## Figure captions

**Supplementary Fig. Sx (`figures/epi_impact/emulator_validation.png`; `R/net_sim_emulator.R`).** Held-out predictions of the emulator, in 5-fold cross-validation by burn-in. Top: emulated against simulated log ratio of cases with the switch's campaign to cases without it (left) and share of cases averted (right); grey line: equality. Middle: held-out error in the log ratio against log EIR, by stratum. The strata 1–8 are the eight settings: 1–4 seasonal and 5–8 perennial; human biting high in the odd strata and low in the even; indoor biting high in 1, 2, 5 and 6 and low in 3, 4, 7 and 8. Bottom: the same error against the half-life of insecticidal decay (log scale). Colour: feeding success under a new net, sₙ₀.

**Supplementary Fig. Sx (`figures/epi_impact/net_decay.png`; `R/fig_epi_impact_supplement.R net_decay`).** Decay of nets' killing, repelling and feeding with net age, East African settings: the hazard model and its approximation for malariasimulation. Columns: pyrethroid-only nets; PBO nets with the PBO share and resistance scalings of East Africa, or of West and Central Africa; dual-AI nets. Rows: bioassay mortality 20%, 50% and 80%. Colours: killed (blue), repelled (orange), fed (red), as probabilities per feeding attempt. Solid lines: hazard model; dashed lines: approximation for malariasimulation. Lines: posterior means of the hazard model and of each draw's approximation; bands: the hazard model's pointwise 95% intervals.

## References

- Bhatt S, Weiss DJ, Mappin B, et al. Coverage and system efficiencies of insecticide-treated nets in Africa from 2000 to 2017. eLife 2015; 4: e09672.
- Churcher TS, Lissenden N, Griffin JT, Worrall E, Ranson H. The impact of pyrethroid resistance on the efficacy and effectiveness of bednets for malaria control in Africa. eLife 2016; 5: e16090.
- Churcher TS, Stopard IJ, Hamlet A, et al. The epidemiological benefit of pyrethroid–pyrrole insecticide treated nets against malaria: an individual-based malaria transmission dynamics modelling study. Lancet Glob Health 2024; 12: e1973–e1983.
- Griffin JT, Hollingsworth TD, Okell LC, et al. Reducing *Plasmodium falciparum* malaria transmission in Africa: a model-based evaluation of intervention strategies. PLoS Med 2010; 7: e1000324.
- Kilian A, Obi E, Mansiangi P, et al. Variation of physical durability between LLIN products and net use environments: summary of findings from four African countries. Malar J 2021; 20: 26.
- Koenker H, Kilian A. Recalculating the net use gap: a multi-country comparison of ITN use versus ITN access. PLoS One 2014; 9: e97496.
- Owen AB. Randomly permuted (t,m,s)-nets and (t,s)-sequences. In: Niederreiter H, Shiue PJ-S, eds. Monte Carlo and Quasi-Monte Carlo Methods in Scientific Computing. Lecture Notes in Statistics 106. New York: Springer, 1995: 299–317.
- Tan E, van den Berg M, Saddler A, et al. Spatiotemporal analysis of insecticide-treated bednet coverage, age and type in Africa from 2006-2024. Nat Commun 2026; 17: 11819.
- US President's Malaria Initiative. ITN durability monitoring: protocols, questionnaires and data for completed studies. https://www.durabilitymonitoring.org (registered access).
- Wood SN. Generalized Additive Models: An Introduction with R, 2nd edn. Boca Raton: Chapman and Hall/CRC, 2017.
- Wood SN, Li Z, Shaddick G, Augustin NH. Generalized additive models for gigadata: modeling the U.K. black smoke network daily data. J Am Stat Assoc 2017; 112: 1199–1210.
