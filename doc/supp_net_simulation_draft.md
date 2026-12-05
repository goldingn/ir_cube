# Supplementary methods: nets in the transmission simulations (draft text)

Draft text for `doc/supp.qmd`, for the section on the simulations behind the effectiveness curves of Fig. 5. Code: `analysis/hut_model/mint_sim/` (`common.R`, `sim_malariasimulation.R`, `design_v2.R`, `make_net_draws.R`, `emulator_v2.R`, `curves_v2.R`) and the decay fits (`dual_ai/net_age/decay/decay.R`, `DECAY_FIT=net`).

## Transmission model and settings

We simulated malaria transmission with malariasimulation 3.0.1, the individual-based model of Imperial College London that underlies MINT (Churcher et al. 2024), as released (100,000 people; three vector species, *An. gambiae* s.s., *An. arabiensis* and *An. funestus*, in proportions 50%, 25% and 25%; 41.6% of clinical cases treated). The eight settings other than prevalence follow MINT: human biting high or low, indoor biting high or low, seasonal or perennial transmission (Churcher et al. 2024, appendix 6). Each simulation ran for 6 years from equilibrium at its entomological inoculation rate (EIR) before a single mass net distribution, and clinical cases (all ages) were averaged over the 3 years after it, as in MINT. No nets or indoor residual spraying were in place before the distribution.

## Net distribution and use

At the distribution a fraction c of the population, drawn at random, received a new net:

$$
c = 0.6
$$

In malariasimulation every person holding a net sleeps under it, so c is net use on the night after the campaign. We used MINT's reference use of 60% (Churcher et al. 2024).

## Net retention

People lose their nets over time. The share of nets still held at time t (years) after the distribution follows the loss curve of the Malaria Atlas Project's net model, MITN (Tan et al. 2026; Bhatt et al. 2015):

$$
S(t) = \exp\left(\kappa - \frac{\kappa}{1 - (t / l)^{2}}\right), \quad 0 \le t < l; \qquad S(t) = 0, \quad t \ge l
$$

$$
l = h \left(\frac{\log 2}{\kappa + \log 2}\right)^{-1/2}
$$

where h is the half-life of retention (years), κ the shape parameter, and l the time at which all nets have been lost. This is malariasimulation's logistic retention (`logistic_half_life` = 365h days, `logistic_k` = κ), which draws each net's time of loss from S(t).

We used one curve for all of Africa and all net types:

$$
h = 1.78, \qquad \kappa = 18.6
$$

These are the medians, weighted by each country's mean LLIN crop over 2017–2024, of the country half-lives and shape parameters of the LLIN loss curves of MITN run 08 (44 countries; Tan et al. 2026). MITN gives PBO and dual-AI nets the LLIN curve. We took the medians of the parameters rather than averaging the countries' curves, because the average is not of MITN's form: Ethiopia's curve (half-life 0.12 years, 5% of the crop weight) adds a steep early drop to it, and a least-squares fit of S(t) to the average ran to κ → ∞. Under this curve 12% of nets are still held after 3 years, and the nets held over the 3 years have a mean age of 1.08 years.

## Net efficacy

malariasimulation describes a net by the probabilities that a mosquito attempting to feed on a person under it is killed (dn) or repelled (rn), each declining with the net's age a (days) at one rate set by γ_n, the mean lifetime of the net's insecticidal effect:

$$
dn(a) = dn_{0}\, e^{-a / \gamma_{n}}
$$

$$
rn(a) = \left(rn_{0} - rn_{m}\right) e^{-a / \gamma_{n}} + rn_{m}
$$

where dn_0 and rn_0 are the probabilities for a new net and rn_m is the probability that a net with no insecticidal effect repels a mosquito:

$$
rn_{m} = 0.24
$$

as in MINT (Churcher et al. 2024).

### New nets

We set dn_0 and rn_0 from m_0, the 72-hour mortality of mosquitoes in experimental huts with a new net of the type, background mortality included:

$$
\left(dn_{0},\ rn_{0}\right) = f(m_{0})
$$

where f is the mapping from hut mortality to killing and repelling of Churcher et al. (2024) and Sherrard-Smith et al. (2022), with the posterior medians of their fitted deterrence and feeding relationships (code: Mosq-Net-Efficacy, "Parameter determination median.R"). Following Churcher et al. (2024), the hut mortality passed to f includes background mortality: it is not corrected for mortality in untreated control huts.

m_0 came from our model of experimental hut trials (Supplementary methods, hut-trial model): for each posterior draw and bioassay mortality k, the 72-hour mortality with an unused net at a typical trial (site, trial and arm effects zero, unit exposure) under current trial practice, including background mortality:

$$
m_{0}(k) = \sum_{p} w_{p} \left(1 - \exp\left(-e^{\alpha} - e^{\nu_{p}}\, \Lambda^{t}(k, 0)\right)\right)
$$

where p runs over the products of net type t, w_p is product p's share of the type's nets, ν_p its log effectiveness, α the log background hazard and Λ^t(k, A) the hazard of net type t after A years of household use.

### Insecticidal decay

In the hut model each chemical on a net loses its hazard at its own rate, so a net's killing does not decline exponentially. We approximated it by one exponential per net type, bioassay mortality and posterior draw. The hut model gives the net's 72-hour hut mortality at age A (years), m(A), as m_0(k) above with Λ^t(k, A), and so its killing f(m(A)). Background mortality is a separate daily hazard in malariasimulation, not part of dn, so we fitted γ_n to the killing attributable to the net:

$$
dn_{\mathrm{net}}(A) = dn(A) - dn_{\mathrm{bg}}
$$

$$
dn_{\mathrm{bg}} = f_{dn}\left(1 - \exp\left(-e^{\alpha}\right)\right)
$$

where f_dn is the dn component of f and dn_bg the killing of a net with no insecticidal hazard. γ_n minimised the squared difference over the first 3 years, weighted by the share of nets still held:

$$
\hat{\gamma}_{n} = \underset{\gamma_{n}}{\arg\min} \sum_{A} w(A) \left(\left(dn_{0} - dn_{\mathrm{bg}}\right) e^{-365 A / \gamma_{n}} - dn_{\mathrm{net}}(A)\right)^{2}
$$

$$
w(A) \propto \delta(A)\, S(A), \qquad \sum_{A} w(A) = 1
$$

with A = 0, 0.01, ..., 3 years and δ(A) the trapezoid weights of that grid. In the simulations the whole of dn_0 then declines at rate 1/γ_n.

### Net types

We simulated each net type separately, with the same distribution and retention:
- **pyrethroid-only** nets;
- **pyrethroid-PBO** nets, at two strengths of PBO: the hut model's fraction of the pyrethroid hazard lost to resistance that PBO restores differs between West and Central Africa (φ) and East Africa (φ_E);
- **dual-AI** nets (pyrethroid-chlorfenapyr; Interceptor G2).

Each net type's m(A) is the average over its products, weighted by their shares among the nets of that type recorded in the Demographic and Health Surveys and Malaria Indicator Surveys of 2017–2022; products without hut trials take ν_p from its estimated distribution.

PBO nets take the East's curve in Eastern Africa and Southern Africa (UN M49 intermediate regions) and in Sudan, and the West and Central curve elsewhere (Western and Middle Africa, and the rest of Northern Africa).

## Simulation design and emulator

The simulations were run as a design over the inputs that vary, then emulated. Per setting, 40 simulations of the 6-year period before distribution ran at log EIRs from a scrambled one-dimensional Sobol sequence (EIR 0.4–250 infectious bites per person per year in seasonal settings, 0.3–130 in perennial ones, giving PfPR2–10 of about 3–70%). Each continued for 3 years without nets and with 12 nets, from the same state and random numbers. The 12 nets were placed by a scrambled two-dimensional Sobol sequence over hut mortality and the half-life of insecticidal decay, H = γ_n log 2 / 365:

$$
m_{0} \in [0,\ 0.95], \qquad \log H \in [\log 0.5,\ \log 25]
$$

with H in years. Draws outside these ranges were set to the nearest bound.

For each setting, the effect of nets was emulated as a tensor-product spline of log EIR, m_0 and log γ_n:

$$
\log \frac{C_{\mathrm{nets}}}{C_{0}} = s\left(\log \mathrm{EIR},\ m_{0},\ \log \gamma_{n}\right)
$$

where C_nets and C_0 are the clinical cases per person per year over the 3 years after distribution, with and without nets. Prevalence before distribution (annual mean PfPR2–10 in the preceding year) was emulated as a spline of log EIR, and inverted to place each setting at MINT's prevalence levels.

The effectiveness of a net type n at bioassay mortality k, relative to a pyrethroid-only net against susceptible mosquitoes, is then:

$$
e_{n}(k) = \frac{1 - C_{\mathrm{nets}} / C_{0}\ \big|_{m_{0}^{n}(k),\ \gamma_{n}^{n}(k)}}{1 - C_{\mathrm{nets}} / C_{0}\ \big|_{m_{0}^{\mathrm{pyr}}(1),\ \gamma_{n}^{\mathrm{pyr}}(1)}}
$$

for each posterior draw, averaged over the eight settings at each prevalence level.

## References

- Bhatt S, Weiss DJ, Mappin B, et al. Coverage and system efficiencies of insecticide-treated nets in Africa from 2000 to 2017. eLife 2015; 4: e09672.
- Churcher TS, Stopard IJ, Hamlet A, et al. The epidemiological benefit of pyrethroid–pyrrole insecticide treated nets against malaria: an individual-based malaria transmission dynamics modelling study. Lancet Glob Health 2024; 12: e1973–e1983.
- Sherrard-Smith E, Ngufor C, Sanou A, et al. Inferring the epidemiological benefit of indoor vector control interventions against malaria from mosquito data. Nat Commun 2022; 13: 3862.
- Tan E, van den Berg M, Saddler A, et al. Spatiotemporal analysis of insecticide-treated bednet coverage, age and type in Africa from 2006–2024. Nat Commun 2026. doi:10.1038/s41467-026-78456-2.
