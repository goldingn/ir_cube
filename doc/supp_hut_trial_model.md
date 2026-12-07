# Supplementary methods: hazard model of net killing, blood feeding and entry in hut trials (draft text)

Draft text for `doc/supp.qmd`, for the section on the relationship between bioassay mortality and the effects of nets in experimental hut trials.

## Joint model of hut trials and bioassays

We model the outcomes of experimental hut trials and the bioassays of the local mosquitoes jointly, in a hazard framework. We call this the hazard model. For each hut arm we use three outcomes: the numbers of mosquitoes dead 24 and 72 hours after collection (killing), the number blood-fed (feeding), and the number collected (entry). For each of these, a mosquito escapes the event (death, failure to feed, or being deterred from entering) only if it escapes two independent hazards: a baseline hazard, present under an untreated net, and the hazard of the insecticides on the net, to which mosquitoes in different arms are exposed to different degrees. The insecticide hazard of a net is built from the hazards of its insecticides, and the pyrethroid hazard is reduced by resistance, measured by the bioassay mortality of the local mosquitoes, which the model estimates from the bioassays.

Throughout, $\lambda$ denotes a component of a hazard, at any level of aggregation: the hazard of an insecticide, of the insecticide on a net, or a baseline hazard ($\lambda^0$). $H$ denotes the overall insecticide hazard of a net for one outcome, the sum of its components. A mosquito in arm $a$ escapes a baseline hazard $\lambda^0$ with probability $\exp(-\lambda^0)$. $E_a$ is its exposure to the net. For killing, exposure multiplies the insecticide hazard, and the mosquito escapes the insecticides with probability $\exp(-E_a H_{\mathrm{kill},\, a})$. For feeding and entry, exposure multiplies each insecticide's hazard inside a power (Blood feeding and Entry, below).

The model is described in that order: the sampling distributions of the data; the exposure and the hazards of each outcome; the hazards of each type of net; the hazards of the insecticides and the effect of resistance; and the model of bioassay mortality.

### Notation

Each hut arm $a$ belongs to trial $j = j(a)$, a set of arms tested together at one site $s = s(j)$ and time, and has net type $t(a)$: untreated, pyrethroid-only, pyrethroid-PBO, or pyrethroid-chlorfenapyr, hereafter dual-AI. Treated nets are product $p(a)$, carry pyrethroid $i(a)$ and had been used in households for $A_a$ years ($A_a = 0$ for unused nets). Each trial used West African or East African huts, design $h(j)$; the three trials in Ifakara huts were classed as East African, because all three were at one site (Lupiro, Tanzania), where an Ifakara-hut effect could not be separated from the site effect. Each site is in region $g$: West and Central Africa (Benin, Burkina Faso, Cameroon, Côte d'Ivoire, Nigeria, Togo) or East Africa (Ethiopia, Tanzania, Uganda). Thirteen unpublished trials compiled by Churcher et al. (2024) have no recorded location; two of them used East African huts (their appendix, Fig. S7B) and are placed in East Africa, the others in West and Central Africa. Each trial has a dominant vector species $v(j)$: the *An. funestus* group, or otherwise the *An. gambiae* complex, to which trials with mixed or unrecorded species are assigned. Trials conducted before 2015 have $e_j = 1$, later trials $e_j = 0$. The outcomes are indexed by $\omega$: killing, feeding or entry.

### Sampling distributions

#### Deaths

For hut arm $a$, $N_a$ mosquitoes were collected, and $D^{(24)}_a$ and $D^{(72)}_a$ of them were dead 24 and 72 hours later. Each mosquito has one of three outcomes: dead by 24 hours, dead between 24 and 72 hours, or alive at 72 hours. The counts of these outcomes were modelled as Dirichlet-multinomial, the overdispersed form of the multinomial, which accounts for the clustering of mosquitoes within huts and nights:

$$
\left(D^{(24)}_{a},\ D^{(72)}_{a} - D^{(24)}_{a},\ N_{a} - D^{(72)}_{a}\right) \sim \mathrm{DirMult}\left(N_{a};\ \kappa f_{a} m_{a},\ \kappa (1 - f_{a}) m_{a},\ \kappa (1 - m_{a})\right)
$$

Here $m_a$ is the probability of death by 72 hours, $f_a$ the share of these deaths that occurred within 24 hours, and $\kappa > 0$ a concentration common to all arms; the intra-class correlation of the 72-hour deaths is $\rho_h = 1 / (1 + \kappa)$. Each mosquito enters the likelihood once.

In practice the distribution was evaluated as its exact factorisation into two beta-binomials, the 72-hour deaths and, conditional on these, the number dead by 24 hours:

$$
D^{(72)}_{a} \sim \mathrm{BetaBin}\left(N_{a},\ m_{a},\ \rho_{h}\right), \qquad D^{(24)}_{a} \mid D^{(72)}_{a} \sim \mathrm{BetaBin}\left(D^{(72)}_{a},\ f_{a},\ \frac{1}{1 + \kappa m_{a}}\right)
$$

This form also covers arms that report only one timepoint, whose counts merge two of the outcomes: they entered as the corresponding margin, $D^{(72)}_a \sim \mathrm{BetaBin}(N_a,\ m_a,\ \rho_h)$ or $D^{(24)}_a \sim \mathrm{BetaBin}(N_a,\ f_a m_a,\ \rho_h)$.

#### Blood feeding

$Y^{f}_a$ of the $N^{f}_a$ mosquitoes assessed in arm $a$ were blood-fed (alive or dead). The counts were modelled as beta-binomial, with probability of feeding $\pi_a$ and intra-class correlation $\rho_{f, h}$ for hut design $h$:

$$
Y^{f}_{a} \sim \mathrm{BetaBin}\left(N^{f}_{a},\ \pi_{a},\ \rho_{f,\, h(j)}\right)
$$

#### Entry

$Y^{e}_a$ mosquitoes were collected in arm $a$ over $w_a$ hut-nights. The counts were modelled as negative binomial, with expected number $\mu^{e}_a$ and overdispersion $\varphi_e$:

$$
Y^{e}_{a} \sim \mathrm{NegBin}\left(\mu^{e}_{a},\ \varphi_{e}\right)
$$

#### Bioassays

For bioassay $o$, $X_o$ of $N_o$ mosquitoes survived exposure to pyrethroid $i(o)$. Survivors were modelled as beta-binomial, with survival probability $q_o$ (defined under Bioassay mortality, below) and intra-class correlation $\rho_{i(o)}$, fixed for each insecticide at its estimate from the analysis of replicate bioassays:

$$
X_{o} \sim \mathrm{BetaBin}\left(N_{o},\ q_{o},\ \rho_{i(o)}\right)
$$

### Exposure and outcome hazards

#### Exposure

The exposure $E_a$ of the mosquitoes in a treated arm to its net multiplies the insecticide hazard of killing, and each insecticide's hazard inside the powers of feeding and entry. It represents variation in the contact of mosquitoes with the net, for example from vector species and behaviour, hut design or sleepers:

$$
E_{a} = \exp\left(\mu_{x}\, e_{j} + r^{x}_{s} + \varepsilon^{x}_{j}\right)
$$

where $\mu_x$ is the difference in trials conducted before 2015, $r^x_s$ is the effect of site $s$, shared by all trials at that site, and $\varepsilon^x_j$ the effect of trial $j$. Untreated nets have no insecticide hazard ($H = 0$).

#### Death

Mosquitoes die from background causes or from the insecticides, independently, so the probability of surviving to 72 hours is

$$
1 - m_{a} = \exp\left(-\lambda^{0}_{\mathrm{kill},\, j}\right) \exp\left(-E_{a} H_{\mathrm{kill},\, a}\right)
$$

$\lambda^{0}_{\mathrm{kill},\, j}$ is the background hazard of death over the 72 hours, from handling, natural causes and conditions in the hut:

$$
\lambda^{0}_{\mathrm{kill},\, j} = \exp\left(\alpha + r^{0}_{s} + \varepsilon^{0}_{j}\right)
$$

where $\alpha$ is its log at a typical site and trial, $r^0_s$ the effect of site $s$ and $\varepsilon^0_j$ the effect of trial $j$. $H_{\mathrm{kill},\, a}$ is the hazard of death from the insecticides on the net, the sum of its pyrethroid and chlorfenapyr components (defined under Net hazards, below):

$$
H_{\mathrm{kill},\, a} = \lambda^{\mathrm{pyr}}_{\mathrm{kill},\, a} + \lambda^{\mathrm{chl}}_{a}
$$

Mosquitoes are exposed to the net during the night in the hut, and are then held away from the net for up to 72 hours. Of the deaths by 72 hours, from any cause, a share $f_a$ occurred within 24 hours. The share depends on the net type, changes with years of use, and varies between trials:

$$
\mathrm{logit}\, f_{a} = \beta^{24}_{t(a)} + \gamma^{24}_{t(a)} A_{a} + \mu_{24}\, e_{j} + \varepsilon^{24}_{j}
$$

where $\beta^{24}_t$ is the logit share for an unused net of type $t$ (untreated included), $\gamma^{24}_t$ the change per year of household use for treated type $t$, $\varepsilon^{24}_j$ the effect of trial $j$, shared by all arms of the trial, and $\mu_{24}$ the difference in trials conducted before 2015. Hut trials before 2015 killed more mosquitoes, and a larger share of them within 24 hours, than later trials at the same bioassay mortality, in both West and East African hut designs; $\mu_{24}$ and $\mu_x$ allow for this difference in trial practice. Predictions are for current trials ($e = 0$).

#### Blood feeding

A mosquito fails to feed because of the hut and the untreated net, or because of the insecticides, independently, so the probability of feeding is

$$
\pi_{a} = \exp\left(-\lambda^{0}_{\mathrm{feed},\, j}\right) \exp\left(-H_{\mathrm{feed},\, a}\right)
$$

$\lambda^{0}_{\mathrm{feed},\, j}$ is the baseline hazard of failing to feed under an untreated net. It varies by hut design and has its own site and trial effects, as the background hazard of death does:

$$
\lambda^{0}_{\mathrm{feed},\, j} = \exp\left(\alpha_{f,\, h(j)} + r^{f}_{s} + \varepsilon^{f}_{j}\right)
$$

$H_{\mathrm{feed},\, a}$ is the hazard of failing to feed caused by the insecticides on the net:

$$
H_{\mathrm{feed},\, a} = \theta_{f} \left(E_{a}\, \lambda^{\mathrm{pyr}}_{\mathrm{feed},\, a}\right)^{\zeta_{f}} + \theta_{fc} \left(E_{a}\, \lambda^{\mathrm{chl}}_{a}\right)^{\zeta_{fc}}
$$

Each insecticide's dose, exposure times hazard, is scaled to feeding by $\theta_f$ for the pyrethroid and $\theta_{fc}$ for chlorfenapyr, through its own power, $\zeta_f$ and $\zeta_{fc}$, so that the log hazard of failing to feed is linear in the log dose. With $\zeta < 1$, small doses, from low exposure, resistant populations or aged nets, inhibit feeding relatively more than they kill. The two insecticides have their own powers because they act differently: pyrethroids act fast and irritate, chlorfenapyr acts slowly and does not repel.

#### Entry

A mosquito that would enter a hut with an untreated net is not deterred by the insecticides with probability

$$
p^{\mathrm{enter}}_{a} = \exp\left(-H_{\mathrm{enter},\, a}\right)
$$

where $H_{\mathrm{enter},\, a}$ is the hazard of deterrence by the insecticides on the net, each insecticide's dose scaled to deterrence by $\theta_d$ or $\theta_{dc}$ through its own power, $\zeta_d$ or $\zeta_{dc}$, as for feeding:

$$
H_{\mathrm{enter},\, a} = \theta_{d} \left(E_{a}\, \lambda^{\mathrm{pyr}}_{\mathrm{enter},\, a}\right)^{\zeta_{d}} + \theta_{dc} \left(E_{a}\, \lambda^{\mathrm{chl}}_{a}\right)^{\zeta_{dc}}
$$

The expected number collected is the number that would enter a hut with an untreated net, times this probability:

$$
\mu^{e}_{a} = w_{a}\, \mu^{0}_{a}\, p^{\mathrm{enter}}_{a}
$$

where $\mu^{0}_a$ is the expected number of mosquitoes that enter a hut with an untreated net per hut-night. It reflects mosquito density, which differs between sites, trials and experiments $b$ within a trial (rounds or seasons):

$$
\mu^{0}_{a} = \exp\left(\mu_{c} + r^{c}_{s} + \varepsilon^{c}_{j} + z_{b(a)}\right)
$$

The number of mosquitoes that attempted to enter is not observed, so there is no baseline hazard of deterrence.

### Net hazards

For arm $a$, with product $p = p(a)$, years of household use $A = A_a$, bioassay mortality $k = k_{j\, i(a)}$, region $g$ of its site and dominant species $v = v(j)$, the pyrethroid component of the net's hazard for outcome $\omega$ is

$$
\lambda^{\mathrm{pyr}}_{\omega,\, a} = \lambda^{\mathrm{pyr}}\, e^{\nu_{p}} \times
\begin{cases}
R_{\omega, g, v}(k)\, 2^{-A / T_{\mathrm{pyr}}} & \text{pyrethroid-only} \\
R_{\omega, g, v}(k)\, 2^{-A / T_{\mathrm{pyr}}} & \text{dual-AI} \\
\ell_{B}\, R_{\omega, g, v}(k)\, 2^{-A / T_{\mathrm{pyr}}} + \phi_{g} \left(1 - R_{\omega, g, v}(k)\right) 2^{-A / T_{\mathrm{PBO}}} & \text{PBO}
\end{cases}
$$

and its chlorfenapyr component is

$$
\lambda^{\mathrm{chl}}_{a} = \lambda^{\mathrm{chl}}\, e^{\nu_{p}}\, 2^{-A / T_{\mathrm{chl}}} \quad \text{for dual-AI nets, } 0 \text{ otherwise}
$$

where $\lambda^{\mathrm{pyr}}$ and $\lambda^{\mathrm{chl}}$, without subscripts, are the hazards of the insecticides on an unused net against fully susceptible mosquitoes and $R_{\omega, g, v}(k)$ the fraction of the pyrethroid hazard left by resistance (Insecticide hazards, below).

The pyrethroid hazard halves every $T_{\mathrm{pyr}}$ years of use, and chlorfenapyr's every $T_{\mathrm{chl}}$ years. Each half-life describes the decline of that chemical's effect in huts, including any decline common to all chemicals, such as from physical damage to the net, soiling or reduced contact with it. The hut data cannot separate a common decline from the loss of each chemical; doing so would require measurements of the chemical degradation of aged nets.

PBO is not an insecticide: it inhibits the enzymes that detoxify pyrethroids, and so partially undoes resistance. On PBO nets it restores a fraction $\phi_g$ of the pyrethroid hazard lost to resistance, $1 - R_{\omega, g, v}(k)$, and its effect halves every $T_{\mathrm{PBO}}$ years. For an unused PBO net with $\ell_B = 1$, the factor that multiplies $\lambda^{\mathrm{pyr}}\, e^{\nu_p}$ is $(1 - \phi_g)\, R_{\omega, g, v}(k) + \phi_g$: PBO moves the pyrethroid hazard a fraction $\phi_g$ of the way from that against the local population to that against a fully susceptible one. PBO counters metabolic resistance but not target-site resistance, so its share may differ between the regions. The share in West and Central Africa is $\phi$, and the East's deviates from it on the logit scale, with a prior centred on no difference:

$$
\phi_{\mathrm{WC}} = \phi, \qquad \mathrm{logit}\, \phi_{\mathrm{E}} = \mathrm{logit}\, \phi + \delta_{\mathrm{E}}
$$

The pyrethroid on PBO nets is applied at higher concentrations than on pyrethroid-only nets, so its hazard is scaled by a factor $\ell_B > 0$. The pyrethroid on dual-AI nets has the hazard of the pyrethroid on pyrethroid-only nets: products differ in both directions (Interceptor G2 carries half the alpha-cypermethrin of Interceptor, PermaNet Dual more deltamethrin than PermaNet 2.0), and the hut data cannot estimate a separate level.

$\nu_p$ is the log effectiveness of product $p$ relative to its net type, a property of the net that applies to all of its chemicals. Predictions for a net type average its products' predicted probabilities, weighted by their shares among nets of that type in the Demographic and Health Surveys and Malaria Indicator Surveys of 2017–2022; products not in the hut data take $\nu$ from its distribution.

As a net ages, its insecticide hazard components decline towards zero and the outcomes approach those under an untreated net.

### Insecticide hazards

#### Chemistry

Against fully susceptible mosquitoes, the pyrethroid on an unused pyrethroid-only net has hazard $\lambda^{\mathrm{pyr}}$, and the chlorfenapyr on an unused dual-AI net has hazard $\lambda^{\mathrm{chl}}$. These are hazards of death; feeding and entry use them through their scalings $\theta$.

#### Resistance

Resistance leaves a fraction $R_{\omega, g, v}(k)$ of the pyrethroid hazard against mosquitoes whose bioassay mortality to the pyrethroid is $k$, for outcome $\omega$ in region $g$ with dominant species $v$:

$$
R_{\omega, g, v}(k) = \exp\left(\psi_{\omega, g, v}\, \Delta(k)\right)
$$

$\Delta(k)$ is the change in the log pyrethroid hazard caused by resistance. It is non-decreasing in $k$, with $\Delta(1) = 0$, so $R_{\omega, g, v}$ rises from near 0 to 1 as $k$ goes from 0 to 1. $\Delta$ is a monotone cubic spline. The log pyrethroid hazard for killing in West and Central Africa, $\log \lambda^{\mathrm{pyr}} + \Delta(k)$, is a sum of 12 cubic B-spline basis functions $\mathcal{B}_l(k)$ on $[0, 1]$, with clamped knots and 8 equally spaced interior knots, whose coefficients $\eta_l$ do not decrease:

$$
\log \lambda^{\mathrm{pyr}} + \Delta(k) = \sum_{l=1}^{12} \mathcal{B}_{l}(k)\, \eta_{l}, \qquad \eta_{l} = \eta_{l-1} + \tau\, \delta_{l}, \qquad \delta_{l} \ge 0
$$

The basis functions sum to 1 and only the last is non-zero at $k = 1$, so $\lambda^{\mathrm{pyr}} = e^{\eta_{12}}$ and $\Delta(k) = \sum_{l} \mathcal{B}_l(k) (\eta_l - \eta_{12})$. The increments $\tau \delta_l$ have half-normal priors with a common scale $\tau$, which shrinks the curve towards a flat one (a penalised spline). $\psi_{\omega, g, v} > 0$ scales the effect of resistance on outcome $\omega$ in region $g$ for dominant species $v$: with $\psi > 1$ resistance removes more of the pyrethroid's effect, and with $\psi < 1$ less. Its logarithm is the sum of effects of the outcome, the region and the species:

$$
\log \psi_{\omega, g, v} = \chi_{\omega} + \chi_{g} + \chi_{v}
$$

with killing, West and Central Africa and the *An. gambiae* complex as the references ($\chi_{\mathrm{kill}} = \chi_{\mathrm{WC}} = \chi_{\mathrm{gambiae}} = 0$), so that $\psi = 1$ for killing of *An. gambiae* complex mosquitoes in West and Central Africa.

At $k = 1$, $R_{\omega, g, v} = 1$ for every outcome, region and species: fully susceptible mosquitoes respond in the same way everywhere. The scalings allow for differences between the regions in the resistance mechanisms that dominate (target-site (kdr) resistance in the West and Central African trial sites, more metabolic resistance elsewhere), which need not reduce killing, feeding and entry equally, and for the *An. funestus* group, whose resistance is mainly metabolic. The bioassays measure *An. gambiae* complex mosquitoes almost everywhere, so $\chi_{\mathrm{funestus}}$ also absorbs any difference between the bioassay mortality of the *An. gambiae* complex and the resistance of an *An. funestus* population. Churcher et al. (2024) use one relationship for every region and species, so these scalings depart from their model.

### Bioassay mortality

The bioassay mortality $k_{ji}$ of the population of trial $j$ to pyrethroid $i$ is a property of the population, distinct from the result of any single bioassay. The latent logit bioassay survival of the mosquitoes at site $s$ in year $y$ exposed to pyrethroid $i$ is:

$$
u_{si}(y) = \mu_{r(s)} + \xi_{i} + \left(\beta_{r(s)} + b_{s}\right) \frac{y - 2015}{10} + a_{s}
$$

where $\mu_r$ is the level in 2015 in region $r$ of the site, $\xi_i$ the deviation of pyrethroid $i$ ($\xi_i = 0$ for deltamethrin), $\beta_r$ the change per decade in region $r$, and $a_s$ and $b_s$ the deviations of the level and change at site $s$. The regions are West of Ghana (Côte d'Ivoire, Burkina Faso), East of Ghana (Benin, Nigeria, Togo), Cameroon, East Africa (Tanzania, Uganda) and Ethiopia. The regional levels and trends stand in for differences in vector species and resistance mechanisms between areas, both of which are too sparsely recorded in the data to model directly. The latent logit bioassay survival of the population of trial $j$, at site $s(j)$ in year $y_j$, and the corresponding bioassay mortality, are:

$$
u_{ji} = u_{s(j)\, i}(y_{j}) + c_{j}, \qquad k_{ji} = 1 - \mathrm{logit}^{-1}\left(u_{ji}\right)
$$

where $c_j$ is the deviation of the population of trial $j$, common to all pyrethroids. Trials at the same site and time whose bioassays come from the same tests share one population, and so one $c_j$ and one $k_{ji}$ for each pyrethroid; each bioassay enters the likelihood once. Differences between pyrethroids are the same in every trial. A population without its own bioassays takes its bioassay mortality from its site, informed by the nearby bioassays, and $c_j$ from its distribution. The single Ethiopian site has $a_s = b_s = 0$; trials without a known location take the mean of the regional levels and changes, with $b_s = 0$.

Bioassays reported with the hut trials measure the population of trial $j(o)$:

$$
\mathrm{logit}\, q_{o} = u_{j(o)\, i(o)}
$$

Bioassays from the IR cube data within 25 km of a hut site, in a year $y_o$ within 3 years of a trial there, measure the mosquitoes around the site rather than the trial population. Each goes to its nearest hut site; where several sites are equally near, to the group $G(o)$ of those sites. Their logit mean is the group's latent survival in that year, the mean of its sites' trajectories, plus an effect $d_l$ of their location $l(o)$, a cell of the IR cube grid, which adds extra variation to these bioassays only:

$$
\mathrm{logit}\, q_{o} = \frac{1}{|G(o)|} \sum_{s \in G(o)} u_{s\, i(o)}(y_{o}) + d_{l(o)}, \qquad d_{l} \sim \mathrm{N}\left(0, \sigma_{d}^{2}\right)
$$

Trial bioassays were excluded where the tested mosquitoes had been selected by another exposure, such as survivors of the hut trial. This removed 2 tests at one site (Mosha et al. 2008, Mabogini).

### Random effects

$$
c_{j} \sim \mathrm{N}(0, \sigma_{c}^{2}), \qquad a_{s} \sim \mathrm{N}(0, \sigma_{a}^{2}), \qquad b_{s} \sim \mathrm{N}(0, \sigma_{g}^{2}) 
$$

$$
r^{0}_{s} \sim \mathrm{N}(0, \sigma_{0}^{2}), \qquad \varepsilon^{0}_{j} \sim \mathrm{N}(0, \sigma_{\varepsilon 0}^{2}), \qquad r^{x}_{s} \sim \mathrm{N}(0, \sigma_{x}^{2}), \qquad \varepsilon^{x}_{j} \sim \mathrm{N}(0, \sigma_{\varepsilon x}^{2}), \qquad \varepsilon^{24}_{j} \sim \mathrm{N}(0, \sigma_{\varepsilon 24}^{2}), \qquad \nu_{p} \sim \mathrm{N}(0, \sigma_{\nu}^{2})
$$

$$
r^{f}_{s} \sim \mathrm{N}(0, \sigma_{f0}^{2}), \qquad \varepsilon^{f}_{j} \sim \mathrm{N}(0, \sigma_{\varepsilon f}^{2}), \qquad r^{c}_{s} \sim \mathrm{N}(0, \sigma_{cs}^{2}), \qquad \varepsilon^{c}_{j} \sim \mathrm{N}(0, \sigma_{ct}^{2}), \qquad z_{b} \sim \mathrm{N}(0, \sigma_{cb}^{2})
$$

### Priors

| Parameter | Prior | Basis |
|---|---|---|
| $\alpha$ | $\mathrm{N}(-2.8, 1.5^2)$ | median 72-hour background mortality 6%; 95% prior interval 0.3–68% |
| $\beta^{24}_t$ | $\mathrm{N}(1.5, 1)$, each net type | median share of 72-hour deaths within 24 hours 82%; 95% prior interval 39–97% |
| $\gamma^{24}_t$ | $\mathrm{N}(0, 1)$, each treated net type | change in the logit share per year of use |
| $\eta_1$ | $\mathrm{N}(-2.30, 1.5^2)$ | log pyrethroid hazard at $k = 0$, centred on a hazard of 0.10, which alone kills 10% of mosquitoes; 95% prior interval of the hazard 0.005–1.9 |
| $\delta_l$, $l = 2, \dots, 12$ | $\mathrm{N}^{+}(0, 1)$ | standardised increments of the spline coefficients, so the curve does not decrease |
| $\tau$ | $\mathrm{N}^{+}(0, 1)$ | scale of the increments; shrinks the curve towards a flat one. $\lambda^{\mathrm{pyr}} = e^{\eta_{12}}$ has no prior of its own |
| $\chi_{\mathrm{feed}}$, $\chi_{\mathrm{enter}}$, $\chi_{\mathrm{E}}$, $\chi_{\mathrm{funestus}}$ | $\mathrm{N}(0, 0.5^2)$ | effects on $\log \psi$, centred on the effect of resistance on killing of the *An. gambiae* complex in West and Central Africa; each alone gives $\psi$ a 95% prior interval of 0.38–2.7 |
| $\lambda^{\mathrm{chl}}$ | $\mathrm{N}^{+}(0, 1.5^2)$ | 95% prior upper bound 2.9, a hazard that alone kills 95% of mosquitoes |
| $\phi$ | $\mathrm{U}(0, 1)$ | a share of the hazard lost to resistance |
| $\delta_{\mathrm{E}}$ | $\mathrm{N}(0, 0.5^2)$ | the East's deviation in the logit PBO share; centred on no difference |
| $\ell_B$ | $\mathrm{LogNormal}(0, 0.5^2)$ | centred on the pyrethroid level of pyrethroid-only nets; 95% prior interval 0.38–2.7 times |
| $T_{\mathrm{pyr}}$, $T_{\mathrm{PBO}}$, $T_{\mathrm{chl}}$ | $\mathrm{LogNormal}(\log 3, 1.5^2)$ | median 3 years, the life WHO expects of a net's insecticide; wide on the log scale, 95% prior interval 0.16–57 years |
| $\mu_r$ | $\mathrm{N}(0, 2^2)$, each region | 95% prior interval of bioassay survival 2–98% |
| $\xi_i$, $i \ne$ deltamethrin | $\mathrm{N}(0, 1)$ | differences between pyrethroids on the logit scale |
| $\beta_r$ | $\mathrm{N}(0, 2^2)$, each region | change in logit bioassay survival per decade |
| $\sigma_c$, $\sigma_a$, $\sigma_d$, $\sigma_0$, $\sigma_{\varepsilon 0}$, $\sigma_x$, $\sigma_{\varepsilon x}$, $\sigma_{\varepsilon 24}$ | $\mathrm{N}^{+}(0, 1)$ | standard deviations on the logit or log scale |
| $\sigma_g$ | $\mathrm{N}^{+}(0, 2^2)$ | standard deviation of the sites' changes in logit bioassay survival per decade |
| $\mu_x$, $\mu_{24}$ | $\mathrm{N}(0, 1)$ | difference of trials before 2015 in log exposure and logit share |
| $\sigma_\nu$ | $\mathrm{N}^{+}(0, 0.5^2)$ | standard deviation of the products' log effectiveness |
| $\rho_h$ | $\mathrm{logit}\, \rho \sim \mathrm{N}(\mathrm{logit}\, 0.15, 1)$ | the prior of the mean intra-class correlation in the model of replicate bioassays |
| $\rho_{f,h}$ | $\mathrm{logit}\, \rho \sim \mathrm{N}(\mathrm{logit}\, 0.15, 1)$, each hut design | as $\rho_h$ |
| $\alpha_{f,h}$ | $\mathrm{N}(\log 0.7, 1)$, each hut design | log baseline hazard of failing to feed under an untreated net; median hazard 0.7, i.e. 50% fed; 95% prior interval 1–91% fed |
| $\theta_f$, $\theta_{fc}$, $\theta_d$, $\theta_{dc}$ | $\mathrm{LogNormal}(0, 1)$ | scaling of the insecticide hazards to feeding and entry; median 1 (the scale of killing) |
| $\zeta_f$, $\zeta_{fc}$, $\zeta_d$, $\zeta_{dc}$ | $\mathrm{LogNormal}(0, 0.5^2)$ | powers of the insecticide doses on feeding and entry; median 1 (proportional) |
| $\mu_c$ | $\mathrm{N}(1.5, 2^2)$ | log mosquitoes per hut-night with an untreated net |
| $\sigma_{f0}$, $\sigma_{\varepsilon f}$ | $\mathrm{N}^{+}(0, 1)$ | standard deviations on the log hazard scale |
| $\sigma_{cs}$, $\sigma_{ct}$, $\sigma_{cb}$ | $\mathrm{N}^{+}(0, 2^2)$ | standard deviations of log mosquito density |
| $\varphi_e^{-1/2}$ | $\mathrm{N}^{+}(0, 1)$ | inverse square root of the negative binomial overdispersion |

$\mathrm{N}^{+}$ denotes a normal distribution truncated at zero.

### Fitting

The model was fitted in greta 0.6 (Golding 2019), with TensorFlow, by Hamiltonian Monte Carlo with greta's `hmc()`. The number of leapfrog steps was drawn uniformly from 30 to 60, and the step size and diagonal mass matrix were tuned during warm-up. We ran 4 chains of 1000 warm-up iterations and 2000 draws each. Warm-up started a few parameters near their posterior means ($\alpha$, $\mathrm{logit}\, \rho_h$, $\mathrm{logit}\, \rho_{f,h}$, $\tau$, $\varphi_e^{-1/2}$, $\zeta_d$ and $\zeta_{dc}$), each chain at its own small perturbation of them. The rest started at greta's default, near zero on the unconstrained scale. The sampler works with reparameterisations that leave the model unchanged. Each pair of site and trial standard deviations is sampled as their total variance and the site's share of it, with the same prior. At sites with a single trial, the two effects are rotated so that one coordinate carries their sum, the only part the data identify. The spline coefficients are sampled through their fourth coefficient. Convergence was judged by the rank-normalised $\hat{R}$ and bulk effective sample size of every parameter (Vehtari et al. 2021).

### Model checks

We checked the fitted model against the hut data with posterior predictive checks at the level of a new trial: for each of 2000 posterior draws, new site, trial and experiment effects were drawn from their fitted distributions, and every count of every arm simulated. The same statistics were computed from the observed data and from each replicate dataset, on the hazard scale of the model:

- arm: each arm's killing hazard, minus the log of the share surviving to 72 hours (24 hours where only that was reported), its hazard of failing to feed, its log number of mosquitoes entering per hut-night, and its log feeding success, the number of mosquitoes that fed and survived per hut-night;
- against control: each treated arm's statistic minus that of its experiment's untreated arm;
- between nets: for two treated arms of different types in the same trial and of the same net age, the log ratio of their insecticide hazards (each the arm's hazard minus its control's, floored at 0.02); exposure multiplies both and cancels;
- aged against new: the same log ratio, for an aged arm over an unused arm of the same product in the same trial.

Statistics from one site share its effects, so each test averages them within sites and takes one probability integral transform (PIT) per site, uniform if the model is right. The error model was checked separately, with each count against its leave-one-out predictive distribution: by Pareto-smoothed importance sampling (Vehtari et al. 2017) where the Pareto shape is at most 0.7, and otherwise by integrated leave-one-out, in which the count's trial and experiment effects are redrawn and weighted by the likelihood of the site's other counts.

Each family of PITs was tested for uniformity (Kolmogorov–Smirnov), for each outcome, overall and within every grouping of the arms: net type or pair, region, hut design, era, dominant species, data source, pyrethroid, net age, timepoints reported and bioassay mortality in thirds. The tests overlap and the PITs of one dataset are not independent, so the thresholds came from 500 datasets simulated from the model. Each test has its own 5% threshold, the 5% quantile of its p-values over these datasets. A primary set of 51 tests covers each part of the model: error model, baseline, exposure and net structure. For these, the 5% quantile of the smallest p-value over the set holds the familywise error rate at 5%. No primary test falls below the familywise threshold. At the 0.05 level, 1 of the 51 primary tests falls below its own 5% threshold. Each calibrated threshold is crossed with probability 0.05 under the model, so 2.55 (51 × 0.05) are expected by chance. For the 355 exploratory tests the numbers are 8 observed and 17.75 expected (355 × 0.05).

### Probabilities that a net kills, repels or allows feeding

malariasimulation represents a net by the probabilities that a mosquito attempting to feed on a person under a new net is killed ($d_{n0}$), repelled ($r_{n0}$), meaning it leaves and tries again elsewhere, or feeds successfully ($s_{n0}$), relative to a person without a net (Griffin et al. 2010; Churcher et al. 2024). Churcher et al. (2024; appendix 1, eqs S18–S22), following Churcher et al. (2016), derived these from hut mortality, through relationships between mortality, feeding and deterrence in hut trials. We depart from this chain: our hazard model estimates feeding and deterrence directly, so we compute them from its hazards for East African huts at a typical site. These huts' exit traps record the outcome of a single entry, which is what malariasimulation's per-attempt probabilities describe.

For a new net of type $t$, with one of its products, at a typical site (exposure $E = 1$, $A = 0$), the overall insecticide hazards give three probabilities for a mosquito coming to the hut, as in the outcome hazards above. The probability that the insecticides do not deter it from entering:

$$
p^{\text{enter}}_{t} = \exp\left(-H_{\mathrm{enter},\, t}\right)
$$

that they do not kill it:

$$
p^{\text{survive-insecticide}}_{t} = \exp\left(-H_{\mathrm{kill},\, t}\right)
$$

and that they do not stop it feeding:

$$
p^{\text{feed-insecticide}}_{t} = \exp\left(-H_{\mathrm{feed},\, t}\right)
$$

where $H_{\omega,\, t}$ is the overall insecticide hazard of that net for outcome $\omega$ (zero for an untreated net), with the resistance scalings of the setting's region and of the *An. gambiae* complex, and its exposure is $E = 1$. These cover the insecticides only. Separately, under an untreated net a mosquito succeeds, meaning it feeds and survives the background causes of death and the hut and net themselves, with probability

$$
p^{\text{succeed-untreated-net}} = \exp\left(-\lambda^{0}_{\mathrm{feed}}\right) \exp\left(-\lambda^{0}_{\mathrm{kill}}\right)
$$

where $\lambda^0_{\mathrm{feed}}$ and $\lambda^0_{\mathrm{kill}}$ are the baseline hazards of failing to feed and of background death in East African huts at a typical site. Under a net of type $t$ it succeeds with probability

$$
p^{\text{succeed-itn}}_{t} = p^{\text{enter}}_{t}\; p^{\text{survive-insecticide}}_{t}\; p^{\text{feed-insecticide}}_{t}\; p^{\text{succeed-untreated-net}}
$$

and in a hut without a net with probability $p^{\text{succeed-no-net}} = 0.699$, as in Churcher et al. (2024) (Lines et al. 1987; Curtis et al. 1996; Mathenge et al. 2001), from historical hut trials; our data have no East African hut without a net. Then:

$$
s_{n0} = \frac{p^{\text{succeed-itn}}_{t}}{p^{\text{succeed-no-net}}}, \qquad d_{n0} = p^{\text{enter}}_{t} \left(1 - p^{\text{survive-insecticide}}_{t}\right), \qquad r_{n0} = 1 - s_{n0} - d_{n0}
$$

A net type's $d_{n0}$, $r_{n0}$ and $s_{n0}$ are the averages of those of its products, weighted by their shares in the surveys (Net hazards). This departs from Churcher et al. (2024), whose tool MINT treats all products of a type alike (appendix 6).

Here $d_{n0}$ counts deaths by 72 hours for every net type. Churcher et al. (2024) used mortality at 24 hours for pyrethroid-only and PBO nets, and at 72 hours for pyrethroid-pyrrole nets.

Churcher et al. (2024) divide the blocked attempts, $1 - s_{n0}$, between killed and repelled in proportion to all the mosquitoes that died in the hut, from any cause, and those that left alive without feeding. That counts background deaths, which also occur without a net, as killing by the net: an untreated net gets $d_{n0} = 0.07$, although malariasimulation's nets lose all their killing as the insecticide decays. An untreated net would therefore begin with a killing effect and lose it as it aged. We count as killed only mosquitoes killed by the insecticides. Background deaths and failures to feed are part of the no-net reference. An untreated net therefore only repels. Its repelling is the end point of the hazard model's repelling as a net's insecticides decay. The repelling the simulations' nets decay to, $r_{nm}$, is described in Supplementary methods, transmission simulations, "Insecticidal decay". Deterrence is measured against an untreated net, because entry without a net was not observed.
