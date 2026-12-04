# Supplementary methods: hut-trial model of net killing (draft text)

Draft text for `doc/supp.qmd`, for the section on the relationship between bioassay mortality and experimental hut trial mortality.

## Model of experimental hut trial mortality

### Sampling model for hut trials

For hut arm $a$, $N_a$ mosquitoes were collected and $D^{(h)}_a$ of them were dead $h$ hours later, with $h \in \{24, 72\}$. Deaths were modelled as beta-binomial, with an intra-class correlation that accounts for the clustering of mosquitoes within huts and nights. Arms reporting both timepoints entered the likelihood as their 72-hour deaths and, conditional on these, the number of them dead by 24 hours:

$$
D^{(72)}_{a} \sim \mathrm{BetaBin}\left(N_{a},\ m_{a},\ \rho_{h}\right), \qquad D^{(24)}_{a} \mid D^{(72)}_{a} \sim \mathrm{BetaBin}\left(D^{(72)}_{a},\ f_{a},\ \rho_{f}\right)
$$

Arms reporting one timepoint entered as $D^{(72)}_a \sim \mathrm{BetaBin}(N_a,\ m_a,\ \rho_h)$ or $D^{(24)}_a \sim \mathrm{BetaBin}(N_a,\ f_a m_a,\ \rho_h)$. Here $m_a$ is the probability of death by 72 hours, $f_a$ the share of these deaths that occurred within 24 hours, and $\rho_h$ and $\rho_f$ are intra-class correlations common to all arms. Each mosquito therefore enters the likelihood once: where both timepoints are reported, the 24-hour count informs only how the 72-hour deaths are split in time, not how many mosquitoes died.

### Survival

Mosquitoes in a hut arm die from background causes or from the insecticides on the net, independently, so survival to 72 hours is the product of the background survival and the survival of the insecticide exposure:

$$
1 - m_{a} = \exp\left(-\Lambda^{0}_{j}\right) \exp\left(-H_{a}\right)
$$

Each arm belongs to trial $j = j(a)$, a set of arms tested together at one site and time, and has net type $t(a)$: untreated; pyrethroid-only ($P$); pyrethroid-PBO ($B$); or pyrethroid-chlorfenapyr, hereafter dual-AI ($D$). Treated nets carry pyrethroid $i(a)$ and had been used in households for $A_a$ years ($A_a = 0$ for unused nets). For untreated arms, $H_a = 0$.

### Background hazard

The background hazard represents mortality in the absence of insecticide over the 72 hours, from handling, natural causes and conditions in the hut:

$$
\Lambda^{0}_{j} = \exp\left(\alpha + r^{0}_{s(j)} + \varepsilon^{0}_{j}\right)
$$

where $\alpha$ is the log cumulative background hazard over 72 hours at a typical site and trial, $r^0_s$ is the effect of site $s$ and $\varepsilon^0_j$ is the effect of trial $j$.

### Insecticide exposure and delayed deaths

Mosquitoes are exposed to the net during the night in the hut, and are then held away from the net for up to 72 hours. The exposure delivers a pulse $H_a$, the cumulative hazard of the insecticides on the net. Of the deaths by 72 hours, from any cause, a share $f_a$ occurred within 24 hours. The share depends on the net type, changes with years of use, and varies between trials:

$$
\mathrm{logit}\, f_{a} = \beta_{t(a)} + \gamma_{t(a)} A_{a} + v_{j}
$$

where $\beta_t$ is the logit share for an unused net of type $t$ (untreated included), $\gamma_t$ the change per year of household use for treated type $t$, and $v_j$ the effect of trial $j$, shared by all arms of the trial.

The pulse is the insecticide hazard of the arm's net, defined below, scaled by the arm's exposure to the net:

$$
H_{a} = E_{a}\, \Lambda^{t(a)}\left(k_{j\, i(a)},\, A_{a}\right)
$$

### Exposure

The exposure of a treated arm scales all of its insecticide hazards, and represents variation in the contact of mosquitoes with the net, for example from vector species and behaviour, hut design or sleepers:

$$
E_{a} = \exp\left(r^{x}_{s(j)} + \varepsilon^{x}_{j} + \xi_{a}\right)
$$

where $r^x_s$ is the effect of site $s$, shared by all trials at that site, $\varepsilon^x_j$ the effect of trial $j$, and $\xi_a$ an effect specific to the arm, included for dual-AI arms only ($\xi_a = 0$ for pyrethroid-only and PBO arms).

### Insecticide hazards

Each chemical on a net contributes a cumulative hazard to the pulse, as a function of the bioassay mortality $k$ of the local mosquito population to the net's pyrethroid and of the net's years of household use $A$. The bioassay mortality $k_{ji}$ of the population of trial $j$ to pyrethroid $i$ is a property of the population, distinct from the result of any single bioassay. The hazard of a net is the sum of the hazards of its chemicals.

#### Hazard of each chemical

The hazard of the pyrethroid increases with bioassay mortality and halves every $T_{\mathrm{pyr}}$ years of use:

$$
\lambda_{\mathrm{pyr}}(k, A) = g(k)\, 2^{-A / T_{\mathrm{pyr}}}
$$

where $g(k)$, the hazard of an unused net, is non-decreasing in $k$. [Form of $g$ — spline / power / linear: pending.]

PBO inhibits the enzymes that detoxify pyrethroids. It restores a fraction $\phi_r$ of the pyrethroid hazard lost to resistance, $g(1) - g(k)$, and halves every $T_{\mathrm{PBO}}$ years:

$$
\lambda_{\mathrm{PBO}}(k, A) = \phi_{r} \left(g(1) - g(k)\right) 2^{-A / T_{\mathrm{PBO}}}
$$

where $0 \le \phi_r \le 1$ is the fraction in region $r$ of the trial site: West and Central Africa (Benin, Burkina Faso, Cameroon, Côte d'Ivoire, Nigeria, Togo) or East Africa (Ethiopia, Tanzania, Uganda). PBO counters metabolic resistance but not target-site resistance, which is more common in West and Central African populations, so its effect may differ between the regions.

Chlorfenapyr adds a hazard that is independent of pyrethroid resistance and halves every $T_{\mathrm{chl}}$ years:

$$
\lambda_{\mathrm{chl}}(A) = \eta_{\mathrm{chl}}\, 2^{-A / T_{\mathrm{chl}}}
$$

where $\eta_{\mathrm{chl}} \ge 0$ is the hazard of chlorfenapyr on an unused net.

Each half-life describes the decline of that chemical's killing effect in huts, including any decline common to all chemicals, such as from physical damage to the net, soiling or reduced contact with it. The hut data cannot separate a common decline from the loss of each chemical; doing so would require measurements of the chemical degradation of aged nets.

#### Hazard of each net type

The pyrethroid on PBO nets is applied at higher concentrations than on pyrethroid-only nets, so its hazard is scaled by a factor $\ell_B > 0$. The pyrethroid on dual-AI nets is given the hazard of the pyrethroid on pyrethroid-only nets: products differ in both directions (Interceptor G2 carries half the alpha-cypermethrin of Interceptor, PermaNet Dual more deltamethrin than PermaNet 2.0), and the hut data cannot estimate a separate level. The hazards of pyrethroid-only ($P$), PBO ($B$) and dual-AI ($D$) nets are:

$$
\Lambda^{P}(k, A) = \lambda_{\mathrm{pyr}}(k, A)
$$

$$
\Lambda^{B}(k, A) = \ell_{B}\, \lambda_{\mathrm{pyr}}(k, A) + \lambda_{\mathrm{PBO}}(k, A)
$$

$$
\Lambda^{D}(k, A) = \lambda_{\mathrm{pyr}}(k, A) + \lambda_{\mathrm{chl}}(A)
$$

As a net ages, its hazard declines towards zero and the survival of mosquitoes approaches the background survival of the trial.

### Sampling model for bioassays

For bioassay $o$, $X_o$ of $N_o$ mosquitoes survived exposure to pyrethroid $i(o)$. Survivors were modelled as beta-binomial, with survival probability $q_o$ and intra-class correlation $\rho_{i(o)}$, fixed for each insecticide at its estimate from the analysis of replicate bioassays:

$$
X_{o} \sim \mathrm{BetaBin}\left(N_{o},\ q_{o},\ \rho_{i(o)}\right)
$$

Bioassays reported with the hut trials measure the population of trial $j(o)$:

$$
\mathrm{logit}\, q_{o} = u_{j(o)\, i(o)}
$$

Bioassays from the IR cube data within 25 km of a hut site $s(o)$, in a year $y_o$ within 3 years of a trial there, measure the mosquitoes around the site rather than the trial population. Their logit mean is the site's latent survival in that year plus an effect $d_l$ of their location $l(o)$, a cell of the IR cube grid, which adds extra variation to these bioassays only:

$$
\mathrm{logit}\, q_{o} = u_{s(o)\, i(o)}(y_{o}) + d_{l(o)}, \qquad d_{l} \sim \mathrm{N}\left(0, \sigma_{d}^{2}\right)
$$

Trial bioassays were excluded where the tested mosquitoes had been selected by another exposure, such as survivors of the hut trial. This removed 2 tests at one site (Mosha et al. 2008, Mabogini).

### Resistance

The latent logit bioassay survival of the mosquitoes at site $s$ in year $y$ exposed to pyrethroid $i$ is:

$$
u_{si}(y) = \mu_{r(s)} + m_{i} + \left(\beta_{r(s)} + b_{s}\right) \frac{y - 2015}{10} + a_{s}
$$

where $\mu_r$ is the level in 2015 in region $r$ of the site, $m_i$ the deviation of pyrethroid $i$ ($m_i = 0$ for deltamethrin), $\beta_r$ the change per decade in region $r$, and $a_s$ and $b_s$ the deviations of the level and change at site $s$. The regions are West of Ghana (Côte d'Ivoire, Burkina Faso), East of Ghana (Benin, Nigeria, Togo), Cameroon, East Africa (Tanzania, Uganda) and Ethiopia. The latent logit bioassay survival of the population of trial $j$, at site $s(j)$ in year $y_j$, and the corresponding bioassay mortality, are:

$$
u_{ji} = u_{s(j)\, i}(y_{j}) + c_{j}, \qquad k_{ji} = 1 - \mathrm{logit}^{-1}\left(u_{ji}\right)
$$

where $c_j$ is the deviation of the population of trial $j$, common to all pyrethroids. Trials at the same site and time whose bioassays come from the same tests share one population, and so one $c_j$ and one $k_{ji}$ for each pyrethroid; each bioassay enters the likelihood once. Differences between pyrethroids are the same in every trial. A population without its own bioassays takes its bioassay mortality from its site, informed by the nearby bioassays, and $c_j$ from its distribution. The single Ethiopian site has $a_s = b_s = 0$; trials without a known location take the mean of the regional levels and changes, with $b_s = 0$.

### Random effects

$$
c_{j} \sim \mathrm{N}(0, \sigma_{c}^{2}), \qquad a_{s} \sim \mathrm{N}(0, \sigma_{a}^{2}), \qquad b_{s} \sim \mathrm{N}(0, \sigma_{g}^{2}) 
$$

$$
r^{0}_{s} \sim \mathrm{N}(0, \sigma_{0}^{2}), \qquad \varepsilon^{0}_{j} \sim \mathrm{N}(0, \sigma_{\varepsilon 0}^{2}), \qquad r^{x}_{s} \sim \mathrm{N}(0, \sigma_{x}^{2}), \qquad \varepsilon^{x}_{j} \sim \mathrm{N}(0, \sigma_{\varepsilon x}^{2}), \qquad \xi_{a} \sim \mathrm{N}(0, \sigma_{\xi}^{2}), \qquad v_{j} \sim \mathrm{N}(0, \sigma_{v}^{2})
$$

### Priors

| Parameter | Prior | Basis |
|---|---|---|
| $\alpha$ | $\mathrm{N}(-2.8, 1.5^2)$ | median 72-hour background mortality 6%; 95% prior interval 0.3–68% |
| $\beta_t$ | $\mathrm{N}(1.5, 1)$, each net type | median share of 72-hour deaths within 24 hours 82%; 95% prior interval 39–97% |
| $\gamma_t$ | $\mathrm{N}(0, 1)$, each treated net type | change in the logit share per year of use |
| [parameters of $g$] | [pending] | [pending] |
| $\eta_{\mathrm{chl}}$ | $\mathrm{N}^{+}(0, 1.5^2)$ | 95% prior upper bound 2.9, a hazard that alone kills 95% of mosquitoes |
| $\phi_r$ | $\mathrm{U}(0, 1)$, each region | a share of the hazard lost to resistance |
| $\ell_B$ | $\mathrm{LogNormal}(0, 0.5^2)$ | centred on the pyrethroid level of pyrethroid-only nets; 95% prior interval 0.38–2.7 times |
| $T_{\mathrm{pyr}}$, $T_{\mathrm{PBO}}$, $T_{\mathrm{chl}}$ | $\mathrm{LogNormal}(\log 2, 1)$ | median half-life 2 years; 95% prior interval 0.3–14 years |
| $\mu_r$ | $\mathrm{N}(0, 2^2)$, each region | 95% prior interval of bioassay survival 2–98% |
| $m_i$, $i \ne$ deltamethrin | $\mathrm{N}(0, 1)$ | differences between pyrethroids on the logit scale |
| $\beta_r$ | $\mathrm{N}(0, 2^2)$, each region | change in logit bioassay survival per decade |
| $\sigma_c$, $\sigma_a$, $\sigma_g$, $\sigma_d$, $\sigma_0$, $\sigma_{\varepsilon 0}$, $\sigma_x$, $\sigma_{\varepsilon x}$, $\sigma_\xi$, $\sigma_v$ | $\mathrm{N}^{+}(0, 1)$ | standard deviations on the logit or log scale |
| $\rho_h$, $\rho_f$ | $\mathrm{logit}\, \rho \sim \mathrm{N}(\mathrm{logit}\, 0.15, 1)$ | the prior of the mean intra-class correlation in the model of replicate bioassays |

$\mathrm{N}^{+}$ denotes a normal distribution truncated at zero.

## Choice of functional form

<!-- Preceded by a short paragraph reporting our test of whether the pyrethroid hazard vanishes at zero bioassay mortality (eta_0 = 0), to be written from the results. -->

Sherrard-Smith et al. (2022) preferred the log-logistic form, which MINT and malariasimulation use, because it fitted slightly better when both of Nash et al.'s (2021) forms were run through a transmission model and compared with prevalence in 13 cluster-randomised trials (adjusted R² 0.95 against 0.93). However, that comparison could not test how the forms behave at high resistance: no trial site had bioassay mortality below 12%, and the authors noted no statistical reason to prefer either form. The hut-trial data, which extend to near-complete resistance, give a more direct test.
