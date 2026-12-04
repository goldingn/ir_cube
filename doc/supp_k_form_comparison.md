# Supplementary methods: form of the relationship between pyrethroid killing and bioassay mortality (draft text)

Draft text and caption for a supplementary section comparing forms of the relationship between the pyrethroid hazard and bioassay mortality. Figure: `kform_panels.png`, made by `plot_kform_panels.R` in the hut-model checks (`~/ir_cube_checks/2026-11-30_epi_impact/dual_ai/share_v1/`). Results pending the refits on data_v7: numbers marked [x].

## Forms compared

The pyrethroid hazard of an unused net, $g(k)$, sets how hut killing depends on the bioassay mortality $k$ of the local population (Section Sx, "Hazard of each chemical"). We compared three forms, each non-decreasing in $k$. In all three, the PBO hazard restores a fraction $\phi_r$ of $g(1) - g(k)$, and every other part of the model is as described in Section Sx.

Linear:

$$
g(k) = \eta_{0} + \eta_{1}\, k
$$

Power:

$$
g(k) = \eta_{0} + \eta_{1}\, k^{\gamma}
$$

Monotone penalised spline:

$$
\log g(k) = \sum_{b=1}^{12} B_{b}(k)\, c_{b}, \qquad c_{b} = c_{b-1} + \delta_{b}, \quad b = 2, \ldots, 12
$$

where $\eta_0 \ge 0$ is the hazard against a fully resistant population ($k = 0$), $\eta_1 \ge 0$ the gain in hazard from $k = 0$ to $k = 1$, $\gamma > 0$ the power, $B_b$ the cubic B-spline basis functions on $[0, 1]$, with knots at 0 and 1 repeated four times and 8 equally spaced interior knots, $c_b$ their coefficients and $\delta_b \ge 0$ the increments between them. Non-negative increments make the log hazard non-decreasing in $k$; $c_1 = \log g(0)$ and $c_{12} = \log g(1)$. The increments share a scale $\tau$, which shrinks them towards zero, that is towards a hazard that does not depend on $k$.

| Parameter | Prior | Basis |
|---|---|---|
| $\eta_0$, $\eta_1$ (linear, power) | $\mathrm{N}^{+}(0, 1.5^2)$ | 95% prior upper bound 2.9, a hazard that alone kills 95% of mosquitoes |
| $\gamma$ (power) | $\mathrm{LogNormal}(0, 1)$ | centred on the linear form; 95% prior interval 0.14–7.1 |
| $c_1$ (spline) | $\mathrm{N}(-2.30, 1.5^2)$ | hazard at $k = 0$; median 0.10, 95% prior interval 0.005–1.9 |
| $\delta_b$ (spline) | $\mathrm{N}^{+}(0, \tau^2)$ | non-negative increments |
| $\tau$ (spline) | $\mathrm{N}^{+}(0, 1)$ | smoothness: shrinks the curve towards flat |

## Comparison with the Churcher et al. relationship

To compare our models with that of Churcher et al. (2024), we implemented their relationship within our hazard framework as a fixed set of parameters. Their pyrethroid-only curve, a log-logistic function of bioassay mortality (Nash et al. 2021), and their dual-AI curve, a logistic function of pyrethroid-only hut mortality, were taken at their posterior medians as the nets' own killing by 72 hours. They were approximated by a pyrethroid hazard $g(k) = \psi_1 k^{\gamma}$ and a chlorfenapyr hazard $a_C + (b_C - 1)\, g(k)$, so that an unused dual-AI net has hazard $a_C + b_C\, g(k)$, with $\psi_1 = 0.81$, $\gamma = 0.42$, $a_C = 0.22$ and $b_C = 2.69$, which reproduce their median curves to within 1.6 percentage points of mortality across the range of bioassay mortality. Unlike in our models, the chlorfenapyr hazard therefore rises with bioassay mortality. Background mortality, the share of deaths within 24 hours, the half-lives and the trial, site and resistance terms were estimated as in our other models.

We compared the four models by their marginal likelihoods for the untreated, pyrethroid-only and dual-AI hut arms, given the bioassays, all fitted to the same data. PBO arms were excluded from all four models, because Churcher et al. (2024) give no PBO relationship to test. These were estimated by stepping-stone sampling (Xie et al. 2011) over 20 power posteriors, in which the likelihood of these hut arms was raised to the powers $(n/20)^3$, $n = 0, \ldots, 19$, each sampled with 4 chains of 600 draws after 500 warm-up iterations. With equal prior odds, the posterior model probabilities were [x]% for the spline, [x]% for the power form, [x]% for the linear form and [x]% for the Churcher et al. relationship. Its fixed parameters carry no penalty for parameter uncertainty, which favours it in this comparison.

Figure Sx shows the three fitted forms. The curves are 72 h mortality of unused nets at a typical trial (site, trial and arm effects at zero), including background mortality. The relationship between dual-AI and pyrethroid-only hut mortality was traced by interpolating each posterior draw's dual-AI mortality at fixed pyrethroid-only mortality, and is shown where at least half the draws reach that pyrethroid-only mortality. The Churcher et al. curves describe the nets' own killing, so they are shown with each model's posterior mean background mortality added. The data shown are the unused-net arms with 72 h mortality, each at the posterior mean bioassay mortality of its population under that model; dual-AI arms are paired with the same trial's pyrethroid-only arms of the same pyrethroid (or all its pyrethroid-only arms where none has that pyrethroid), pooled.

## Figure caption

**Figure Sx (`kform_panels.png`).** Hut mortality of dual-AI and pyrethroid-only nets under three forms of the relationship between pyrethroid killing and bioassay mortality: spline, power and linear. Percentages are posterior model probabilities with equal prior odds; the relationship of Churcher et al. (2024) (dashed) has [x]%. Rows: ratio of dual-AI to pyrethroid-only hut mortality against bioassay mortality; dual-AI against pyrethroid-only hut mortality, paired within trials; dual-AI hut mortality; pyrethroid-only hut mortality. Lines and ribbons: posterior mean and 95% credible interval. Points: trial arms, sized by the number of mosquitoes, with 95% intervals; open points: populations without their own bioassays. Dotted: equal effect of the two net types.
