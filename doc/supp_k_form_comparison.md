# Supplementary methods: form of the relationship between pyrethroid killing and bioassay mortality (draft text)

Draft text and caption for a supplementary section comparing forms of the relationship between the pyrethroid hazard and bioassay mortality. Figure: `figures/hut_model/kform_panels.png`, made in `analysis/hut_model/checks/` from the five k-form fits; evidence table from `analysis/hut_model/model/kform_evidence.R` (`outputs/hut_model/kform_evidence.csv`).

## Forms compared

The pyrethroid hazard of an unused net against a population of bioassay mortality $k$, $\lambda^{\mathrm{pyr}} e^{\Delta(k)}$, sets how hut killing depends on $k$ (Section Sx, "Insecticide hazards"). Here $\lambda^{\mathrm{pyr}}$ is the hazard against fully susceptible mosquitoes and $\Delta(k) \le 0$ the change in its log caused by resistance. We compared the monotone penalised spline of the main model with a linear form, with the relationship of Churcher et al. (2024), both at their medians and refitted to our data, and with their model refitted with the logistic curve of Nash et al. (2021) in place of the log-logistic.

Churcher et al. (2024) used the log-logistic form for MINT. Sherrard-Smith et al. (2022) preferred it because it fitted slightly better when both of Nash et al.'s (2021) forms were run through a transmission model and compared with prevalence in 13 cluster-randomised trials (adjusted R² 0.95 against 0.93). Nash et al. (2021) found that the two forms fitted the bioassay and hut data equally well. The hut data extend to near-complete resistance, and so test the forms directly.

Spline, as in the main model (Section Sx):

$$
\log \lambda^{\mathrm{pyr}} + \Delta(k) = \sum_{l=1}^{12} \mathcal{B}_{l}(k)\, \eta_{l}, \qquad \eta_{l} = \eta_{l-1} + \tau\, \delta_{l}, \quad l = 2, \ldots, 12
$$

Linear:

$$
\lambda^{\mathrm{pyr}} e^{\Delta(k)} = \lambda^{\mathrm{pyr}}_{0} + \left(\lambda^{\mathrm{pyr}} - \lambda^{\mathrm{pyr}}_{0}\right) k
$$

where $\lambda^{\mathrm{pyr}}_0 \ge 0$ is the hazard against a fully resistant population ($k = 0$) and $\lambda^{\mathrm{pyr}} - \lambda^{\mathrm{pyr}}_0 \ge 0$ the gain in hazard from $k = 0$ to $k = 1$, each with prior $\mathrm{N}^{+}(0, 1.5^2)$, whose 95% upper bound, 2.9, is a hazard that alone kills 95% of mosquitoes. In both forms the PBO hazard restores a fraction $\phi_g$ of $\lambda^{\mathrm{pyr}} \left(1 - e^{\Delta(k)}\right)$ in region $g$, and the resistance scaling by region and dominant species multiplies $\Delta(k)$ as in the main model.

Churcher et al. (2024) relate pyrethroid-only hut mortality $P$ to bioassay mortality by a log-logistic curve (Nash et al. 2021), and dual-AI hut mortality $D$ to $P$ by a logistic curve:

$$
P(k) = \frac{1}{1 + (k / b)^{-a}}, \qquad D(k) = \mathrm{logit}^{-1}\!\left(\alpha_{1} + \alpha_{2}\, P(k)\right)
$$

We used these curves exactly, as hazards:

$$
H_{P}(k) = -\log\left(1 - P(k)\right), \qquad H_{D}(k) = -\log\left(1 - D(k)\right)
$$

where $a > 0$ and $b > 0$ are the shape and location of the log-logistic curve, and $\alpha_1$ and $\alpha_2$ the intercept and slope of the logistic curve. Churcher et al. fitted the log-logistic curve to hut mortality at 24 h (appendix 1, eq S1), and the logistic curve to mortality at 72 h for both net types (appendix 1, Fig. S3 legend). A pyrethroid-only net has hazard $H_P$. A dual-AI net's hazard splits into a pyrethroid part, $\min(H_P, H_D)$, which decays with the pyrethroid half-life, and the rest, $H_D - \min(H_P, H_D)$, which decays with the chlorfenapyr half-life. Their curves describe total hut mortality, so treated arms have no background hazard in these models; untreated arms keep it.

In the fixed model, $a$, $b$, $\alpha_1$ and $\alpha_2$ are Churcher et al.'s medians: 0.536, 0.696, −0.869 and 5.62. The medians of $\alpha_1$ and $\alpha_2$ are in their appendix 1, Table S2. Those of $a$ and $b$ come from the log-logistic fit saved in their code repository, which their code uses; their Table S2 prints 0.27 and 0.86. The fixed model uses their 24 h curve as the 72 h curve, as their chain does.

In the refitted model the four parameters are estimated from our hut data, with our handling of arms that report 24 h or 72 h mortality. The priors of $a$ and $b$ are Nash et al.'s, as Churcher et al. (2024) used them: $a \sim \mathrm{N}^{+}(0, 2^2)$ and $b \sim \mathrm{Cauchy}^{+}(0, 1)$. The priors of $\alpha_1$ and $\alpha_2$ are Churcher et al.'s: $\alpha_1, \alpha_2 \sim \mathrm{N}(0, 10^2)$. Their posteriors are much narrower than these priors (posterior standard deviation of $\alpha_2$ 3.5). Neither Churcher model has the resistance scaling or the product effects, which belong to our model rather than theirs. Exposure, the share of deaths within 24 hours, the half-lives and the site and trial terms are estimated as in the other models.

Nash et al. (2021) also fitted a logistic curve to the same relationship. In the Nash logistic model it replaces the log-logistic curve in the refitted Churcher model, and everything else is as there:

$$
P(k) = \mathrm{logit}^{-1}\!\left(\beta_{N} \left(k - \alpha_{N}\right)\right)
$$

where $\beta_N > 0$ is the slope and $\alpha_N$ the bioassay mortality at which $P = 1/2$, with Nash et al.'s priors $\beta_N \sim \mathrm{Cauchy}^{+}(0, 1)$ and $\alpha_N \sim \mathrm{N}(0, 2^2)$. The dual-AI logistic and its priors are as in the refitted model, Churcher et al.'s $\alpha_1, \alpha_2 \sim \mathrm{N}(0, 10^2)$, with posteriors much narrower than these priors (posterior standard deviation of $\alpha_2$ 4.6).

## Comparison

We compared the five models by their marginal likelihoods for the hut mortality counts of the untreated, pyrethroid-only and dual-AI arms, given the bioassays, all fitted to the same data. PBO arms carry no likelihood in any of the five, because Churcher et al. (2024) give no PBO relationship to test; feeding and entering are left out. The marginal likelihoods were estimated by stepping-stone sampling (Xie et al. 2011) over 20 power posteriors, in which the likelihood of these hut arms was raised to the powers $(n/20)^3$, $n = 0, \ldots, 19$, each sampled with 4 chains of 600 draws after 1000 warm-up iterations, in greta as the main model.

| Model | Log marginal likelihood | Monte Carlo SE | Difference from spline | Posterior probability |
|---|---|---|---|---|
| Spline | −1446.0 | 0.4 | 0 | 98.3% |
| Linear | −1450.1 | 0.6 | −4.1 | 1.7% |
| Nash et al. logistic | −1462.1 | 0.4 | −16.1 | < 0.1% |
| Churcher et al., refitted | −1465.7 | 0.4 | −19.7 | < 0.1% |
| Churcher et al., fixed | −1467.8 | 0.4 | −21.7 | < 0.1% |

Log marginal likelihoods and their differences are in natural-log units; posterior probabilities assume equal prior odds over the five models.

Figure Sx shows the fitted forms. The curves are 72 h mortality of unused nets at a typical trial (site, trial and arm effects at zero), including background mortality in the spline and linear models. The relationship between dual-AI and pyrethroid-only hut mortality was traced by interpolating each posterior draw's dual-AI mortality at fixed pyrethroid-only mortality, and is shown where at least half the draws reach that pyrethroid-only mortality. The data shown are the unused-net arms, each at the posterior mean bioassay mortality of its population under that model; dual-AI arms are paired with the same trial's pyrethroid-only arms of the same pyrethroid (or all its pyrethroid-only arms where none has that pyrethroid), pooled.

## Figure caption

**Figure Sx (`kform_panels.png`).** Hut mortality of dual-AI and pyrethroid-only nets under three forms of the relationship between pyrethroid killing and bioassay mortality: the hazard model we adopt with a spline relationship, the hazard model with a linear relationship, and the model of Churcher et al. (2024). In the right-hand column: Churcher et al.'s model refitted to our data (green, log-logistic relationship with logistic regression between dual-AI and pyrethroid-only), the same model refitted to our data but using Nash et al.'s logistic relationship (orange), and the Churcher et al. curve at their medians (dashed; hut mortality, no background added). Percentages in the column titles are model evidence weights (normalised Bayes factors) over the five models. Rows: ratio of dual-AI to pyrethroid-only hut mortality against bioassay mortality; dual-AI against pyrethroid-only hut mortality, paired within trials; dual-AI hut mortality; pyrethroid-only hut mortality. Lines and ribbons: posterior mean and 95% credible interval. Points: unused-net arms, area proportional to the number of mosquitoes, with 95% intervals; circles: 72 h mortality; squares: arms reporting 24 h mortality only; open points: populations without their own bioassays. Dotted: equal effect of the two net types.

## References

- Churcher TS, Stopard IJ, Hamlet A, et al. The epidemiological benefit of pyrethroid–pyrrole insecticide treated nets against malaria: an individual-based malaria transmission dynamics modelling study. Lancet Glob Health 2024; 12: e1973–e1983.
- Nash RK, Lambert B, N'Guessan R, et al. Systematic review of the entomological impact of insecticide-treated nets evaluated using experimental hut trials in Africa. Curr Res Parasitol Vector Borne Dis 2021; 1: 100047.
- Sherrard-Smith E, Ngufor C, Sanou A, et al. Inferring the epidemiological benefit of indoor vector control interventions against malaria from mosquito data. Nat Commun 2022; 13: 3862.
