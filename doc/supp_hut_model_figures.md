# Supplementary: hut-model figures (draft captions and methods text)

Draft text for `doc/supp.qmd`. The figures are made by `analysis/hut_model/checks/` from the final fit (`FIT` = `final`, `paths.R`), in `figures/hut_model/`:
- `plot_fit.R`: `fit.png`, `popdev.png`, `resistance.png`, `age.png`;
- `plot_net_composition.R`: `net_composition.png` and `net_composition_age.png`;
- `plot_net_composition_nash.R`: `net_composition_vs_nash.png`, with its methods in `doc/supp_net_composition_comparison.md`;
- `plot_prior_post.R`: `prior_post_<group>.png`, one for each group of parameters;
- `plot_check_panel.R`: `check_panel_primary.png` and `check_panel_grid.png`.

`bash analysis/hut_model/checks/run_checks.sh` makes them all, and writes the statistics and logs to `outputs/hut_model/`. The k-form figure (`kform_panels.png`) is in `doc/supp_k_form_comparison.md`.

## Which resistance scalings the figures use

The model scales the effect of resistance by outcome, region and dominant vector species (Supplementary methods, hut-trial model, "Resistance").
- **Fit, population-deviation, resistance and age figures.** Their curves are killing of the *An. gambiae* complex in West and Central Africa, the reference, with scaling 1; not the scalings of East Africa or of the *An. funestus* group. Arms of trials at East African sites or dominated by *An. funestus* are shown against these curves, so their departures from them include the scaling of their region and species. The PBO net at East African sites differs only in its PBO share, `φ_E`.
- **Net-composition figures.** These use the regional scalings of the *An. gambiae* complex, for killing, feeding and entry. The filled areas use the East's scalings, as they describe East African huts, with the East's PBO share; the dashed PBO boundaries use West and Central Africa's scalings and PBO share.

## Figure captions

**fit.png.** Hut mortality of new nets against bioassay mortality at 24 h (A) and 72 h (B), and against net age at 72 h (C). Lines and bands: typical trial, posterior mean and 95% credible interval. Points: trial arms, with 95% intervals; open points: populations without their own bioassays. Columns: pyrethroid-only nets, PBO nets with the PBO share of West and Central Africa and of East Africa, and dual-AI nets.

**popdev.png.** Deviations of trial arms from the typical trial, new nets, 24 h (top) and 72 h (bottom). Ellipses: 30% posterior regions of each arm's estimated bioassay and hut mortality. Grey points: the arms' observed mortality; solid lines: sample deviation, from the observed point to the arm's estimate; dashed lines: population deviation, from the arm's estimate to the typical trial. Columns as in `fit.png`.

**resistance.png.** Modelled killing by new nets against bioassay mortality: hut mortality by 72 h, without background mortality (A), and killing hazard by active ingredient (B), with hut mortality on the right-hand axis. Additional pyrethroid (in PBO nets): the part of a PBO net's pyrethroid hazard beyond that of a pyrethroid-only net. Columns: pyrethroid-only, pyrethroid-PBO and dual-AI nets. Dotted: the PBO net with the PBO share of West and Central Africa.

**age.png.** Modelled killing against net age at 50% bioassay mortality: hut mortality by 72 h, without background mortality (A), and killing hazard by active ingredient (B). Columns, hazards and dotted line as in `resistance.png`.

**net_composition.png.** The outcomes of a mosquito's attempt to feed on a person under a new net, against bioassay mortality, in East African huts at a typical site. From the top: repelled from entering; entered and killed by the net; entered and survived but blocked from feeding; fed successfully. Columns: pyrethroid-only, pyrethroid-PBO and dual-AI nets; dashed lines: the PBO net's boundaries with the PBO share and resistance scalings of West and Central Africa. Rows: posterior means (top), and the expected outcomes where the share of attempts that fail is at its upper (middle) and lower (bottom) 95% limit.

**net_composition_age.png.** As `net_composition.png`, against net age at 50% bioassay mortality.

**net_composition_vs_nash.png.** The outcomes of a mosquito's attempt to feed on a person under a net, from our hazard model and from Nash et al. (2021). From the top: repelled (rₙ), killed (dₙ) and fed (sₙ). Top: new nets against bioassay survival. Rows: the hazard model, posterior mean, in East African huts at a typical site; Nash et al.'s medians. Bottom: nets against net age at 50% bioassay mortality. Rows: the hazard model's nets as simulated, mean over 200 posterior draws; Nash et al.'s nets in malariasimulation. Columns: pyrethroid-only, pyrethroid-PBO and dual-AI nets (Nash et al.: pyrethroid-pyrrole). Dashed lines: the hazard model's PBO net with the PBO share and resistance scalings of West and Central Africa.

**prior_post_\<group\>.png.** Prior and posterior of each parameter of the hut-trial model, one figure for each group of parameters: the bioassay model; the mortality baseline and error; exposure and products; the pyrethroid curve and decay; the net types; the resistance scalings; feeding; entering. Light grey line and grey point: prior 95% interval and mean; dark grey line and black point: posterior 95% interval and mean.

**check_panel_primary.png.** The 51 primary posterior predictive checks of the hut-trial model, one grid for each part of the model. Error model: each count against its leave-one-out predictive distribution, by net type. Baseline: untreated arms, at all sites and by hut design. Exposure: each treated arm against its experiment's untreated arm, by net type and by era. Net structure: two net types in the same trial, by pair, and aged against new nets of the same product. Columns: the outcome tested; 24 h share: the split of deaths between the first 24 hours and 24–72 hours. Cells: Kolmogorov–Smirnov p-values. Red: the test fails at the familywise threshold. Orange: it fails at its calibrated 5% threshold. Blue otherwise, deepening as p falls towards 0.05. Grey outline: no test.

**check_panel_grid.png.** The 355 exploratory posterior predictive checks, one grid for each family of statistics. Counts left out: each count against its leave-one-out predictive distribution. Arm: each arm's statistics. Against control: each treated arm against its experiment's untreated arm. Between nets: two net types in the same trial. Aged vs new: aged against new nets of the same product. Rows: all sites, or one level of a grouping of the arms. Columns: the outcome tested; Success: feeding success, the mosquitoes that fed and survived per hut-night. Cells as in `check_panel_primary.png`, except that failing cells run from orange at the calibrated 5% threshold to red at the primary tests' familywise threshold, shown for scale only. Grey outline: no exploratory test.

## Methods: presenting the fitted model

We show the fitted model against the data in two ways. In the fit figures, each trial arm is plotted at its observed proportion of mosquitoes dead (24 h or 72 h after collection) and at the posterior mean of its population's bioassay mortality, the mortality of that population in WHO discriminating-dose bioassays. Vertical lines are Jeffreys 95% intervals of the observed proportion; horizontal lines are 95% credible intervals of bioassay mortality; point area is proportional to the number of mosquitoes caught. Populations with their own bioassays are shown filled; those without, whose bioassay mortality is estimated from the IR cube and nearby bioassays only, are open. Curves and bands are posterior means and 95% credible intervals of hut mortality for a typical trial, with site, trial and arm effects set to zero and background mortality included. For aged nets, arms are pooled by trial, product and age, and curves are drawn at 14% bioassay mortality, the median of the trials that tested aged nets. Each net type's curve averages the proportion killed over its products, weighted by their shares among the nets of that type in the Demographic and Health Surveys and Malaria Indicator Surveys of 2017–2022; products without hut trials take their effect from its fitted distribution.

The population-deviation figures separate the two sources of scatter about the curves. For each arm, an ellipse shows the 30% region of a normal approximation to the joint posterior of the population's bioassay mortality and the arm's expected hut mortality, including all site, trial and arm effects. A solid line joins the arm's sample values (the observed proportion dead, at the pooled proportion dead in the population's own bioassays) to the ellipse centre; it reflects sampling variation, overdispersion and the estimation of bioassay mortality. A dashed line joins the ellipse centre to the typical-trial mortality at that population's bioassay mortality, averaged over its posterior; it reflects the trial's own effects.

The behaviour figures show what the model implies, without data: the proportion of mosquitoes entering a hut that a net kills by 72 h, excluding background mortality, against bioassay mortality for new nets and against net age at 50% bioassay mortality. Below each, the posterior mean killing hazards are stacked by active ingredient:
- **pyrethroid:** at the level of a pyrethroid-only net;
- **additional pyrethroid (in PBO nets):** the part of a PBO net's pyrethroid hazard beyond that level, (`ℓ_B` − 1) times it, a difference in the pyrethroid's effect in that net type (concentration, bioavailability or design), not an extra chemical;
- **PBO:** a share of the pyrethroid killing lost to resistance, estimated separately for West and Central Africa and for East Africa;
- **chlorfenapyr:** which does not depend on resistance.

Each hazard halves over its own estimated half-life as nets age; the proportion killed is one minus the exponential of minus the total hazard.

The net-composition figures divide a mosquito's attempts to feed under a new net between the outcomes that malariasimulation distinguishes, from the probabilities of the hut model's section "Probabilities that a net kills, repels or allows feeding": fed successfully (sₙ₀); entered and survived but blocked from feeding; repelled from entering; and entered and killed (dₙ₀). The middle and bottom rows show the expected outcomes conditional on the share of attempts that fail, 1 − sₙ₀, being at its pointwise 97.5% or 2.5% quantile: at each bioassay mortality or age, each outcome is a weighted mean over the posterior draws ranked by 1 − sₙ₀, with Gaussian weights on the rank centred on that quantile (standard deviation 0.01 on the rank scale from 0 to 1).
