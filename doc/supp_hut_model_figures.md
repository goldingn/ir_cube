# Supplementary: hut-model figures (draft captions and methods text)

Draft text for `doc/supp.qmd`. The figures are made by `analysis/hut_model/checks/` from the final fit (`FIT` = `final`, `paths.R`), in `HUT_OUT/figures` as `<name>_final.png`:
- `plot_fit.R`: `fit_final.png`, `popdev_final.png`, `resistance_final.png`, `age_final.png`;
- `plot_net_composition.R`: `net_composition_final.png` and `net_composition_age_final.png` (also as PDF);
- `plot_net_composition_nash.R`: `net_composition_vs_nash_final.png` (also as PDF);
- `plot_prior_post.R`: `prior_post_<group>_final.png`, one for each group of parameters;
- `plot_check_panel.R`: `check_panel_all_final.png`, `check_panel_<family>_final.png`, `check_panel_primary_final.png` and `check_panel_grid_final.png`.

`bash analysis/hut_model/checks/run_checks.sh` makes them all. The k-form figure (`kform_panels.png`) is in `doc/supp_k_form_comparison.md`.

## Which resistance scalings the figures use

The model scales the effect of resistance by outcome, region and dominant vector species (Supplementary methods, hut-trial model, "Resistance").
- **Fit, population-deviation, resistance and age figures.** Their curves are killing of the *An. gambiae* complex in West and Central Africa, the reference, with scaling 1; not the scalings of East Africa or of the *An. funestus* group. Arms of trials at East African sites or dominated by *An. funestus* are shown against these curves, so their departures from them include the scaling of their region and species. The PBO net at East African sites differs only in its PBO share, `φ_E`.
- **Net-composition figures.** These use the regional scalings of the *An. gambiae* complex, for killing, feeding and entry. The filled areas use the East's scalings, as they describe East African huts, with the East's PBO share; the dashed PBO boundaries use West and Central Africa's scalings and PBO share.

## Figure captions

**fit_final.png.** Hut mortality of new nets against bioassay mortality at 24 h (A) and 72 h (B), and against net age at 72 h (C). Lines and bands: typical trial, posterior mean and 95% credible interval. Points: trial arms, with 95% intervals; open points: populations without their own bioassays. Columns: pyrethroid-only nets, PBO nets with the PBO share of West and Central Africa and of East Africa, and dual-AI nets. Blue squares: arms of PermaNet Dual.

**popdev_final.png.** Deviations of trial arms from the typical trial, new nets, 24 h (top) and 72 h (bottom). Ellipses: 30% posterior regions of each arm's estimated bioassay and hut mortality. Grey points: the arms' observed mortality; solid lines: sample deviation, from the observed point to the arm's estimate; dashed lines: population deviation, from the arm's estimate to the typical trial. Columns as in `fit_final.png`.

**resistance_final.png.** Modelled killing by new nets against bioassay mortality: proportion killed by 72 h (A) and killing hazard by active ingredient (B). Columns: pyrethroid-only, pyrethroid-PBO and dual-AI nets. Dotted: the PBO net with the PBO share of West and Central Africa.

**age_final.png.** Modelled killing against net age at 50% bioassay mortality: proportion killed by 72 h (A) and killing hazard by active ingredient (B). Columns and dotted line as in `resistance_final.png`.

**net_composition_final.png.** The outcomes of a mosquito's attempt to feed on a person under a new net, against bioassay mortality, in East African huts at a typical site. From the bottom: fed successfully; entered and survived but blocked from feeding; repelled from entering; entered and killed by the net. Columns: pyrethroid-only, pyrethroid-PBO and dual-AI nets; dashed lines: the PBO net's boundaries with the PBO share and resistance scalings of West and Central Africa. Rows: posterior means (top), and the expected outcomes where the share of attempts that fail is at its upper (middle) and lower (bottom) 95% limit.

**net_composition_age_final.png.** As `net_composition_final.png`, against net age at 50% bioassay mortality.

**net_composition_vs_nash_final.png.** The outcomes of a mosquito's attempt to feed on a person under a new net, from our hut model and from Nash et al. (2021). Top: against bioassay survival, in Nash et al.'s classes. From the bottom: entered and fed; entered and survived without feeding (repelled); deterred from entering; entered and killed (ours including background mortality). Rows: our posterior mean, in East African huts at a typical site; Nash et al.'s medians. Bottom: against net age at 50% bioassay mortality, in malariasimulation's classes, relative to an attempt without a net. From the bottom: fed and survived, $s_{n}(a) = 1 - r_{n}(a) - d_{n}(a)$; repelled, by not entering or by being blocked from feeding, $r_{n}(a)$; killed by the net, $d_{n}(a)$. These are malariasimulation's probabilities for a net of age $a$ (Supplementary methods, net efficacy): $d_{n}(a) = d_{n0} e^{-a/\gamma_{n}}$ decays to zero and $r_{n}(a) = (r_{n0} - r_{nm}) e^{-a/\gamma_{n}} + r_{nm}$ to $r_{nm}$, the repelling of an untreated net, where $d_{n0}$ and $r_{n0}$ are a new net's killing and repelling and $\gamma_{n}$ the mean lifetime of its insecticide. Rows: our nets as simulated, the mean over 200 posterior draws; Nash et al.'s nets as MINT takes them. Columns: pyrethroid-only, pyrethroid-PBO and dual-AI nets (Nash et al.: pyrethroid-pyrrole); dashed lines: our PBO net's boundaries with the PBO share and resistance scalings of West and Central Africa.

**prior_post_\<group\>_final.png.** Prior and posterior of each parameter of the hut-trial model, one figure for each group of parameters: the bioassay model; the mortality baseline and error; exposure and products; the pyrethroid curve and decay; the net types; the resistance scalings; feeding; entering. Light grey line and grey point: prior 95% interval and mean; dark grey line and black point: posterior 95% interval and mean.

**check_panel_all_final.png.** Posterior predictive checks of the hut-trial model at the level of a new trial: the site probability integral transforms (PITs) of each family of statistics (rows) and outcome (columns), over all sites. Bars: histogram of the PITs, uniform (dashed line) if the model is right; colour: the test's result against its calibrated 5% threshold and the familywise threshold of the primary tests. Labels: the number of sites, the Kolmogorov–Smirnov p-value and its calibrated 5% threshold.

**check_panel_\<family\>_final.png.** As `check_panel_all_final.png`, for one family of statistics, by grouping of the arms (columns) and outcome (rows): each site's PIT on the normal scale, by level of the grouping, coloured by the level's test result, with its p-value. Dashed lines: ±1.96.

**check_panel_primary_final.png.** The 51 primary tests, one grid for each part of the model (error model, baseline, exposure and net structure). Cells: Kolmogorov–Smirnov p-values; red where a test fails at the familywise threshold, orange where it fails at its calibrated 5% threshold, otherwise blue, deepening as p falls towards 0.05.

**check_panel_grid_final.png.** The 355 exploratory tests, one grid for each family of statistics. Cells as in `check_panel_primary_final.png`; orange to red where a test fails at its calibrated 5% threshold, red at the primary tests' familywise threshold, shown for scale only.

## Methods: presenting the fitted model

We show the fitted model against the data in two ways. In the fit figures, each trial arm is plotted at its observed proportion of mosquitoes dead (24 h or 72 h after collection) and at the posterior mean of its population's bioassay mortality, the mortality of that population in WHO discriminating-dose bioassays. Vertical lines are Jeffreys 95% intervals of the observed proportion; horizontal lines are 95% credible intervals of bioassay mortality; point area is proportional to the number of mosquitoes caught. Populations with their own bioassays are shown filled; those without, whose bioassay mortality is estimated from the IR cube and nearby bioassays only, are open. Curves and bands are posterior means and 95% credible intervals of hut mortality for a typical trial, with site, trial and arm effects set to zero and background mortality included. For aged nets, arms are pooled by trial, product and age, and curves are drawn at 14% bioassay mortality, the median of the trials that tested aged nets. Each net type's curve averages the proportion killed over its products, weighted by their shares among the nets of that type in the Demographic and Health Surveys and Malaria Indicator Surveys of 2017–2022; products without hut trials take their effect from its fitted distribution.

The population-deviation figures separate the two sources of scatter about the curves. For each arm, an ellipse shows the 30% region of a normal approximation to the joint posterior of the population's bioassay mortality and the arm's expected hut mortality, including all site, trial and arm effects. A solid line joins the arm's sample values (the observed proportion dead, at the pooled proportion dead in the population's own bioassays) to the ellipse centre; it reflects sampling variation, overdispersion and the estimation of bioassay mortality. A dashed line joins the ellipse centre to the typical-trial mortality at that population's bioassay mortality, averaged over its posterior; it reflects the trial's own effects.

The behaviour figures show what the model implies, without data: the proportion of mosquitoes entering a hut that a net kills by 72 h, excluding background mortality, against bioassay mortality for new nets and against net age at 50% bioassay mortality. Below each, the posterior mean killing hazards are stacked by active ingredient:
- **pyrethroid:** at the level of a pyrethroid-only net;
- **pyrethroid, type difference:** the part of a PBO net's pyrethroid hazard beyond that level, (`ℓ_B` − 1) times it, a difference in the pyrethroid's effect in that net type (concentration, bioavailability or design), not an extra chemical;
- **PBO:** a share of the pyrethroid killing lost to resistance, estimated separately for West and Central Africa and for East Africa;
- **chlorfenapyr:** which does not depend on resistance.

Each hazard halves over its own estimated half-life as nets age; the proportion killed is one minus the exponential of minus the total hazard.

The net-composition figures divide a mosquito's attempts to feed under a new net between the outcomes that malariasimulation distinguishes, from the probabilities of the hut model's section "Probabilities that a net kills, repels or allows feeding": fed successfully (sₙ₀); entered and survived but blocked from feeding; repelled from entering; and entered and killed (dₙ₀). The middle and bottom rows show the expected outcomes conditional on the share of attempts that fail, 1 − sₙ₀, being at its pointwise 97.5% or 2.5% quantile: at each bioassay mortality or age, each outcome is a weighted mean over the posterior draws ranked by 1 − sₙ₀, with Gaussian weights on the rank centred on that quantile (standard deviation 0.01 on the rank scale from 0 to 1).
