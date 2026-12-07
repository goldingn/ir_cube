# Supplementary: hazard-model figures (draft captions and methods text)

Draft text for `doc/supp.qmd`. The figures are made by `analysis/hut_model/checks/` from the final fit (`FIT` = `final`, `paths.R`), in `figures/hut_model/`:
- `plot_fit.R`: `fit.png`, `popdev.png`, `resistance.png`, `age.png`;
- `plot_net_composition.R`: `net_composition.png` and `net_composition_age.png`;
- `plot_net_composition_churcher.R`: `net_composition_vs_churcher.png`, with its methods in `doc/supp_net_composition_comparison.md`;
- `plot_prior_post.R`: `prior_post_<group>.png`, one for each group of parameters;
- `plot_check_panel.R`: `check_panel_primary.png` and `check_panel_grid.png`.

`bash analysis/hut_model/checks/run_checks.sh` makes them all, and writes the statistics and logs to `outputs/hut_model/`. The k-form figure (`kform_panels.png`) is in `doc/supp_k_form_comparison.md`.

## Which resistance scalings the figures use

The model scales the effect of resistance by outcome, region and dominant vector species (Supplementary methods, hazard model, "Resistance").
- **Fit, population-deviation, resistance and age figures.** Their curves are killing of the *An. gambiae* complex in West and Central Africa, the reference, with scaling 1; not the scalings of East Africa or of the *An. funestus* group. Arms of trials at East African sites or dominated by *An. funestus* are shown against these curves, so their departures from them include the scaling of their region and species. The PBO net at East African sites differs only in its PBO share, `φ_E`.
- **Net-composition figures.** These use the regional scalings of the *An. gambiae* complex, for killing, feeding and entry. The filled areas use the East's scalings, as they describe East African huts, with the East's PBO share; the dashed PBO boundaries use West and Central Africa's scalings and PBO share.

## Figure captions

**fit.png.** Hut mortality against bioassay mortality for new nets at 24 h (A) and 72 h (B), and against net age at 72 h (C). Lines and bands: posterior mean and 95% credible interval for a typical trial, background mortality included; in C, at 14% bioassay mortality. Points: trial arms, at their observed proportion dead and the posterior mean bioassay mortality of their population; area proportional to the number of mosquitoes. Vertical lines: Jeffreys 95% intervals of the observed proportion. Horizontal lines: 95% credible intervals of bioassay mortality. Open points: populations without their own bioassays. In C, arms are pooled by trial, product and age, and grey lines join the ages of one trial and product. Columns: pyrethroid-only nets, PBO nets with the PBO share of West and Central Africa and of East Africa, and dual-AI nets.

**popdev.png.** Deviations of trial arms from the typical trial: hut mortality of new nets at 24 h (top) and 72 h (bottom) against bioassay mortality. Lines and bands: the typical trial's posterior mean and 95% credible interval, as in `fit.png`. Ellipses: 30% posterior regions of each arm's population bioassay mortality and expected hut mortality. Grey points: the arms' observed mortality, at the pooled mortality of their population's own bioassays. Open points: populations without their own bioassays, at their posterior mean bioassay mortality. Solid lines: sample deviation, from the observed point to the ellipse centre. Dashed lines: population deviation, from the ellipse centre to the typical trial. Columns as in `fit.png`.

**resistance.png.** Modelled killing by new nets against bioassay mortality, for a typical trial. (A) Hut mortality by 72 h, without background mortality: posterior mean and 95% credible interval. (B) Posterior mean killing hazards, stacked by active ingredient: pyrethroid, additional pyrethroid (in PBO nets), PBO and chlorfenapyr; right-hand axis: the hut mortality of the total hazard. Columns: pyrethroid-only, pyrethroid-PBO and dual-AI nets. The PBO net has the PBO share of East Africa. Dotted: the PBO net with the PBO share of West and Central Africa, its posterior mean (A) and the top of its hazard stack (B).

**age.png.** Modelled killing against net age at 50% bioassay mortality: hut mortality by 72 h, without background mortality (A), and killing hazard by active ingredient (B). Columns, hazards and dotted line as in `resistance.png`.

**net_composition.png.** The outcomes of a mosquito's attempt to feed on a person under a new net, against bioassay mortality, in East African huts at a typical site. From the top: repelled from entering; entered and killed by the net; entered and survived but blocked from feeding; fed successfully. Columns: pyrethroid-only, pyrethroid-PBO and dual-AI nets; dashed lines: the PBO net's boundaries with the PBO share and resistance scalings of West and Central Africa. Rows: posterior means (top), and the expected outcomes where the share of attempts that fail is at its upper (middle) and lower (bottom) 95% limit.

**net_composition_age.png.** As `net_composition.png`, against net age at 50% bioassay mortality.

**net_composition_vs_churcher.png.** The outcomes of a mosquito's attempt to feed on a person under a net, from our hazard model and from Churcher et al. (2024). From the top: repelled (rₙ), killed (dₙ) and fed (sₙ). Top: new nets against bioassay survival, as probabilities on the hut scale, among mosquitoes coming to the hut. Rows: the hazard model, posterior mean, in East African huts at a typical site; Churcher et al.'s medians. Bottom: nets against net age at 50% bioassay mortality, as probabilities per feeding attempt, relative to an attempt on a person without a net. Rows: the hazard model's nets as simulated, mean over 200 posterior draws; Churcher et al.'s nets, from their published parameters. Columns: pyrethroid-only, pyrethroid-PBO and dual-AI nets (Churcher et al.: pyrethroid-pyrrole). Dashed lines: the hazard model's PBO net with the PBO share and resistance scalings of West and Central Africa.

**prior_post_\<group\>.png.** Prior and posterior of each parameter of the hazard model, one figure for each group of parameters: the bioassay model; the mortality baseline and error; exposure and products; the pyrethroid curve and decay; the net types; the resistance scalings; feeding; entering. Each parameter has its own axis and is labelled with its name in the code (Methods). Upper light grey line and grey point: prior 95% interval and mean. Lower dark grey bar and black point: posterior 95% interval and mean.

**check_panel_primary.png.** The 51 primary posterior predictive checks of the hazard model, one grid for each part of the model. Error model: each count against its leave-one-out predictive distribution, by net type. Baseline: untreated arms, at all sites and by hut design. Exposure: each treated arm against its experiment's untreated arm, by net type and by era. Net structure: two treated arms of different types in the same trial and of the same net age, by pair, and aged against new nets of the same product. Columns: the outcome tested; 24 h share: the split of deaths between the first 24 hours and 24–72 hours. Cells: Kolmogorov–Smirnov p-values. Red: the test fails at the familywise threshold. Orange: it fails at its calibrated 5% threshold. Blue otherwise, deepening as p falls towards 0.05. Grey outline: no test.

**check_panel_grid.png.** The 355 exploratory posterior predictive checks, one grid for each family of statistics. Counts left out: each count against its leave-one-out predictive distribution. Arm: each arm's statistics. Against control: each treated arm against its experiment's untreated arm. Between nets: two treated arms of different types in the same trial and of the same net age. Aged vs new: aged against new nets of the same product. Rows: all sites, or one level of a grouping of the arms. Columns: the outcome tested; Success: feeding success, the mosquitoes that fed and survived per hut-night. Cells as in `check_panel_primary.png`, except that failing cells run from orange at the calibrated 5% threshold to red at the primary tests' familywise threshold, shown for scale only. Grey outline: no exploratory test.

## Methods: presenting the fitted model

We show the fitted model against the data in two ways. In the fit figures, each trial arm is plotted at its observed proportion of mosquitoes dead (24 h or 72 h after collection) and at the posterior mean of its population's bioassay mortality, the mortality of that population in WHO discriminating-dose bioassays. Vertical lines are Jeffreys 95% intervals of the observed proportion; horizontal lines are 95% credible intervals of bioassay mortality; point area is proportional to the number of mosquitoes caught. Populations with their own bioassays are shown filled; those without, whose bioassay mortality is estimated from the IR cube and nearby bioassays only, are open. Curves and bands are posterior means and 95% credible intervals of hut mortality for a typical trial, with site, trial and arm effects set to zero and background mortality included. For aged nets, arms are pooled by trial, product and age, and curves are drawn at 14% bioassay mortality, the median of the trials that tested aged nets. Each net type's curve averages the proportion killed over its products, weighted by their shares among the nets of that type in the Demographic and Health Surveys and Malaria Indicator Surveys of 2017–2022; products without hut trials take their effect from its fitted distribution.

The population-deviation figures separate the two sources of scatter about the curves. For each arm, an ellipse shows the 30% region of a normal approximation to the joint posterior of the population's bioassay mortality and the arm's expected hut mortality, including all site, trial and arm effects. A solid line joins the arm's sample values (the observed proportion dead, at the pooled proportion dead in the population's own bioassays) to the ellipse centre; it reflects sampling variation, overdispersion and the estimation of bioassay mortality. A dashed line joins the ellipse centre to the typical-trial mortality at that population's bioassay mortality, averaged over its posterior; it reflects the trial's own effects.

The behaviour figures show what the model implies, without data: the proportion of mosquitoes entering a hut that a net kills by 72 h, excluding background mortality, against bioassay mortality for new nets and against net age at 50% bioassay mortality. Below each, the posterior mean killing hazards are stacked by active ingredient:
- **pyrethroid:** at the level of a pyrethroid-only net;
- **additional pyrethroid (in PBO nets):** the part of a PBO net's pyrethroid hazard beyond that level, (`ℓ_B` − 1) times it, a difference in the pyrethroid's effect in that net type (concentration, bioavailability or design), not an extra chemical;
- **PBO:** a share of the pyrethroid killing lost to resistance, estimated separately for West and Central Africa and for East Africa;
- **chlorfenapyr:** which does not depend on resistance.

Each hazard halves over its own estimated half-life as nets age; the proportion killed is one minus the exponential of minus the total hazard.

The net-composition figures divide a mosquito's attempts to feed under a new net between the outcomes that malariasimulation distinguishes, from the probabilities of the hazard model's section "Probabilities that a net kills, repels or allows feeding": fed successfully (sₙ₀); entered and survived but blocked from feeding; repelled from entering; and entered and killed (dₙ₀). The middle and bottom rows show the expected outcomes conditional on the share of attempts that fail, 1 − sₙ₀, being at its pointwise 97.5% or 2.5% quantile: at each bioassay mortality or age, each outcome is a weighted mean over the posterior draws ranked by 1 − sₙ₀, with Gaussian weights on the rank centred on that quantile (standard deviation 0.01 on the rank scale from 0 to 1).

The prior-against-posterior figures label each parameter with its name in the code (`analysis/hut_model/model/hut_model.R`). The names map to the symbols of the hazard model's supplementary methods as follows.

| Code name | Symbol | Parameter |
|---|---|---|
| `mu`, `beta` | $\mu_r$, $\beta_r$ | regional level in 2015 and change per decade of logit bioassay survival |
| `m` | $\xi_i$ | deviation of pyrethroid $i$ from deltamethrin |
| `sigma_a`, `sigma_g`, `sigma_c`, `sigma_d` | $\sigma_a$, $\sigma_g$, $\sigma_c$, $\sigma_d$ | standard deviations of the sites' levels and changes, the trial populations and the nearby bioassays' locations |
| `alpha` | $\alpha$ | log background hazard of death |
| `sigma_0`, `sigma_eps0` | $\sigma_0$, $\sigma_{\varepsilon 0}$ | site and trial standard deviations of the background hazard |
| `rho_h` | $\rho_h$ | intra-class correlation of the deaths |
| `beta_f`, `gamma_f` | $\beta^{24}_t$, $\gamma^{24}_t$ | logit share of deaths within 24 hours, and its change per year of use |
| `sigma_f`, `mu_f` | $\sigma_{\varepsilon 24}$, $\mu_{24}$ | trial standard deviation and era difference of that share |
| `sigma_x`, `sigma_epsx`, `mu_x` | $\sigma_x$, $\sigma_{\varepsilon x}$, $\mu_x$ | site and trial standard deviations and era difference of log exposure |
| `sigma_nu`, `nu` | $\sigma_\nu$, $\nu_p$ | standard deviation and values of the products' log effectiveness |
| `c_spl` | $\eta_l$ | spline coefficients of the log pyrethroid hazard |
| `T_half` | $T_{\mathrm{pyr}}$, $T_{\mathrm{PBO}}$, $T_{\mathrm{chl}}$ | half-lives |
| `eta_chl` | $\lambda^{\mathrm{chl}}$ | chlorfenapyr hazard |
| `ell_B` | $\ell_B$ | pyrethroid level of PBO nets |
| `phi`, `delta_E`, `phi_E` | $\phi$, $\delta_{\mathrm{E}}$, $\phi_{\mathrm{E}}$ | PBO share in West and Central Africa, the East's deviation, and the East's share |
| `lr_main` | $\chi_{\mathrm{feed}}$, $\chi_{\mathrm{enter}}$, $\chi_{\mathrm{E}}$, $\chi_{\mathrm{funestus}}$ | effects on the log resistance scaling |
| `lam_fed`, `lam_fed_c` | $\theta_f$, $\theta_{fc}$ | scalings of the insecticide doses to feeding |
| `zeta_fc` | $\zeta_f$, $\zeta_{fc}$ | powers of the doses on feeding |
| `alpha_f` | $\alpha_{f,h}$ | log baseline hazard of failing to feed |
| `sigma_0f`, `sigma_eps0f` | $\sigma_{f0}$, $\sigma_{\varepsilon f}$ | site and trial standard deviations of that hazard |
| `rho_fed` | $\rho_{f,h}$ | intra-class correlation of feeding |
| `lam_det`, `lam_det_c` | $\theta_d$, $\theta_{dc}$ | scalings of the insecticide doses to entry |
| `zeta_dc` | $\zeta_d$, $\zeta_{dc}$ | powers of the doses on entry |
| `mu_c0` | $\mu_c$ | log mosquitoes entering per hut-night with an untreated net |
| `sigma_c0`, `sigma_cs`, `sigma_ct` | $\sigma_{cb}$, $\sigma_{cs}$, $\sigma_{ct}$ | experiment, site and trial standard deviations of entry |
| `isp_det` | $\varphi_e^{-1/2}$ | inverse square root of the negative binomial overdispersion |
