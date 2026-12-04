# Supplementary: hut-model figures (draft captions and methods text)

Draft text for `doc/supp.qmd`. Figures are made by `plot_net_types_cond.R` and `plot_ratio.R` in
`~/ir_cube_checks/2026-11-30_epi_impact/dual_ai/share_v1/` (the main figure set, chosen by Nick on 3 Dec 2026),
written to `share_v1/figures/` as `<name>_<fit>.png`. The fit to use is not final (k form and bioassay data pending).

## Figure captions

**fit_<fit>.png.** Hut mortality of new nets against bioassay mortality at 24 h (A) and 72 h (B), and against net
age at 72 h (C). Lines and bands: typical trial, posterior mean and 95% credible interval. Points: trial arms, with
95% intervals; open points: populations without their own bioassays.

**popdev_<fit>.png.** Deviations of trial arms from the typical trial, new nets, 24 h (top) and 72 h (bottom).
Ellipses: 30% posterior regions of each arm's estimated bioassay and hut mortality.

**resistance_<fit>.png.** Modelled killing by new nets against bioassay mortality: proportion killed by 72 h (A) and
killing hazard by active ingredient (B).

**age_<fit>.png.** Modelled killing against net age at 50% bioassay mortality: proportion killed by 72 h (A) and
killing hazard by active ingredient (B).

**ratio_f3a.png.** Ratio of 72 h killing by new dual-AI to new pyrethroid-only nets against bioassay mortality, for
three forms of the pyrethroid–resistance relationship. Dashed: Churcher et al. (2024).

## Methods: presenting the fitted model

We show the fitted model against the data in two ways. In the fit figures, each trial arm is plotted at its observed
proportion of mosquitoes dead (24 h or 72 h after collection) and at the posterior mean of its population's
bioassay mortality, the mortality of that population in WHO discriminating-dose bioassays. Vertical lines are
Jeffreys 95% intervals of the observed proportion; horizontal lines are 95% credible intervals of bioassay
mortality; point area is proportional to the number of mosquitoes caught. Populations with their own bioassays are
shown filled; those without, whose bioassay mortality is estimated from the IR cube and nearby bioassays only, are
open. Curves and bands are posterior means and 95% credible intervals of hut mortality for a typical trial, with
site, trial and arm effects set to zero and background mortality included. For aged nets, arms are pooled by trial,
product and age, and curves are drawn at 14% bioassay mortality, the median of the trials that tested aged nets.

The population-deviation figures separate the two sources of scatter about the curves. For each arm, an ellipse
shows the 30% region of a normal approximation to the joint posterior of the population's bioassay mortality and
the arm's expected hut mortality, including all site, trial and arm effects. A solid line joins the arm's sample
values (the observed proportion dead, at the pooled proportion dead in the population's own bioassays) to the
ellipse centre; it reflects sampling variation, overdispersion and the estimation of bioassay mortality. A dashed
line joins the ellipse centre to the typical-trial mortality at that population's bioassay mortality, averaged over
its posterior; it reflects the trial's own effects.

The behaviour figures show what the model implies, without data: the proportion of mosquitoes entering a hut that a
net kills by 72 h, excluding background mortality, against bioassay mortality for new nets and against net age at
50% bioassay mortality. Below each, the posterior mean killing hazards are stacked by active ingredient: pyrethroid
at the level of a pyrethroid-only net, the extra pyrethroid in PBO nets, the PBO term (a share of the pyrethroid
killing lost to resistance, estimated separately for West and Central Africa and for East Africa), and chlorfenapyr,
which does not depend on resistance. Each hazard halves over its own estimated half-life as nets age; the proportion
killed is one minus the exponential of minus the total hazard.

To compare with Churcher et al. (2024), we show the ratio of 72 h killing by new dual-AI nets to that by new
pyrethroid-only nets, excluding background mortality, against bioassay mortality, with their relationships at their
posterior medians.
