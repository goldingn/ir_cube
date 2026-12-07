# Supplementary methods: net composition compared with Churcher et al. (2024) (draft text)

Draft text for `doc/supp.qmd`: how the rows of `figures/hut_model/net_composition_vs_churcher.png` are built. The figure is made by `analysis/hut_model/checks/plot_net_composition_churcher.R`; its caption is in `doc/supp_hut_model_figures.md`.

## Classes

Both parts of the figure divide a mosquito's attempts to feed on a person under a net into malariasimulation's three classes: fed (sₙ), repelled (rₙ) and killed (dₙ), with sₙ = 1 − rₙ − dₙ (Griffin et al. 2010; Churcher et al. 2024). They are stacked from the top: repelled, killed, fed.

Each part has two rows. The first comes from our hazard model, the second from Churcher et al. (2024). The columns are pyrethroid-only, pyrethroid-PBO and dual-AI nets; Churcher et al.'s pyrethroid-pyrrole net is in the dual-AI column. The hazard model's PBO net fills the areas with the PBO share and resistance scalings of East Africa; the dashed lines are its boundaries with those of West and Central Africa.

## Against bioassay survival

The top part shows new nets against bioassay survival, 1 − k.

**Hazard model.** New nets in East African huts at a typical site and trial (exposure 1; site, trial and arm effects zero), with the resistance scalings of the *An. gambiae* complex. Each net type's probabilities are averaged over its products with survey weights, as in the other hazard-model figures, and the row shows their posterior mean. The classes follow the construction of Churcher et al. (2024; appendix 1, eqs S18–S22) on hut-scale probabilities, which they used for their Fig. 1B. A mosquito enters with probability p^enter, the entry relative to an untreated net ("Probabilities that a net kills, repels or allows feeding", hazard model). Among the mosquitoes that enter, hut mortality by 72 hours, background deaths included, is

$$
m^{\text{hut}} = 1 - e^{-\lambda^{0}_{\mathrm{kill}}}\, p^{\text{survive-insecticide}}
$$

and the share that feed and survive is

$$
p^{\text{fed-survived}} = e^{-\lambda^{0}_{\mathrm{kill}}}\, p^{\text{survive-insecticide}}\; e^{-\lambda^{0}_{\mathrm{feed}}}\, p^{\text{feed-insecticide}}
$$

where λ⁰_kill and λ⁰_feed are the baseline hazards of background death and of failing to feed in East African huts at a typical site. Then

$$
s_{n} = p^{\text{enter}} p^{\text{fed-survived}}, \qquad d_{n} = p^{\text{enter}} m^{\text{hut}}, \qquad r_{n} = \left(1 - p^{\text{enter}}\right) + p^{\text{enter}} \left(1 - p^{\text{fed-survived}} - m^{\text{hut}}\right)
$$

Repelled thus joins the mosquitoes deterred from entering and those that entered and left alive without feeding. Killed includes background deaths. The probabilities are not scaled by p^succeed-no-net.

**Churcher et al. (2024).** The pointwise medians plotted in their Fig. 1B (pyrethroid-pyrrole nets) and appendix 1, Figs S5–S6 (pyrethroid-only and pyrethroid-PBO nets), from their code (`analysis/hut_model/data/churcher2024/outcome_stack_medians.csv`). Their deterred and repelled classes are summed into repelled.

## Against net age

The bottom part shows nets against age at bioassay mortality k = 50%, in malariasimulation's probabilities relative to an attempt without a net. A net of age a (days) kills and repels with probabilities

$$
d_{n}(a) = d_{n0}\, e^{-a / \gamma_{n}}
$$

$$
r_{n}(a) = \left(r_{n0} - r_{nm}\right) e^{-a / \gamma_{n}} + r_{nm}
$$

and the mosquito feeds and survives with probability sₙ(a) = 1 − rₙ(a) − dₙ(a). Here dₙ₀ and rₙ₀ are a new net's killing and repelling, γₙ is the mean lifetime of its insecticide (days), and rₙₘ is the repelling the net decays to. Killing decays to zero and repelling to rₙₘ.

**Hazard model.** The nets as simulated: dₙ₀, rₙ₀, γₙ and rₙₘ of each net type in the 200 posterior draws of the simulations for East African settings (`analysis/hut_model/simulation/net_draws.R`; Supplementary methods, transmission simulations, "Insecticidal decay"). For each draw, γₙ and rₙₘ were fitted together to the hazard model's decay of killing and repelling, so rₙₘ is each net type's own end point. The row shows the mean over the draws.

**Churcher et al. (2024) & malariasimulation.** Churcher et al.'s parameter tables (their appendices 3–5; `analysis/hut_model/data/churcher2024/pyrethroid_only_nets.csv`, `pyrethroid_pbo_nets.csv` and `pyrethroid_pyrrole_nets.csv`), at pyrethroid resistance 0.5. Their resistance is bioassay survival, 1 − k, so this is bioassay mortality 50%. The tables give dₙ₀, rₙ₀ and the mean lifetime of insecticidal decay, G (years), which is the half-life divided by log 2. γₙ = 365 G days. rₙₘ = 0.24 (Churcher et al. 2024, appendix 1 p 11, following Griffin et al. 2010).
