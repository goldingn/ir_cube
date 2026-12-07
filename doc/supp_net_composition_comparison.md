# Supplementary methods: net composition compared with Nash et al. (2021) (draft text)

Draft text for `doc/supp.qmd`: how the rows of `figures/hut_model/net_composition_vs_nash.png` are built. The figure is made by `analysis/hut_model/checks/plot_net_composition_nash.R`; its caption is in `doc/supp_hut_model_figures.md`.

## Classes

Both parts of the figure divide a mosquito's attempts to feed on a person under a net into malariasimulation's three classes: fed (sₙ), repelled (rₙ) and killed (dₙ), with sₙ = 1 − rₙ − dₙ. They are stacked from the top: repelled, killed, fed.

Each part has two rows. The first comes from our hazard model, the second from Nash et al. (2021). The columns are pyrethroid-only, pyrethroid-PBO and dual-AI nets; Nash et al.'s pyrethroid-pyrrole net is in the dual-AI column. The hazard model's PBO net fills the areas with the PBO share and resistance scalings of East Africa; the dashed lines are its boundaries with those of West and Central Africa.

## Against bioassay survival

The top part shows new nets against bioassay survival, 1 − k.

**Hazard model.** New nets in East African huts at a typical site and trial (exposure 1; site, trial and arm effects zero), with the resistance scalings of the *An. gambiae* complex. Each net type's probabilities are averaged over its products with survey weights, as in the other hazard-model figures, and the row shows their posterior mean. The classes follow Churcher et al.'s construction on hut-scale probabilities, which Nash et al. used for their Fig. 1. A mosquito enters with probability p^enter, the entry relative to an untreated net ("Probabilities that a net kills, repels or allows feeding", hazard model). Among the mosquitoes that enter, hut mortality by 72 hours, background deaths included, is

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

**Nash et al.** The pointwise medians plotted in Nash et al.'s Fig. 1 (`analysis/hut_model/data/nash/nash_fig1_stack_medians.csv`). Their deterred and repelled classes are summed into repelled.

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

**Nash et al. & malariasimulation.** Nash et al.'s parameter tables (`analysis/hut_model/data/nash/pyrethroid_only_nets.csv`, `pyrethroid_pbo_nets.csv` and `pyrethroid_pyrrole_nets.csv`), at bioassay mortality 0.5: the medians of dₙ₀, rₙ₀ and the half-life of insecticidal decay, H (years). γₙ = 365 H days, as MINT passes it to malariasimulation, and rₙₘ = 0.24. γₙ is a mean lifetime, so this decay has a half-life of H log 2 years, not H.
