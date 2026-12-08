# Churcher et al. (2024): net parameter tables and outcome stacks

The parameters Churcher et al. (2024) give malariasimulation for each net type, by pyrethroid resistance (1 − bioassay
mortality, 0 to 1 by 0.01): `dn0` and `rn0`, a new net's probabilities of killing and repelling a mosquito attempting to
feed, and `gamman`, the mean lifetime of the net's insecticidal effect in years (half-life / log 2).

- `pyrethroid_only_nets.csv`: appendix 3 (`mmc3.csv`)
- `pyrethroid_pbo_nets.csv`: appendix 4 (`mmc4.csv`)
- `pyrethroid_pyrrole_nets.csv`: appendix 5 (`mmc5.csv`)

Unchanged copies of the published supplementary files of Churcher TS, Stopard IJ, Hamlet A, et al. The epidemiological
benefit of pyrethroid–pyrrole insecticide treated nets against malaria: an individual-based malaria transmission
dynamics modelling study. Lancet Glob Health 2024; 12: e1973–e1983. They are identical to `parameters/*_march2024.csv`
of https://github.com/EllieSherrardSmith/Mosq-Net-Efficacy (commit 057ac81).

`outcome_stack_medians.csv` holds the outcomes of a mosquito's attempt to feed (Fed, Repelled, Deterred, Killed, as
proportions of feeding attempts) against bioassay survival 0-1, by net type: the pointwise medians of the stacks in
Churcher et al.'s Fig. 1B (pyrethroid-pyrrole nets) and appendix 1, Figs S5-S6 (pp 28-29; pyrethroid-only and
pyrethroid-PBO nets). They are the boundaries that their code plots (Mosq-Net-Efficacy, "R code/Fig 1 LGH v2.R",
`rand_draws()`, with their parameter draws, `set.seed(1)`), recorded from its `polygon()` calls by the script
`nash_replicate/scripts/nash_fig1_panels.R` of the hut-model analysis on branch `epi-impact` of this repository
(commit 01f21d8). `R/fig_hut_net_composition.R` reads both kinds of file, and `R/net_sim_functions.R` (`churcher_net()`) the
parameter tables.
