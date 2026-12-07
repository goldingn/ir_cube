# Churcher et al. (2024) net parameter tables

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
