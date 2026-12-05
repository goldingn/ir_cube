Scoping a rerun of MINT-style simulations with new net-efficacy curves (30 Nov 2026).
Findings were reported in the chat; this folder holds the scripts and raw outputs.

install_pkgs.sh            how malariasimulation 3.0.1, cali 1.0.8, malariasimple 0.1.0 etc. were
                           installed into the user library (not install.packages: bspm goes to apt)
bench_common.R             MINT-like malariasimulation setup used by the benchmarks
bench_malsim.R             one 9-year run vs shared burn-in + branches (10k people)
bench_scale.R              seconds per simulated year by population and EIR
bench_cali.R               one cali calibration (model runs, seconds)
bench_simple.R             malariasimple timing; single-species malariasimulation comparison (50k)
compare_simple.R           cases with/without nets in the two models (bench_simple_comparison.csv)
bench_species.R            three-species malariasimulation, same setting (50k)
bench_crn.R                per-replicate noise with and without common random numbers (10k, 4 reps)
mint_calibration_timing.R  MINT v2's published prevalence series against the nominal prevalence
design_cost.R              CPU-hour estimates from the benchmark rates
*_results.csv, *.rds       benchmark outputs; logs/ holds the run logs (/usr/bin/time -v)
repos/                     shallow clones of the public repos read (mrc-ide, CosmoNaught)
tarballs/                  source tarballs installed
