#!/usr/bin/env bash
# Fig. 5 from the simulations and the final hut-model fit, after the simulations: the emulator of the simulations
# (R/net_sim_emulator.R), each region's effectiveness curves (R/net_sim_curves.R), the decay figure
# (R/fig_epi_impact_net_decay.R), the ratio panel's data (R/net_sim_ratio_panel.R) and the panel with Churcher et al.
# nets (R/fig_epi_impact_ratio_churcher.R), Fig. 5 and the two-map figure (R/fig_ento_epi_impact.R), the sensitivity
# tornado (R/fig_epi_impact_tornado.R) and the maps under its dual-AI decay and Churcher et al. nets items
# (R/fig_epi_impact_sensitivity_maps.R). Needs each region's net draws (R/net_sim_net_draws.R, which
# R/net_sim_design.R also needs, so they run before the simulations), the simulations in <HUT_OUT>/sim
# (R/net_sim_design.R, R/net_sim_run_burn_in.R; on RunPod) and those without nets (R/net_sim_no_nets.R). Each step runs
# in a memory-capped scope. The emulator and curves run with OpenBLAS (OPENBLAS, the library's path; reference BLAS is
# about ten times slower). The figure script reads its caches in temporary/ where they match their inputs, and
# otherwise computes them, which takes 6 h and 23 GB for the draws of the two-stage posterior: so it runs with 26 GB.
# Figures: figures/epi_impact.png (Fig. 5) and figures/epi_impact/; the logs and tables the docs quote:
# outputs/epi_impact/; the large intermediates: <HUT_OUT>/sim and <HUT_OUT>/fig5.
#   bash R/run_fig5.sh   (from the repository root)
set -euo pipefail
logs=outputs/epi_impact
mkdir -p "$logs"
openblas=${OPENBLAS:-$HOME/.local/share/r-miniconda/envs/r-reticulate/lib/libopenblas.so.0}
run() { systemd-run --user --scope -q -p MemoryMax=10G -p CPUQuota=400% "$@"; }
blas() { run env LD_PRELOAD="$openblas" OPENBLAS_NUM_THREADS=4 "$@"; }
blas Rscript R/net_sim_emulator.R > "$logs/fig5_emulator.log" 2>&1
for region in east west; do
  blas Rscript R/net_sim_curves.R $region > "$logs/fig5_curves_$region.log" 2>&1
done
run Rscript R/fig_epi_impact_net_decay.R > "$logs/fig5_net_decay.log" 2>&1
run Rscript R/net_sim_ratio_panel.R > "$logs/fig5_ratio_panel.log" 2>&1
blas Rscript R/fig_epi_impact_ratio_churcher.R > "$logs/fig5_ratio_churcher.log" 2>&1
systemd-run --user --scope -q -p MemoryMax=26G -p CPUQuota=800% \
  env LD_PRELOAD="$openblas" OPENBLAS_NUM_THREADS=8 Rscript R/fig_ento_epi_impact.R > "$logs/fig5_render.log" 2>&1
run Rscript R/fig_epi_impact_tornado.R > "$logs/fig5_tornado.log" 2>&1
run Rscript R/fig_epi_impact_sensitivity_maps.R > "$logs/fig5_sensitivity_maps.log" 2>&1
echo "done $(date '+%H:%M %Z')"
