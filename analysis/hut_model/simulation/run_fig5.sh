#!/usr/bin/env bash
# Fig. 5 from the simulations and the final hut-model fit, end to end: the emulator of the simulations (emulator.R),
# each region's net draws (net_draws.R) and effectiveness curves (curves.R), the ratio panel's data (ratio_panel.R),
# the two Fig. 5 figures (R/fig_ento_epi_impact.R) and the sensitivity tornado (tornado.R). Needs the simulations in
# <HUT_OUT>/sim (design.R, run_burn_in.R; runpod/) and Fig. 5's caches in temporary/ (R/fig_ento_epi_impact.R
# computes them if missing: 6 h and 23 GB, with OpenBLAS preloaded as for R/two_stage_maps.R).
#   bash analysis/hut_model/simulation/run_fig5.sh   (from the repository root; logs in <HUT_OUT>/logs)
set -euo pipefail
code=analysis/hut_model/simulation
logs=${HUT_OUT:-$HOME/ir_cube_checks/hut_model_final}/logs
mkdir -p "$logs"
run() { systemd-run --user --scope -q -p MemoryMax=10G -p CPUQuota=400% "$@"; }
run Rscript $code/emulator.R > "$logs/fig5_emulator.log" 2>&1
for region in east west; do
  run Rscript $code/net_draws.R $region > "$logs/fig5_net_draws_$region.log" 2>&1
  run Rscript $code/curves.R $region > "$logs/fig5_curves_$region.log" 2>&1
done
run Rscript $code/ratio_panel.R > "$logs/fig5_ratio_panel.log" 2>&1
run Rscript R/fig_ento_epi_impact.R > "$logs/fig5_render.log" 2>&1
run Rscript $code/tornado.R > "$logs/fig5_tornado.log" 2>&1
echo "done $(date '+%H:%M %Z')"
