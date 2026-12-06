#!/usr/bin/env bash
# Fig. 5 (fifth design) from a hut-model fit, end to end from its net draws (#75, 6 Dec 2026): (1) the net draws with
# the dual-AI net as PermaNet Dual for the tornado (make_net_draws_v5.R, DUAL_PRODUCT), both regions' scalings; (2)
# effectiveness curves and break-even for each region's draw set (curves_v5.R); (3) the ratio panel mixed over regions
# (ratio_panel.R); (4) Fig. 5 (sim-curves worktree, R/fig_ento_epi_impact.R, FIG_MODELS=sim_malariasimulation_v5);
# (5) the tornado (tornado_v5.R, tornado3_plot.R with TORNADO_TAG=_v5). Needs net_draws_<fit>_{E,WC}.csv already.
#   bash analysis/hut_model/fig5_v2/run_fig5_v5.sh <fit>   (from the epi-impact repository root; logs in MINT_OUT/logs)
set -euo pipefail
fit=${1:?fit}
repo=$(pwd); sim_repo=$HOME/Dropbox/github/ir_cube_sim_curves
logs=$HOME/ir_cube_checks/2026-11-30_epi_impact/mint_sim/logs; mkdir -p "$logs"
run() { systemd-run --user --scope -p MemoryMax=10G -p CPUQuota=400% "$@"; }
for r in E WC; do
  FIT=$fit PSI_REGION=$r DUAL_PRODUCT="PermaNet Dual" run Rscript analysis/hut_model/mint_sim/make_net_draws_v5.R > "$logs/net_draws_${fit}_${r}_pnd.log" 2>&1
  SIM=malariasimulation_v5 run Rscript analysis/hut_model/mint_sim/curves_v5.R "${fit}_${r}" > "$logs/curves_${fit}_${r}.log" 2>&1
done
cd "$sim_repo"
SIM=malariasimulation_v5 DRAWS="${fit}_E,${fit}_WC" NAME="${fit}_regions" HUT_DIR="$repo/analysis/hut_model" run Rscript "$repo/analysis/hut_model/fig5_v2/ratio_panel.R" > "$logs/ratio_panel_${fit}.log" 2>&1
FIG_MODELS=sim_malariasimulation_v5 run Rscript R/fig_ento_epi_impact.R > "$logs/fig5_${fit}.log" 2>&1
RENDER_LOG="$logs/fig5_${fit}.log" HUT_DIR="$repo/analysis/hut_model" run Rscript "$repo/analysis/hut_model/fig5_v2/tornado_v5.R" > "$logs/tornado_${fit}.log" 2>&1
echo "DONE $(date +%T)"
