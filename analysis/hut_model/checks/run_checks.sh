#!/bin/bash
# The post-fit analyses of the final hut model, in order: leave-one-out PITs (PSIS, then integrated where Pareto k > 0.7),
# the check panel and its figures, prior against posterior, the supplement figures (the comparison with Churcher et
# al. (2024) after the East's net draws, simulation/net_draws.R east, which the simulations' design also needs), and
# the k-form comparison.
# Run from the repository root (paths.R), with HUT_OUT set: figures in figures/hut_model, statistics and each script's
# log in outputs/hut_model, large outputs and the tables the steps pass on in HUT_OUT. The R jobs run in a
# memory-capped scope; the check panel takes about 30 minutes with CORES=4.
#   bash analysis/hut_model/checks/run_checks.sh
set -euo pipefail
H=analysis/hut_model; LOGS=outputs/hut_model; mkdir -p "$LOGS"
run() { systemd-run --user --scope -q -p MemoryMax=${MEM:-6G} -p CPUQuota=${CPU:-300%} Rscript "$H/$1" "${@:2}"; }
for s in checks/psis_pit.R checks/loo_integrated.R checks/check_panel.R checks/plot_check_panel.R checks/plot_prior_post.R \
         checks/plot_fit.R checks/plot_net_composition.R "simulation/net_draws.R east" \
         checks/plot_net_composition_churcher.R model/kform_evidence.R checks/plot_kform_panels.R; do
  echo "=== $s"; f=${s%% *}; f=${f##*/}
  run $s 2>&1 | tee "$LOGS/${f%.R}.log"   # word splitting passes a script's arguments
done
