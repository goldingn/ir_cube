#!/bin/bash
# The post-fit analyses of the final hut model, in order: leave-one-out PITs (PSIS, then integrated where Pareto k > 0.7),
# the check panel and its figures, prior against posterior, the supplement figures (the comparison with Nash et al.
# after the East's net draws, simulation/net_draws.R east, which run_fig5.sh also makes), and the k-form comparison.
# Run from the repository root; outputs in HUT_OUT (paths.R). The R jobs run in a memory-capped scope; the check panel
# takes about 30 minutes with CORES=4.
#   bash analysis/hut_model/checks/run_checks.sh
set -eu
H=analysis/hut_model
run() { systemd-run --user --scope -q -p MemoryMax=${MEM:-6G} -p CPUQuota=${CPU:-300%} Rscript "$H/$1" "${@:2}"; }
for s in checks/psis_pit.R checks/loo_integrated.R checks/check_panel.R checks/plot_check_panel.R checks/plot_prior_post.R \
         checks/plot_fit.R checks/plot_net_composition.R "simulation/net_draws.R east" \
         checks/plot_net_composition_nash.R model/kform_evidence.R checks/plot_kform_panels.R; do
  echo "=== $s"; run $s   # word splitting passes a script's arguments
done
