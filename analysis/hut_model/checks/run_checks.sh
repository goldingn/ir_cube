#!/bin/bash
# The post-fit analyses of the final hut model, in order: leave-one-out PITs (PSIS, then integrated where Pareto k > 0.7),
# the check panel and its figures, prior against posterior, the supplement figures, and the k-form comparison. Run from
# the repository root; outputs in HUT_OUT (paths.R). The R jobs run in a memory-capped scope; the check panel takes
# about 30 minutes with CORES=4.
#   bash analysis/hut_model/checks/run_checks.sh
set -eu
C=analysis/hut_model/checks
run() { systemd-run --user --scope -q -p MemoryMax=${MEM:-6G} -p CPUQuota=${CPU:-300%} Rscript "$C/$1"; }
for s in psis_pit.R loo_integrated.R check_panel.R plot_check_panel.R plot_prior_post.R plot_fit.R plot_net_composition.R \
         kform_evidence.R plot_kform_panels.R; do
  echo "=== $s"; run "$s"
done
