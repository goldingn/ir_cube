#!/bin/bash
# The post-fit analyses of the hut model, in order. For each fit in FITS (default: the final model and the five k-form
# fits): the simulator's validation, leave-one-out PITs (PSIS, then integrated where Pareto k > 0.7), the check panel
# and its figures. Then, unless FIGURES=0, for the final model: prior against posterior, the supplement figures, and the
# k-form comparison. Run from the repository root; outputs in HUT_OUT (paths.R). The R jobs run in a memory-capped
# scope; the checks of the final model take about 40 minutes with CORES=4.
#   bash analysis/hut_model/checks/run_checks.sh           (e.g. FITS=final FIGURES=0 bash ... for the final model's checks)
set -eu
H=analysis/hut_model
run() { systemd-run --user --scope -q -p MemoryMax=${MEM:-6G} -p CPUQuota=${CPU:-300%} Rscript "$H/$1"; }
for f in ${FITS:-final kform_spline kform_linear kform_churcher_fixed kform_churcher_refit kform_nash_logistic}; do
  export FIT=$f
  for s in checks/check_sim.R checks/psis_pit.R checks/loo_integrated.R checks/check_panel.R checks/plot_check_panel.R; do
    echo "=== $f: $s"; run "$s"
  done
done
unset FIT
if [ "${FIGURES:-1}" = 1 ]; then
  for s in checks/plot_prior_post.R checks/plot_fit.R checks/plot_net_composition.R model/kform_evidence.R checks/plot_kform_panels.R; do
    echo "=== $s"; run "$s"
  done
fi
