#!/bin/bash
# post-fit battery for one behavioural fit: behavioural PITs, tests, figures, parameter table, dn0 comparison, and the
# mortality residual checks (pit_hist.R at 6 seeds + pit_cov_seed.R) to compare with the main fit's verdicts.
#   bash run_post.sh <fit>
set -u
FIT="$1"
export HUT_DIR=$(cd "$(dirname "$0")/../.." && pwd)   # code from this repository; outputs in HUT_OUT (paths.R)
R=$HUT_DIR/feeding/R; SVC=$HUT_DIR/share_v1
echo "=== pit_beh"; Rscript "$R/pit_beh.R" "$FIT"
echo "=== pit_beh_tests"; Rscript "$R/pit_beh_tests.R" "$FIT"
echo "=== plot_fed_obs_pred"; Rscript "$R/plot_fed_obs_pred.R" "$FIT"
echo "=== compare_params"; Rscript "$R/compare_params.R" "$FIT"
echo "=== dn0_compare"; Rscript "$R/dn0_compare.R" "$FIT"
echo "=== pit_hist"; Rscript "$R/pit_hist.R" "$FIT"
for s in 11 12 13 14 15; do SEED=$s Rscript "$R/pit_hist.R" "$FIT" > /dev/null; done
echo "=== pit_cov_seed"; Rscript "$R/pit_cov_seed.R" "$FIT"
for s in 11 12 13 14 15; do Rscript "$R/pit_cov_seed.R" "$FIT" "_s$s"; done
echo DONE
