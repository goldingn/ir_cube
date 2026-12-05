#!/bin/bash
# post-fit battery for a reg_res 2 behavioural fit (feedpw3ro, feedro): behavioural PITs, tests and figures; mortality
# residual checks (pit_hist.R at 6 seeds + pit_cov_seed.R) and the share_v1 figures (pit_covariates, fit_resid); verdicts
# against the main fit and the comparison fits; parameter table; rho_or; regional exposure effects and residuals.
#   bash run_post_ro.sh <fit> <comparison fit> ...
set -u
FIT="$1"; shift
export HUT_DIR=$(cd "$(dirname "$0")/../.." && pwd)   # code from this repository; outputs in HUT_OUT (paths.R)
R=$HUT_DIR/feeding/R; SVC=$HUT_DIR/share_v1
echo "=== pit_beh"; Rscript "$R/pit_beh.R" "$FIT"
echo "=== pit_beh_tests"; Rscript "$R/pit_beh_tests.R" "$FIT"
echo "=== plot_fed_obs_pred"; Rscript "$R/plot_fed_obs_pred.R" "$FIT"
echo "=== pit_hist"; Rscript "$R/pit_hist.R" "$FIT"
for s in 11 12 13 14 15; do SEED=$s Rscript "$R/pit_hist.R" "$FIT" > /dev/null; done
echo "=== pit_cov_seed"; Rscript "$R/pit_cov_seed.R" "$FIT"
for s in 11 12 13 14 15; do Rscript "$R/pit_cov_seed.R" "$FIT" "_s$s"; done
echo "=== share_v1"; Rscript "$SVC/pit_hist.R" "$FIT" > /dev/null; Rscript "$SVC/pit_covariates.R" "$FIT" 2>/dev/null | tail -3
RESID=1 Rscript "$SVC/plot_net_types_cond.R" "$FIT" > /dev/null 2>&1; echo "plot exit $?"
echo "=== verdicts"; Rscript "$R/compare_verdicts.R" "$@" "$FIT"
echo "=== params"; Rscript "$R/compare_params.R" "$@" "$FIT"
echo "=== rho_or"; Rscript "$R/rho_or.R" "$FIT"
echo "=== region_re"; Rscript "$R/region_re.R" f3a_splPDENL_v7 "$@" "$FIT"
echo "=== region_resid"; Rscript "$R/region_resid_plot.R" "$FIT"
echo DONE
