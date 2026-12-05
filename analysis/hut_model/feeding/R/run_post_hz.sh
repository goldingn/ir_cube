#!/bin/bash
# feedhz post-fit: the feeding battery (run_post.sh), the standard share_v1 mortality plots, the 3-way parameter table
# and the verdict comparison. bash run_post_hz.sh <fit>
FIT="$1"
export HUT_DIR=$(cd "$(dirname "$0")/../.." && pwd)   # code from this repository; outputs in HUT_OUT (paths.R)
R=$HUT_DIR/feeding/R; SVC=$HUT_DIR/share_v1
bash "$R/run_post.sh" "$FIT"
echo "=== share_v1 pit_hist"; Rscript "$SVC/pit_hist.R" "$FIT" > /dev/null
echo "=== share_v1 pit_covariates"; Rscript "$SVC/pit_covariates.R" "$FIT" | tail -5
echo "=== share_v1 plot_net_types_cond RESID=1"; RESID=1 Rscript "$SVC/plot_net_types_cond.R" "$FIT" > /dev/null 2>&1; echo "exit $?"
echo "=== params"; Rscript "$R/compare_params.R" f3a_splPDENL_v7_feedsplit "$FIT"
echo "=== verdicts"; Rscript "$R/compare_verdicts.R" f3a_splPDENL_v7_feedsplit "$FIT"
echo DONE
