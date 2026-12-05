#!/bin/bash
# Denominators p(y1, rest | form) without the prior-only dual-AI parameters ("reduced"), two bridge methods
# (normal, warp3) with different seeds, after the stepping-stone batch
cd "$(dirname "$0")"
while pgrep -f "run_ss[.]sh" > /dev/null; do sleep 30; done
for form in loglogistic logistic; do
  for m in "normal 11" "warp3 12"; do
    set -- $m
    echo "$(date '+%H:%M') start den reduced $form $1 seed $2"
    Rscript ml_run_v2.R joint "$form" F 0 base 9000 5 ml_v2_den.csv base "$1" "$2" reduced > "ml/log_den_${form}_$1.txt" 2>&1
    echo "$(date '+%H:%M') done (exit $?)"
  done
done
echo "$(date '+%H:%M') DEN DONE"
