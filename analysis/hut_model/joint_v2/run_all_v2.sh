#!/bin/bash
# All joint_v2 marginal-likelihood runs, one at a time (4 chains each): every scenario and form with the
# dual-AI arms (posterior draws saved), the denominators without them, then Churcher's independent model.
# 32,000 draws, 5 bridge-sampling repetitions. Runs already in ml/ml_v2.csv are skipped
cd "$(dirname "$0")"
done_already() {
  [ -f ml/ml_v2.csv ] && Rscript -e 'r <- read.csv("ml/ml_v2.csv", colClasses = "character"); a <- commandArgs(TRUE); quit(status = as.integer(!any(r$model == a[1] & r$form == a[2] & r$scenario == a[3] & r$use_dual == a[4] & r$prior == a[5])))' "$@" 2>/dev/null
}
run() {
  local scen="$3"; [ "$1" = churcher ] && scen=Churcher
  local f="$2"; [ "$1" = churcher ] && f=-
  if done_already "$1" "$f" "$scen" "$4" "$5"; then echo "$(date '+%H:%M') skip $*"; return; fi
  echo "$(date '+%H:%M') start $*"
  Rscript ml_run_v2.R "$@" > "ml/log_$1_$2_$3_$4_$5.txt" 2>&1
  echo "$(date '+%H:%M') done (exit $?)"
}
for form in loglogistic logistic; do for s in F B C D E; do run joint "$form" "$s" 1 base 9000 5 ml_v2.csv; done; done
for form in loglogistic logistic; do run joint "$form" F 0 base 9000 5 ml_v2.csv; done
for u in 1 0; do run churcher - - "$u" base 9000 5 ml_v2.csv; done
echo "$(date '+%H:%M') ALL DONE"
