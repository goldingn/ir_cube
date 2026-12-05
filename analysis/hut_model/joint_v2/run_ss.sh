#!/bin/bash
# Stepping-stone conditional marginal likelihoods (ss_run.R), one model at a time (4 chains), after the
# bridge batch and the sensitivity runs: T = 12 powers, 1200 iterations each (600 warmup)
cd "$(dirname "$0")"
while pgrep -f "run_all_v2.sh|run_sens.sh" > /dev/null; do sleep 30; done
run() {
  echo "$(date '+%H:%M') start $*"
  Rscript ss_run.R "$@" > "ml/log_ss_$1_$2_$3.txt" 2>&1
  echo "$(date '+%H:%M') done (exit $?)"
}
run churcher - - 12 1200 ss_v2.csv
for s in F D E B C; do run joint loglogistic "$s" 12 1200 ss_v2.csv; done
for s in F D E B C; do run joint logistic "$s" 12 1200 ss_v2.csv; done
echo "$(date '+%H:%M') SS DONE"
