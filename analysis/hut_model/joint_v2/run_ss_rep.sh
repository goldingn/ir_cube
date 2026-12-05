#!/bin/bash
# Replicate stepping-stone runs (another seed, ml/ss_v2_rep.csv) for the models whose weights or Bayes factors
# are close, after the denominator batch
cd "$(dirname "$0")"
while pgrep -f "run_ss[.]sh|run_den[.]sh" > /dev/null; do sleep 30; done
run() {
  echo "$(date '+%H:%M') start $*"
  Rscript ss_run.R "$@" > "ml/log_ssrep_$1_$2_$3.txt" 2>&1
  echo "$(date '+%H:%M') done (exit $?)"
}
for s in D E F; do run joint loglogistic "$s" 12 1200 ss_v2_rep.csv base 4049; done
for s in E F B C D; do run joint logistic "$s" 12 1200 ss_v2_rep.csv base 4049; done
echo "$(date '+%H:%M') REP DONE"
