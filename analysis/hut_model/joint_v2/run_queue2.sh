#!/bin/bash
# After the running replicate (log-logistic D): the form-comparison stepping stones (form_ss_run.R), then the
# remaining replicate stepping stones (another seed, ml/ss_v2_rep.csv), one fit at a time
cd "$(dirname "$0")"
while pgrep -f "ss_run[.]R" > /dev/null; do sleep 20; done
echo "$(date '+%H:%M') replicate log-logistic D finished"
for form in loglogistic logistic; do
  echo "$(date '+%H:%M') start form ss $form"
  Rscript form_ss_run.R "$form" 20 1200 > "ml/log_form_ss_${form}.txt" 2>&1
  echo "$(date '+%H:%M') done (exit $?)"
done
run() {
  echo "$(date '+%H:%M') start $*"
  Rscript ss_run.R "$@" > "ml/log_ssrep_$1_$2_$3.txt" 2>&1
  echo "$(date '+%H:%M') done (exit $?)"
}
for s in E F; do run joint loglogistic "$s" 12 1200 ss_v2_rep.csv base 4049; done
for s in E F C B D; do run joint logistic "$s" 12 1200 ss_v2_rep.csv base 4049; done
echo "$(date '+%H:%M') QUEUE2 DONE"
