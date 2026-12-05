#!/bin/bash
# Sensitivity (after run_all_v2.sh): scenario F, both forms, without the 24 h-comparator trials
cd "$(dirname "$0")"
while pgrep -f "run_all_v2.sh" > /dev/null; do sleep 30; done
for form in loglogistic logistic; do
  echo "$(date '+%H:%M') start F no24h $form"
  Rscript ml_run_v2.R joint "$form" F 1 base 9000 1 ml_v2_no24h.csv no24h > "ml/log_sens_${form}_F_no24h.txt" 2>&1
  echo "$(date '+%H:%M') done (exit $?)"
done
echo "$(date '+%H:%M') SENS DONE"
