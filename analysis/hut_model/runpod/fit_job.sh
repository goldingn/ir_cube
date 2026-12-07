#!/usr/bin/env bash
# A job of hut-model fits on a RunPod pod, packaged by model/launch_runpod.sh, which copies this file into the job
# folder as job.sh (pod_run.sh runs it there). Runs each R task of tasks.txt (model/fit.R <fit>, or
# model/stepping_stones.R <fit> <k>), one R process each, WORKERS at a time (default one per 3 vCPUs: greta's 4 chains
# use about 2.4 cores), then sums the stepping-stone rungs of each fit in ml_fits.txt. Logs in logs/, failed tasks in
# failures.txt. HUT_DIR and HUT_OUT are the job folder's.
set -u
export HUT_DIR=$PWD/code/analysis/hut_model HUT_OUT=$PWD
mkdir -p logs; rm -f failures.txt
Rscript -e 'stopifnot(requireNamespace("greta"), requireNamespace("posterior")); source("code/R/greta_setup.R"); start_greta(1)' \
  > logs/setup.log 2>&1 || exit 1
workers=${WORKERS:-$(( ${RUNPOD_CPU_COUNT:-$(nproc)} / 3 ))}; [ "$workers" -ge 1 ] || workers=1
echo "$(date -u '+%F %T UTC') $(wc -l < tasks.txt) tasks, $workers at a time"
xargs -P "$workers" -L 1 sh -c 'log=logs/$(basename "$0" .R)_$(echo "$@" | tr " " _).log
  Rscript "$HUT_DIR/$0" "$@" > "$log" 2>&1 || echo "FAILED $0 $*" >> failures.txt' < tasks.txt
while read -r fit; do
  Rscript "$HUT_DIR/model/stepping_stones.R" "$fit" > "logs/stepping_stones_$fit.log" 2>&1 || echo "FAILED sum $fit" >> failures.txt
done < ml_fits.txt
echo "$(date -u '+%F %T UTC') done"
[ ! -e failures.txt ] || { cat failures.txt; exit 1; }
