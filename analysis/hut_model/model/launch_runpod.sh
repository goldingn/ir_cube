#!/usr/bin/env bash
# Package a job of hut-model fits for a RunPod pod and upload it to the network volume RUNPOD_VOLUME (EU-RO-1) as
# s3://<volume>/hut_model/jobs/<job>/: the model code in the repository's layout (code/: paths.R, model/, R/,
# checks/R/mort_ll.R and the repository's R/greta_setup.R) and the named fits' model data (model_data/, from
# HUT_OUT/model_data). On the pod, job.sh runs each fit (fit.R) and, with ML=1 in the environment, each of its 20
# stepping-stone rungs (stepping_stones.R <fit> <k>), one R process each, WORKERS at a time (default one per 3 vCPUs:
# greta's 4 chains use about 2.4 cores), then sums each fit's rungs. HUT_DIR and HUT_OUT are the job folder's.
# Pod start command: bash /workspace/hut_model/pod_run.sh /workspace/hut_model/jobs/<job>. Fetch the results into
# HUT_OUT with runpod/s3.sh sync s3://<volume>/hut_model/jobs/<job>/fits/ (and ml/). DRY=1 packages the job locally
# (HUT_OUT/jobs/<job>) without uploading.
#   RUNPOD_VOLUME=<volume id> analysis/hut_model/model/launch_runpod.sh <job> <fit> ...   (from the repository root)
set -euo pipefail
hut=${HUT_DIR:-analysis/hut_model}
out=$(Rscript -e "source('$hut/paths.R'); cat(HUT_OUT)")
job=${1:?job}; shift
[[ $job =~ ^[A-Za-z0-9][A-Za-z0-9_-]*$ ]] || { echo "invalid job" >&2; exit 1; }
dir=$out/jobs/$job
[ ! -e "$dir" ] || { echo "job exists: $dir" >&2; exit 1; }
code=$dir/code/analysis/hut_model
mkdir -p "$code/model" "$code/R" "$code/checks/R" "$dir/code/R" "$dir/model_data"
cp "$hut/paths.R" "$code/"
cp "$hut"/model/{hut_model.R,greta_extensions.R,fit_model.R,fit.R,stepping_stones.R} "$code/model/"
cp "$hut/R/loglik.R" "$code/R/"
cp "$hut/checks/R/mort_ll.R" "$code/checks/R/"
cp "$hut/../../R/greta_setup.R" "$dir/code/R/"
{
  echo 'set -u'
  echo 'export HUT_DIR=$PWD/code/analysis/hut_model HUT_OUT=$PWD'
  echo 'mkdir -p logs; rm -f failures.txt'
  echo 'Rscript -e "stopifnot(requireNamespace(\"greta\"), requireNamespace(\"posterior\")); source(\"code/R/greta_setup.R\"); start_greta(1)" > logs/setup.log 2>&1 || exit 1'
  echo 'workers=${WORKERS:-$(( ${RUNPOD_CPU_COUNT:-$(nproc)} / 3 ))}; [ "$workers" -ge 1 ] || workers=1'
  echo 'cat > tasks.txt <<TASKS'
  for n in "$@"; do
    [[ $n =~ ^[A-Za-z0-9_]+$ ]] || { echo "invalid fit $n" >&2; exit 1; }
    cp "$out/model_data/$n.rds" "$dir/model_data/"
    echo "model/fit.R $n"
    if [ "${ML:-0}" = 1 ]; then for k in $(seq 1 20); do echo "model/stepping_stones.R $n $k"; done; fi
  done
  echo 'TASKS'
  echo 'echo "$(date -u "+%F %T UTC") $(wc -l < tasks.txt) tasks, $workers at a time"'
  echo 'xargs -P "$workers" -L 1 sh -c '"'"'log=logs/$(basename "$0" .R)_$(echo "$@" | tr " " _).log; Rscript "$HUT_DIR/$0" "$@" > "$log" 2>&1 || echo "FAILED $0 $*" >> failures.txt'"'"' < tasks.txt'
  if [ "${ML:-0}" = 1 ]; then
    for n in "$@"; do echo "Rscript \"\$HUT_DIR/model/stepping_stones.R\" $n > logs/stepping_stones_$n.log 2>&1 || echo \"FAILED sum $n\" >> failures.txt"; done
  fi
  echo 'echo "$(date -u "+%F %T UTC") done"'
  echo '[ ! -e failures.txt ] || { cat failures.txt; exit 1; }'
} > "$dir/job.sh"
if [ "${DRY:-0}" = 1 ]; then
  echo "dry run: $dir, not uploaded"
else
  : "${RUNPOD_VOLUME:?set RUNPOD_VOLUME to the network volume id}"
  s3=$hut/runpod/s3.sh
  "$s3" sync --no-progress "$dir" "s3://$RUNPOD_VOLUME/hut_model/jobs/$job" > /dev/null
  "$s3" cp --no-progress "$hut/runpod/pod_run.sh" "s3://$RUNPOD_VOLUME/hut_model/pod_run.sh" > /dev/null
  echo "uploaded $job:"
fi
cat "$dir/job.sh"
