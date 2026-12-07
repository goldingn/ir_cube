#!/usr/bin/env bash
# Package a job of hut-model fits for a RunPod pod and upload it to the network volume RUNPOD_VOLUME (EU-RO-1) as
# s3://<volume>/hut_model/jobs/<job>/: the model code in the repository's layout (code/: paths.R, model/, R/ and the
# repository's R/greta_setup.R), the named fits' model data (model_data/, from HUT_OUT/model_data), the job script
# (runpod/fit_job.sh, as job.sh) and its task lists: tasks.txt, each fit (fit.R <fit>) and, with ML=1 in the
# environment, each of its 20 stepping-stone rungs (stepping_stones.R <fit> <k>); ml_fits.txt, the fits whose rungs are
# summed (ML=1). Pod start command: bash /workspace/hut_model/pod_run.sh /workspace/hut_model/jobs/<job>. Fetch the
# results into HUT_OUT with runpod/s3.sh sync s3://<volume>/hut_model/jobs/<job>/fits/ (and ml/). DRY=1 packages the
# job locally (HUT_OUT/jobs/<job>) without uploading.
#   RUNPOD_VOLUME=<volume id> analysis/hut_model/model/launch_runpod.sh <job> <fit> ...   (from the repository root)
set -euo pipefail
hut=${HUT_DIR:-analysis/hut_model}
out=$(Rscript -e "source('$hut/paths.R'); cat(HUT_OUT)")
job=${1:?job}; shift
[[ $job =~ ^[A-Za-z0-9][A-Za-z0-9_-]*$ ]] || { echo "invalid job" >&2; exit 1; }
dir=$out/jobs/$job
[ ! -e "$dir" ] || { echo "job exists: $dir" >&2; exit 1; }
code=$dir/code/analysis/hut_model
mkdir -p "$code/model" "$code/R" "$dir/code/R" "$dir/model_data"
cp "$hut/paths.R" "$code/"
cp "$hut"/model/{hut_model.R,greta_extensions.R,fit_model.R,fit.R,stepping_stones.R} "$code/model/"
cp "$hut/R/loglik.R" "$code/R/"
cp "$hut/../../R/greta_setup.R" "$dir/code/R/"
cp "$hut/runpod/fit_job.sh" "$dir/job.sh"
: > "$dir/tasks.txt"; : > "$dir/ml_fits.txt"
for n in "$@"; do
  [[ $n =~ ^[A-Za-z0-9_]+$ ]] || { echo "invalid fit $n" >&2; exit 1; }
  cp "$out/model_data/$n.rds" "$dir/model_data/"
  echo "model/fit.R $n" >> "$dir/tasks.txt"
  if [ "${ML:-0}" = 1 ]; then
    for k in $(seq 1 20); do echo "model/stepping_stones.R $n $k" >> "$dir/tasks.txt"; done
    echo "$n" >> "$dir/ml_fits.txt"
  fi
done
if [ "${DRY:-0}" = 1 ]; then
  echo "dry run: $dir, not uploaded"
else
  : "${RUNPOD_VOLUME:?set RUNPOD_VOLUME to the network volume id}"
  s3=$hut/runpod/s3.sh
  "$s3" sync --no-progress "$dir" "s3://$RUNPOD_VOLUME/hut_model/jobs/$job" > /dev/null
  "$s3" cp --no-progress "$hut/runpod/pod_run.sh" "s3://$RUNPOD_VOLUME/hut_model/pod_run.sh" > /dev/null
  echo "uploaded $job:"
fi
cat "$dir/tasks.txt"
