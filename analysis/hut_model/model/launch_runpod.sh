#!/usr/bin/env bash
# Package a job of hut-model fits for a RunPod pod and upload it to the network volume RUNPOD_VOLUME (EU-RO-1) as
# s3://<volume>/hut_model/jobs/<job>/: this folder's paths.R and model code (hut_model/), and the named fits' Stan data
# (stan_data/, from HUT_OUT/stan_data). On the pod, job.sh compiles the model once, then runs each fit as its own
# background unit of 4 chains, with HUT_DIR and HUT_OUT set to the job folder: fit.R, and with ML=1 in the environment
# also stepping_stones.R. Two units per 8-vCPU pod.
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
mkdir -p "$dir/hut_model/model" "$dir/stan_data"
cp "$hut/paths.R" "$dir/hut_model/"
cp "$hut"/model/{hut_model.stan,stan_model.R,fit_model.R,fit.R,stepping_stones.R} "$dir/hut_model/model/"
{
  echo 'set -u; status=0'
  echo 'export HUT_DIR=$PWD/hut_model HUT_OUT=$PWD'
  echo 'Rscript -e "if (!requireNamespace(\"rstan\", quietly = TRUE)) install.packages(\"rstan\", Ncpus = 8); source(\"hut_model/model/stan_model.R\"); invisible(hut_stan_model())" > compile.log 2>&1 || exit 1'
  echo 'echo "compiled $(date -u "+%F %T UTC")"'
  for n in "$@"; do
    [[ $n =~ ^[A-Za-z0-9_]+$ ]] || { echo "invalid fit $n" >&2; exit 1; }
    cp "$out/stan_data/$n.rds" "$dir/stan_data/"
    fitcmd="Rscript hut_model/model/fit.R $n > run_$n.log 2>&1"
    if [ "${ML:-0}" = 1 ]; then
      ss="; Rscript hut_model/model/stepping_stones.R $n > ss_$n.log 2>&1; echo \"ss $n exit \$? \$(date -u '+%F %T UTC')\""
    else
      ss=""
    fi
    echo "( $fitcmd; echo \"fit $n exit \$? \$(date -u '+%F %T UTC')\"$ss) &"
  done
  echo 'wait'
  echo 'grep -q "exit [1-9]" job.log && status=1'
  echo 'exit $status'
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
