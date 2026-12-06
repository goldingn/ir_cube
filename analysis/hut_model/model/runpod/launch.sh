#!/usr/bin/env bash
# Package one pod job and upload it to the RunPod network volume (VOLUME, default x48lck7qih, EU-RO-1) under
# s3://<volume>/hut_model/jobs/<job>/: hut_model.stan, fit_model.R, pod_fit.R, pod_ss.R and the named fits' Stan data
# (HUT_OUT/stan_data/<fit>.rds). job.sh compiles the model once, then runs each fit as its own background unit (4
# chains): its fit and, with ML=1 in the environment, its stepping-stone marginal likelihood. Two units per 8-vCPU pod.
# Pod start command: bash /workspace/hut_model/pod_run.sh <job>. DRY=1 packages the job locally without uploading.
# Fetch the results with s3.sh (fits/, ml/) into HUT_OUT/fits and HUT_OUT/ml.
#   model/runpod/launch.sh <job> <fit> ...      (from the repository root, or set HUT_DIR)
set -euo pipefail
here=$(cd "${HUT_DIR:-analysis/hut_model}/model" && pwd)
out=${HUT_OUT:-$HOME/ir_cube_checks/hut_model_final}
vol=${VOLUME:-x48lck7qih}
job=${1:?job}; shift
[[ $job =~ ^[A-Za-z0-9][A-Za-z0-9_-]*$ ]] || { echo "invalid job" >&2; exit 1; }
dir=$out/jobs/$job
[ ! -e "$dir" ] || { echo "job exists: $dir" >&2; exit 1; }
mkdir -p "$dir/data" "$dir/fits" "$dir/ml"
cp "$here/hut_model.stan" "$here/fit_model.R" "$here/runpod/pod_fit.R" "$here/runpod/pod_ss.R" "$dir/"
{
  echo 'set -u; status=0; mkdir -p fits ml'
  echo 'Rscript -e "if (!requireNamespace(\"rstan\", quietly = TRUE)) install.packages(\"rstan\", Ncpus = 8); library(rstan); rstan_options(auto_write = TRUE); invisible(stan_model(\"hut_model.stan\"))" > compile.log 2>&1 || exit 1'
  echo 'echo "compiled $(date -u "+%F %T UTC")"'
  for n in "$@"; do
    [[ $n =~ ^[A-Za-z0-9_]+$ ]] || { echo "invalid fit $n" >&2; exit 1; }
    cp "$out/stan_data/$n.rds" "$dir/data/"
    fitcmd="Rscript pod_fit.R $n > run_$n.log 2>&1"
    if [ "${ML:-0}" = 1 ]; then ss="; Rscript pod_ss.R $n > ss_$n.log 2>&1; echo \"ss $n exit \$? \$(date -u '+%F %T UTC')\""; else ss=""; fi
    echo "( $fitcmd; echo \"fit $n exit \$? \$(date -u '+%F %T UTC')\"$ss) &"
  done
  echo 'wait'
  echo 'grep -q "exit [1-9]" job.log && status=1'
  echo 'exit $status'
} > "$dir/job.sh"
if [ "${DRY:-0}" = 1 ]; then
  echo "dry run: not uploaded to s3://$vol/hut_model/jobs/$job"
else
  "$here/runpod/s3.sh" sync --no-progress "$dir" "s3://$vol/hut_model/jobs/$job" > /dev/null
  "$here/runpod/s3.sh" cp --no-progress "$here/runpod/pod_run.sh" "s3://$vol/hut_model/pod_run.sh" > /dev/null
  echo "uploaded $job:"
fi
cat "$dir/job.sh"
