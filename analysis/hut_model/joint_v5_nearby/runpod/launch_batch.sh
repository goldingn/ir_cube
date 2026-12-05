#!/usr/bin/env bash
# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# (adapted from joint_v4_greta/runpod/launch_batch.sh) Package Stan runs as one pod job and upload it to the network
# volume (ir-cube-greta, x48lck7qih, EU-RO-1) over its S3 API. The job directory holds frozen copies of
# joint_v5_nearby.stan, fit.R and stepping_stone.R (sourcing runpod/pod_common.R in place of common.R) and the runs'
# Stan data (runpod/data/, from export_data.R). On the pod, job.sh compiles the model once, then starts all the runs
# given at the same time (4 chains each: give at most two per 8-vCPU pod), each logging to run_<i>.log; fits land in
# fits/, stepping-stone results in ml/. Then create a pod with the start command
# `bash /workspace/joint_v5_nearby/pod_run.sh <name>` (NOTES.md).
#   runpod/launch_batch.sh <name> "<script> <args>" ...    e.g. "stepping_stone.R 20 500 600 3000 drop_pbo=1 ..."
set -euo pipefail
here=/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/joint_v5_nearby
name=${1:?name}; shift
[[ $name =~ ^[A-Za-z0-9][A-Za-z0-9_.-]*$ ]] || { echo "invalid job name" >&2; exit 1; }
job=$here/jobs/$name
[ ! -e "$job" ] || { echo "job $name exists" >&2; exit 1; }
mkdir -p "$job/data" "$job/fits" "$job/ml"
cp "$here/joint_v5_nearby.stan" "$here/runpod/pod_common.R" "$job/"
for f in fit.R stepping_stone.R; do
  sed 's#^source(.*common.R")#source("pod_common.R")#' "$here/$f" > "$job/$f"
  grep -q '^source("pod_common.R")' "$job/$f" || { echo "source line not replaced in $f" >&2; exit 1; }
done
cp "$here"/runpod/data/*.rds "$job/data/"
{
  echo 'set -u; status=0; mkdir -p fits ml   # empty directories do not reach the volume through S3'
  echo 'Rscript -e "source(\"pod_common.R\"); rstan_options(auto_write = TRUE); invisible(stan_model(\"joint_v5_nearby.stan\"))" > compile.log 2>&1 || exit 1'
  echo 'echo "compiled $(date -u "+%F %T UTC")"'
  i=0
  for run in "$@"; do
    i=$((i + 1))
    [[ $run =~ ^(fit|stepping_stone)\.R[\ A-Za-z0-9_=.]*$ ]] || { echo "invalid run $run" >&2; exit 1; }
    echo "(Rscript $run > run_$i.log 2>&1; echo \"run $i ($run) exit \$? \$(date -u '+%F %T UTC')\") &"
  done
  echo 'wait'
  echo 'grep -q "exit [1-9]" job.log && status=1'
  echo 'exit $status'
} > "$job/job.sh"
"$here/runpod/s3.sh" cp --no-progress "$here/runpod/pod_run.sh" s3://x48lck7qih/joint_v5_nearby/pod_run.sh
"$here/runpod/s3.sh" sync --no-progress "$job" "s3://x48lck7qih/joint_v5_nearby/jobs/$name"
echo "uploaded $name:"; cat "$job/job.sh"
