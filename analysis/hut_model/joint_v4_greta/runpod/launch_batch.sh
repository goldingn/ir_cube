#!/usr/bin/env bash
# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# Package several fits, run one after another on one pod (so that their timings share the hardware), as one job, and
# upload it to the network volume (ir-cube-greta, x48lck7qih, EU-RO-1) over its S3 API. Each fit runs in
# jobs/<name>/<fit>/ from the job's frozen copies of model.R, fit.R, the ir_cube repository's R/greta_setup.R and
# R/chain_checks.R, and the data, and writes fit.rds and fit.log there. Then create a pod with the start command
# `bash /workspace/joint_v4_greta/pod_run.sh <name>` (NOTES.md).
#   runpod/launch_batch.sh <name> <fit>:<warmup>:<samples>:<Lmin>:<Lmax>:<seed> ...
# TensorFlow threads: the pod's vCPUs. Example, the tuned settings: runpod/launch_batch.sh final final:2000:4000:30:60:1
set -euo pipefail
here=/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/joint_v4_greta
repo=/home/nick/Dropbox/github/ir_cube
name=${1:?name}; shift
[[ $name =~ ^[A-Za-z0-9][A-Za-z0-9_.-]*$ ]] || { echo "invalid job name" >&2; exit 1; }
job=$here/jobs/$name
[ ! -e "$job" ] || { echo "job $name exists" >&2; exit 1; }
mkdir -p "$job/data"
cp "$here/model.R" "$here/fit.R" "$repo/R/greta_setup.R" "$repo/R/chain_checks.R" "$job/"
cp "$here/data/stan_data_main.rds" "$job/data/"
{
  echo 'set -u; status=0; threads=${RUNPOD_CPU_COUNT:-$(nproc)}'
  for spec in "$@"; do
    IFS=: read -r fit warmup samples Lmin Lmax seed <<< "$spec"
    [[ $fit =~ ^[A-Za-z0-9][A-Za-z0-9_.-]*$ ]] || { echo "invalid fit name $fit" >&2; exit 1; }
    echo "mkdir -p $fit && cp *.R $fit/ && ln -sfn ../data $fit/data"
    echo "(cd $fit && Rscript fit.R $warmup $samples $Lmin $Lmax $seed \$threads > fit.log 2>&1) || status=1"
    echo "echo \"$fit ended \$(date -u '+%F %T UTC')\""
  done
  echo 'exit $status'
} > "$job/job.sh"
"$here/runpod/s3.sh" cp --no-progress "$here/runpod/pod_run.sh" s3://x48lck7qih/joint_v4_greta/pod_run.sh
"$here/runpod/s3.sh" sync --no-progress "$job" "s3://x48lck7qih/joint_v4_greta/jobs/$name"
echo "uploaded $name:"; cat "$job/job.sh"
