#!/usr/bin/env bash
# Package one stage-2 pod job and upload it to the volume (ir-cube-greta, x48lck7qih, EU-RO-1) under
# s3://x48lck7qih/nearby_v2_stage2/jobs/<job>/: joint_nb.stan, pod_fit.R and the named fits' Stan data
# (runpod/data/, from export_data.R); job.sh compiles once, then runs each fit at the same time (4 chains each: two
# fits per 8-vCPU pod). Pod start command: bash /workspace/nearby_v2_stage2/pod_run.sh <job>.
#   runpod/launch.sh <job> "<env settings, e.g. ADAPT=0.99 or empty>" <fit> ...
set -euo pipefail
here=/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/nearby_v2/stage2
job=${1:?job}; envs=${2-}; shift 2
[[ $envs =~ ^[A-Z0-9=.\ ]*$ ]] || { echo "invalid env settings" >&2; exit 1; }
[[ $job =~ ^[A-Za-z0-9][A-Za-z0-9_-]*$ ]] || { echo "invalid job" >&2; exit 1; }
dir=$here/jobs/$job
[ ! -e "$dir" ] || { echo "job exists: $dir" >&2; exit 1; }
mkdir -p "$dir/data" "$dir/fits"
cp "$here/joint_nb.stan" "$here/runpod/pod_fit.R" "$dir/"
{
  echo 'set -u; status=0; mkdir -p fits'
  echo 'Rscript -e "if (!requireNamespace(\"rstan\", quietly = TRUE)) install.packages(\"rstan\", Ncpus = 8); library(rstan); rstan_options(auto_write = TRUE); invisible(stan_model(\"joint_nb.stan\"))" > compile.log 2>&1 || exit 1'
  echo 'echo "compiled $(date -u "+%F %T UTC")"'
  for n in "$@"; do
    [[ $n =~ ^[A-Za-z0-9_]+$ ]] || { echo "invalid fit $n" >&2; exit 1; }
    cp "$here/runpod/data/$n.rds" "$dir/data/"
    echo "($envs Rscript pod_fit.R $n > run_$n.log 2>&1; echo \"fit $n exit \$? \$(date -u '+%F %T UTC')\") &"
  done
  echo 'wait'
  echo 'grep -q "exit [1-9]" job.log && status=1'
  echo 'exit $status'
} > "$dir/job.sh"
"$here/runpod/s3.sh" sync --no-progress "$dir" "s3://x48lck7qih/nearby_v2_stage2/jobs/$job" > /dev/null
"$here/runpod/s3.sh" cp --no-progress "$here/runpod/pod_run.sh" s3://x48lck7qih/nearby_v2_stage2/pod_run.sh > /dev/null
echo "uploaded $job:"; cat "$dir/job.sh"
