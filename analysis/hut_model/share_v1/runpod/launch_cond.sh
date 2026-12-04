#!/usr/bin/env bash
# (conditional-share copy of launch.sh) Package one share_v1 pod job and upload it to the volume (ir-cube-greta, x48lck7qih, EU-RO-1) under
# s3://x48lck7qih/share_24_72/jobs/<job>/: joint_cond.stan, pod_fit_cond.R, pod_ss_cond.R and the named models' Stan data
# (runpod/data/). job.sh compiles once, then runs each model as its own background unit (4 chains): its fit (unless
# the name is s0_*, whose fits are nearby_v2 stage 2's nb25w3 / nb25w3_form3), then, only with ML=1 in the environment,
# its stepping stones (marginal likelihood; off by default since 4 Dec 2026: kept for major structural comparisons). Two units
# per 8-vCPU pod. Pod start command: bash /workspace/share_24_72/pod_run.sh <job>.
#   runpod/launch.sh <job> <model> ...
set -euo pipefail
# code from this repository (run from the repository root, or set HUT_DIR); Stan data and jobs in the output folder
# (HUT_OUT, default ~/ir_cube_checks/2026-11-30_epi_impact; see ../../paths.R)
here=$(cd "${HUT_DIR:-analysis/hut_model}/share_v1" && pwd)
out=${HUT_OUT:-$HOME/ir_cube_checks/2026-11-30_epi_impact}/dual_ai/share_v1
job=${1:?job}; shift
[[ $job =~ ^[A-Za-z0-9][A-Za-z0-9_-]*$ ]] || { echo "invalid job" >&2; exit 1; }
dir=$out/jobs/$job
[ ! -e "$dir" ] || { echo "job exists: $dir" >&2; exit 1; }
mkdir -p "$dir/data" "$dir/fits" "$dir/ml"
cp "$here/joint_cond.stan" "$here/runpod/pod_fit_cond.R" "$here/runpod/pod_ss_cond.R" "$dir/"
{
  echo 'set -u; status=0; mkdir -p fits ml'
  echo 'Rscript -e "if (!requireNamespace(\"rstan\", quietly = TRUE)) install.packages(\"rstan\", Ncpus = 8); library(rstan); rstan_options(auto_write = TRUE); invisible(stan_model(\"joint_cond.stan\"))" > compile.log 2>&1 || exit 1'
  echo 'echo "compiled $(date -u "+%F %T UTC")"'
  for n in "$@"; do
    [[ $n =~ ^[A-Za-z0-9_]+$ ]] || { echo "invalid model $n" >&2; exit 1; }
    cp "$out/runpod/data/$n.rds" "$dir/data/"
    fitcmd="Rscript pod_fit_cond.R $n > run_$n.log 2>&1"
    if [ "${ML:-0}" = 1 ]; then ss="; Rscript pod_ss_cond.R $n > ss_$n.log 2>&1; echo \"ss $n exit \$? \$(date -u '+%F %T UTC')\""; else ss=""; fi
    echo "( $fitcmd; echo \"fit $n exit \$? \$(date -u '+%F %T UTC')\"$ss) &"
  done
  echo 'wait'
  echo 'grep -q "exit [1-9]" job.log && status=1'
  echo 'exit $status'
} > "$dir/job.sh"
"$here/runpod/s3.sh" sync --no-progress "$dir" "s3://x48lck7qih/share_24_72/jobs/$job" > /dev/null
"$here/runpod/s3.sh" cp --no-progress "$here/runpod/pod_run.sh" s3://x48lck7qih/share_24_72/pod_run.sh > /dev/null
echo "uploaded $job:"; cat "$dir/job.sh"
