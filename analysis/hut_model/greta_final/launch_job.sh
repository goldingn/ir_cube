#!/usr/bin/env bash
# Run a greta job on the Linux box from frozen copies of the code: a fit (fit.R) or stepping stones
# (stepping_stone.R), in its own detached tmux session, under a systemd memory cap, niced. Run from the repository
# root.
#   analysis/hut_model/greta_final/launch_job.sh <job> <memory cap, e.g. 4G> <script.R> <fit> <args...>
# e.g. launch_job.sh fit_kf_spl 4G fit.R kf_spl_fin spline 2000 2000 30 60 1 2
# MODEL_R=<file> uses that model.R (e.g. an earlier job's frozen copy) in place of this folder's.
# Makes $HUT_OUT/greta_final/jobs/<job>/ with model.R, the script, R/greta_setup.R, R/chain_checks.R and
# data/<fit>.rds; writes job.log, job.pid (the Rscript's PID) and, at the end, "exit <status>" in job.log.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
repo=$(cd "$here/../../.." && pwd)
out=${HUT_OUT:-$HOME/ir_cube_checks/2026-11-30_epi_impact}/dual_ai/greta_final
name=${1:?job}; cap=${2:?memory cap}; script=${3:?script}; fit=${4:?fit}; shift 3
job=$out/jobs/$name
[ ! -e "$job" ] || { echo "job $name exists" >&2; exit 1; }
mkdir -p "$job/data"
cp "${MODEL_R:-$here/model.R}" "$job/model.R"
cp "$here/$script" "$repo/R/greta_setup.R" "$repo/R/chain_checks.R" "$job/"
cp "$out/data/$fit.rds" "$job/data/"
(cd "$repo" && git rev-parse HEAD && git status --short -- analysis/hut_model/greta_final && echo "model.R: ${MODEL_R:-this commit}") > "$job/code_version.txt"
args=$(printf '%q ' "$@")
cat > "$job/job.sh" <<EOF
cd "$job"
export R_LIBS=$HOME/R/greta06-lib
export RETICULATE_PYTHON=$HOME/.local/share/r-miniconda/envs/greta06-env/bin/python
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
systemd-run --user --scope -q -p MemoryMax=$cap nice Rscript $script $args > job.log 2>&1 &
echo \$! > job.pid
wait \$!
echo "exit \$?" >> job.log
EOF
tmux new-session -d -s "greta_$name" "bash $job/job.sh"
sleep 2
echo "started $name in tmux session greta_$name, pid $(cat "$job/job.pid" 2>/dev/null)"
