#!/usr/bin/env bash
# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# Run a fit locally (the Linux box: 2 TensorFlow threads, niced), from a job directory with frozen copies of the
# code, as launch_batch.sh makes them for a pod, in the background.
#   runpod/local_job.sh <name> <warmup> <samples> <Lmin> <Lmax> <seed>
# Writes jobs/<name>/job.log, job.pid, and fit.rds; the log ends "exit <status>".
set -euo pipefail
here=/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/joint_v4_greta
repo=/home/nick/Dropbox/github/ir_cube
name=${1:?name}; warmup=$2; samples=$3; Lmin=$4; Lmax=$5; seed=$6
job=$here/jobs/$name
[ ! -e "$job" ] || { echo "job $name exists" >&2; exit 1; }
mkdir -p "$job/data"
cp "$here/model.R" "$here/fit.R" "$repo/R/greta_setup.R" "$repo/R/chain_checks.R" "$job/"
cp "$here/data/stan_data_main.rds" "$job/data/"
echo "Rscript fit.R $warmup $samples $Lmin $Lmax $seed 2" > "$job/job.sh"
cd "$job"
export R_LIBS=$HOME/R/greta06-lib
export RETICULATE_PYTHON=$HOME/.local/share/r-miniconda/envs/greta06-env/bin/python
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
(nice timeout 14400 bash job.sh > job.log 2>&1; echo "exit $?" >> job.log) &
echo $! > job.pid
echo "started $name locally, pid $(cat job.pid)"
