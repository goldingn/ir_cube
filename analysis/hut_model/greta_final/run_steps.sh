#!/usr/bin/env bash
# Stepping stones one step per R process (stepping_stone.R's [step] argument), in a job directory made by
# launch_job.sh, resuming after the steps already in steps.csv; then stepping_stone.R once more to write ml.csv.
#   bash run_steps.sh <fit> <k_form> <Lmin> <Lmax> <threads> [K]     (from the job directory)
set -u
K=${6:-20}
for k in $(seq 1 "$K"); do
  Rscript stepping_stone.R "$1" "$2" "$3" "$4" "$5" "$K" 500 600 3000 "$k" || exit 1
done
Rscript stepping_stone.R "$1" "$2" "$3" "$4" "$5" "$K" 500 600 3000 0
