#!/bin/bash
# A box design's runs (DESIGN = design csv in results/, SIMDIR = results folder; design_v3.R) on the Linux box: WORKERS (default 12) burn-ins at a time, each with its 12
# branches; queued by Sobol index then stratum, so the burn-ins finished at any time are space-filling in every
# stratum. Two passes, the second retrying failures; resumable (finished branches are skipped).
# Launch: DESIGN=design_v4.csv SIMDIR=malariasimulation_v4 tmux ... run_design.sh (as run_v3.sh)
set -u
export DESIGN SIMDIR
CODE=$(cd "$(dirname "$0")" && pwd)
export HUT_DIR=$(dirname "$CODE")
cd "${HUT_OUT:-$HOME/ir_cube_checks/2026-11-30_epi_impact}/mint_sim"
WORKERS=${WORKERS:-12}
LOGS=logs/$SIMDIR
mkdir -p "$LOGS" results/$SIMDIR
stamp() { echo "$(date '+%Y-%m-%d %H:%M:%S %Z') $*"; }
Rscript -e '
d <- read.csv(file.path("results", Sys.getenv("DESIGN")))
b <- unique(d[order(d$burn_in_index, d$stratum), "burn_in"])
writeLines(b, file.path("results", Sys.getenv("SIMDIR"), "queue.txt"))'
stamp "start; pid $$"
for pass in 1 2; do
  stamp "pass $pass, $WORKERS workers"
  xargs -P "$WORKERS" -I{} sh -c \
    "Rscript '$CODE/run_malsim_group.R' results/$DESIGN '{}' $SIMDIR >> '$LOGS/{}.log' 2>&1 || echo 'FAILED {}' >> '$LOGS/failures.txt'" \
    < results/$SIMDIR/queue.txt
done
stamp "done; $(ls results/$SIMDIR/runs | wc -l) runs"
