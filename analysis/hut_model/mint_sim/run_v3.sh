#!/bin/bash
# The third design's runs (design_v3.R) on the Linux box: WORKERS (default 12) burn-ins at a time, each with its 12
# branches; queued by Sobol index then stratum, so the burn-ins finished at any time are space-filling in every
# stratum. Two passes, the second retrying failures; resumable (finished branches are skipped).
# Launch: tmux new-session -d -s mint_v3 "systemd-run --user --scope -p MemoryMax=20G analysis/hut_model/mint_sim/run_v3.sh"
set -u
CODE=$(cd "$(dirname "$0")" && pwd)
export HUT_DIR=$(dirname "$CODE")
cd "${HUT_OUT:-$HOME/ir_cube_checks/2026-11-30_epi_impact}/mint_sim"
WORKERS=${WORKERS:-12}
LOGS=logs/malariasimulation_v3
mkdir -p "$LOGS" results/malariasimulation_v3
stamp() { echo "$(date '+%Y-%m-%d %H:%M:%S %Z') $*"; }
Rscript -e '
d <- read.csv("results/design_v3.csv")
b <- unique(d[order(d$burn_in_index, d$stratum), "burn_in"])
writeLines(b, "results/malariasimulation_v3/queue.txt")'
stamp "start; pid $$"
for pass in 1 2; do
  stamp "pass $pass, $WORKERS workers"
  xargs -P "$WORKERS" -I{} sh -c \
    "Rscript '$CODE/run_malsim_group.R' results/design_v3.csv '{}' malariasimulation_v3 >> '$LOGS/{}.log' 2>&1 || echo 'FAILED {}' >> '$LOGS/failures.txt'" \
    < results/malariasimulation_v3/queue.txt
done
stamp "done; $(ls results/malariasimulation_v3/runs | wc -l) runs"
