#!/bin/bash
# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# runs a queue file (argument; default queue.txt) one job at a time (4 chains); two queues run side by side, each in its own memory-capped scope, logging each job; the box is
# shared with other work
cd /home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/joint_v5_nearby
QUEUE="${1:-queue.txt}"
export TAG="${QUEUE%.txt}"
mkdir -p logs
echo "$(TZ=Australia/Perth date '+%F %T AWST') start" >> "logs/$TAG.log"
nl -ba -nrz -w2 "$QUEUE" | xargs -P 1 -I{} bash -c 'line="{}"; id="${line%%$'"'"'\t'"'"'*}"; cmd="${line#*$'"'"'\t'"'"'}"; echo "$(TZ=Australia/Perth date "+%F %T AWST") start $id: $cmd" >> "logs/$TAG.log"; eval "$cmd" > "logs/${TAG}_$id.log" 2>&1; echo "$(TZ=Australia/Perth date "+%F %T AWST") done $id (exit $?)" >> "logs/$TAG.log"'
echo "$(TZ=Australia/Perth date '+%F %T AWST') all done" >> "logs/$TAG.log"
