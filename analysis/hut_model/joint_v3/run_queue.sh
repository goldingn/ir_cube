#!/bin/bash
# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# runs queue.txt two jobs at a time (4 chains each), logging each job; the box is shared with malariasimulation
cd /home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/joint_v3
mkdir -p logs
echo "$(TZ=Australia/Perth date '+%F %T AWST') start" >> logs/queue.log
nl -ba -nrz -w2 queue.txt | xargs -P 2 -I{} bash -c 'line="{}"; id="${line%%$'"'"'\t'"'"'*}"; cmd="${line#*$'"'"'\t'"'"'}"; echo "$(TZ=Australia/Perth date "+%F %T AWST") start $id: $cmd" >> logs/queue.log; eval "$cmd" > "logs/job_$id.log" 2>&1; echo "$(TZ=Australia/Perth date "+%F %T AWST") done $id (exit $?)" >> logs/queue.log'
echo "$(TZ=Australia/Perth date '+%F %T AWST') all done" >> logs/queue.log
