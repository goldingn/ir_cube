#!/bin/bash
# Runs a queue file (one Rscript command per line), logging each job to logs/<queue>_<id>.log. The box is shared:
# one job at a time (4 chains, no within-chain threading: at most ~4-6 cores), and a job starts only when at least
# 6 GB of memory is available.
cd /home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/joint_v4_nearby || exit 1
QUEUE="${1:-queue.txt}"
TAG="${QUEUE%.txt}"
mkdir -p logs
stamp() { TZ=Australia/Perth date '+%F %T AWST'; }
echo "$(stamp) start $QUEUE" >> "logs/$TAG.log"
id=0
while IFS= read -r cmd; do
  [ -z "$cmd" ] && continue
  id=$((id + 1))
  while true; do
    other=$(ps -eo args | grep -cE "[r]un_draws\.R|[t]est_draws\.R")
    limit=1
    running=$(jobs -rp | wc -l)
    avail=$(free -g | awk '/^Mem:/ {print $7}')
    if [ "$running" -lt "$limit" ] && [ "$avail" -ge 6 ]; then break; fi
    sleep 60
  done
  echo "$(stamp) start $id: $cmd (other job: $other, available GB: $avail)" >> "logs/$TAG.log"
  ( eval "$cmd" < /dev/null > "logs/${TAG}_$(printf %02d $id).log" 2>&1; echo "$(stamp) done $id (exit $?)" >> "logs/$TAG.log" ) &
  sleep 120
done < "$QUEUE"
wait
echo "$(stamp) all done" >> "logs/$TAG.log"
