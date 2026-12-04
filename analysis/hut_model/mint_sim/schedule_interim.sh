#!/bin/bash
# Interim post-processing of the malariasimulation design at a set time (the
# machine's clock is AWST), on the burn-ins finished by then, so there are
# results in the morning even if the design is still running. Skipped if the
# design has finished (the chained final post-processing covers it).
# Usage: setsid nohup ./schedule_interim.sh "2026-12-01 06:30" > logs/interim.log 2>&1 &
set -u
CODE=$(cd "$(dirname "$0")" && pwd)   # this folder (code); the run works in the output folder
export HUT_DIR=$(dirname "$CODE")
cd "${HUT_OUT:-$HOME/ir_cube_checks/2026-11-30_epi_impact}/mint_sim"
AT=${1:-"tomorrow 06:30"}
WAIT=$(( $(date -d "$AT" +%s) - $(date +%s) ))
echo "$(date '+%Y-%m-%d %H:%M:%S %Z') interim post-processing at $AT (in $WAIT s); pid $$"
[ "$WAIT" -gt 0 ] && sleep "$WAIT"
if grep -q "design done" logs/malariasimulation.log 2>/dev/null; then
  echo "$(date '+%Y-%m-%d %H:%M:%S %Z') design already done: interim skipped"
  exit 0
fi
"$CODE/postprocess_malariasimulation.sh" interim
