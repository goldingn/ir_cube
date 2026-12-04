#!/usr/bin/env bash
# Wait (cap 3 h) for the nsmooth_mono pod job: print STARTED once job.started appears, exit on DONE or FAILED.
S3=/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/share_v1/runpod/s3.sh
P=s3://x48lck7qih/share_24_72/jobs/nsmooth_mono/
started=${1:-0}; end=$(( $(date +%s) + 10800 ))
while [ $(date +%s) -lt $end ]; do
  l=$($S3 ls $P 2>/dev/null)
  if [ $started = 0 ] && grep -q job.started <<<"$l"; then started=1; echo "STARTED $(date '+%H:%M AWST')"; exit 0; fi
  grep -q job.DONE <<<"$l" && { echo "DONE $(date '+%H:%M AWST')"; exit 0; }
  grep -q job.FAILED <<<"$l" && { echo "FAILED $(date '+%H:%M AWST')"; exit 0; }
  sleep 60
done
echo "TIMEOUT"
