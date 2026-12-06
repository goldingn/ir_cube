#!/usr/bin/env bash
# Wait (cap 3 h) for a pod job: print STARTED once job.started appears (then exit), DONE or FAILED when it ends.
#   JOB=<job> model/runpod/watch_job.sh [1]   (1: the job has started; wait for its end)
S3=$(dirname "$0")/s3.sh
P=s3://${VOLUME:-x48lck7qih}/hut_model/jobs/${JOB:?}/
started=${1:-0}; end=$(( $(date +%s) + 10800 ))
while [ "$(date +%s)" -lt $end ]; do
  l=$("$S3" ls "$P" 2>/dev/null)
  if [ "$started" = 0 ] && grep -q job.started <<<"$l"; then echo "STARTED $(TZ=Australia/Perth date '+%H:%M AWST')"; exit 0; fi
  grep -q job.DONE <<<"$l" && { echo "DONE $(TZ=Australia/Perth date '+%H:%M AWST')"; exit 0; }
  grep -q job.FAILED <<<"$l" && { echo "FAILED $(TZ=Australia/Perth date '+%H:%M AWST')"; exit 0; }
  sleep 60
done
echo "TIMEOUT"
