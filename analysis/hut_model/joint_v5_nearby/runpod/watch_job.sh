#!/usr/bin/env bash
# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# End watcher for a pod job: polls the volume every 60 s and exits when the job writes job.DONE or job.FAILED
# (printing which, and the end of job.log), or when it has not started (no job.started) after <start_minutes>
# (default 35: a stuck pod or a slow image pull), or after <max_minutes> (default 240). Exit status 0 done, 1
# failed, 2 not started, 3 timed out.
#   runpod/watch_job.sh <name> [start_minutes] [max_minutes]
here=/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/joint_v5_nearby
name=${1:?name}; start_minutes=${2:-35}; max_minutes=${3:-240}
remote=s3://x48lck7qih/joint_v5_nearby/jobs/$name/
t0=$(date +%s)
while true; do
  listing=$("$here/runpod/s3.sh" ls "$remote" 2>/dev/null || true)
  elapsed=$(( ($(date +%s) - t0) / 60 ))
  if grep -q ' job.DONE$' <<< "$listing"; then
    echo "$name: DONE after ${elapsed} min of watching"; "$here/runpod/s3.sh" cp "${remote}job.log" - | tail -n 8; exit 0
  fi
  if grep -q ' job.FAILED$' <<< "$listing"; then
    echo "$name: FAILED after ${elapsed} min"; "$here/runpod/s3.sh" cp "${remote}job.log" - | tail -n 30; exit 1
  fi
  if ! grep -q ' job.started$' <<< "$listing" && [ "$elapsed" -ge "$start_minutes" ]; then
    echo "$name: not started after ${elapsed} min"; exit 2
  fi
  if [ "$elapsed" -ge "$max_minutes" ]; then echo "$name: still running after ${elapsed} min"; exit 3; fi
  sleep 60
done
