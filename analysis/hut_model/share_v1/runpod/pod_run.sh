#!/usr/bin/env bash
# (copy of nearby_v2/runpod/pod_run.sh, via nearby_v2/stage2, for /workspace/share_24_72) On a RunPod pod (image
# ghcr.io/goldingn/ir_cube-runpod:latest, network volume at /workspace): run /workspace/share_24_72/jobs/<name>/job.sh
# once. Writes job.started, job.log, then job.DONE or job.FAILED; never reruns a started job; then sleeps until deleted.
set -u
job=/workspace/share_24_72/jobs/${1:?job name}
cd "$job" || { echo "no job directory $job"; exec sleep infinity; }
if [ -e job.started ]; then
  echo "job $1 already started; not run again"
  exec sleep infinity
fi
printf 'started: %s\nhost: %s %s, %s vCPU\n' "$(date -u '+%F %T UTC')" "$(hostname)" "${RUNPOD_POD_ID:-}" \
  "${RUNPOD_CPU_COUNT:-$(nproc)}" > job.started
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
bash job.sh > job.log 2>&1
s=$?
echo "ended: $(date -u '+%F %T UTC'), status $s" >> job.started
if [ $s -eq 0 ]; then touch job.DONE; else echo $s > job.FAILED; fi
echo "job finished: delete pod ${RUNPOD_POD_ID:-}"
exec sleep infinity
