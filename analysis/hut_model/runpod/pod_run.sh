#!/usr/bin/env bash
# A RunPod pod's start command (image ghcr.io/goldingn/ir_cube-runpod:latest, network volume at /workspace): run the job
# folder's job.sh once. Writes job.started, job.log, then job.DONE or job.FAILED; never reruns a started job; then
# sleeps until the pod is deleted.
#   bash /workspace/<copy of this folder>/pod_run.sh <job folder on the volume>
set -u
job=${1:?job folder}
cd "$job" || { echo "no job folder $job"; exec sleep infinity; }
if [ -e job.started ]; then
  echo "job $job already started; not run again"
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
