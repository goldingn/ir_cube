#!/usr/bin/env bash
# On a RunPod pod (image ghcr.io/goldingn/ir_cube-runpod:latest, network volume at /workspace): run
# /workspace/hut_model/jobs/<job>/job.sh once. Writes job.started, job.log, then job.DONE or job.FAILED; never reruns a
# started job; then sleeps until the pod is deleted. Pod start command: bash /workspace/hut_model/pod_run.sh <job>
set -u
job=/workspace/hut_model/jobs/${1:?job name}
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
