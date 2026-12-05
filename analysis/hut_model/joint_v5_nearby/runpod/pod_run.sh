#!/usr/bin/env bash
# On a RunPod pod (image ghcr.io/goldingn/ir_cube-runpod:latest, network volume at /workspace): run the job
# /workspace/joint_v5_nearby/jobs/<name>/job.sh once, from that directory, which holds the job's frozen code and data
# (uploaded by launch_batch.sh). The pod's start command is `bash /workspace/joint_v5_nearby/pod_run.sh <name>`; the
# image's entrypoint runs it in place of its default command, since JOB is unset. Writes job.started (start, host),
# job.log, then job.DONE or job.FAILED (exit status). A restarted container finds job.started and does not run the
# job again. The pod cannot delete itself: it sleeps until deleted.
set -u
job=/workspace/joint_v5_nearby/jobs/${1:?job name}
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
