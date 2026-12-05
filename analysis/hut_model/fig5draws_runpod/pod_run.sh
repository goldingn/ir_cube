#!/usr/bin/env bash
# Fig 5 per-cell draws on a RunPod pod (image ghcr.io/goldingn/ir_cube-runpod:latest, volume at /workspace).
# Polls /workspace/fig5draws/attempts/<n>/ for a 'go' file and runs that attempt once (so a failed attempt can be
# retried on the same pod without a new create). Writes started, log, status, DONE or FAILED, and the draws file.
set -u
base=/workspace/fig5draws
echo "pod up $(date -u '+%F %T UTC') $(nproc) vCPU $(free -g | awk '/Mem/{print $2}') GB" >> $base/pod.log
while true; do
  for a in "$base"/attempts/*/; do
    [ -e "$a/go" ] || continue
    [ -e "$a/started" ] && continue
    date -u '+%F %T UTC' > "$a/started"
    cd "$base/ir_cube" || { echo "no code dir" > "$a/log"; touch "$a/FAILED"; continue; }
    OPENBLAS_NUM_THREADS=$(nproc) OMP_NUM_THREADS=1 IR_CUBE_MAP_WORKERS=1 \
      Rscript "$a/run_draws.R" > "$a/log" 2>&1
    s=$?
    echo "$s $(date -u '+%F %T UTC')" > "$a/status"
    if [ $s -eq 0 ]; then cp temporary/fig_ento_epi_impact_draws.rds "$a/" && touch "$a/DONE"; else touch "$a/FAILED"; fi
  done
  sleep 30
done
