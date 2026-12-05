#!/bin/bash
# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# The remaining types, one at a time, each after free memory is >= 10 GB
cd "$(dirname "$0")"
for type in Permethrin Deltamethrin Alpha-cypermethrin; do
  until [ "$(free -g | awk '/^Mem:/ {print $7}')" -ge 10 ]; do sleep 30; done
  echo "$(date '+%H:%M:%S') start $type" >> run_rest.log
  LD_PRELOAD=/home/nick/.local/share/r-miniconda/envs/r-reticulate/lib/libopenblas.so.0 \
    OPENBLAS_NUM_THREADS=3 nice -n 10 /usr/bin/time -f "%e s %M KB" \
    Rscript iid_draws.R "$type" > "iid_$type.log" 2>&1
  echo "$(date '+%H:%M:%S') end $type: $(tail -1 "iid_$type.log")" >> run_rest.log
done
