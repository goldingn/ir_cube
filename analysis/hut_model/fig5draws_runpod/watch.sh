#!/usr/bin/env bash
# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# Exit when attempt <arg> (default 2) of the Fig 5 draws on pod 5krtb2tzl10i79 writes DONE or FAILED (or after 12 h).
s3=~/ir_cube_checks/2026-11-30_epi_impact/dual_ai/share_v1/runpod/s3.sh
end=$(( $(date +%s) + 12*3600 ))
while [ $(date +%s) -lt $end ]; do
  l=$($s3 ls s3://x48lck7qih/fig5draws/attempts/${1:-2}/ 2>/dev/null)
  if echo "$l" | grep -q -E " (DONE|FAILED)$"; then echo "$l"; echo "FINISHED $(TZ=Australia/Perth date)"; exit 0; fi
  sleep 120
done
echo "TIMEOUT $(TZ=Australia/Perth date)"
