#!/usr/bin/env bash
# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
set -eu
s3=~/ir_cube_checks/2026-11-30_epi_impact/dual_ai/share_v1/runpod/s3.sh
W=~/Dropbox/github/ir_cube_epi_impact
D=s3://x48lck7qih/fig5draws
cd $W
$s3 sync --no-progress --follow-symlinks . $D/ir_cube/ --exclude ".git*" --exclude "data/raw/*" --exclude "outputs/*" \
  --exclude "temporary/fig_ento_epi_impact_draws.rds" --exclude "figures/*" --exclude "review/*"
$s3 cp --no-progress outputs/bioassay_rho_hierarchical.csv $D/ir_cube/outputs/bioassay_rho_hierarchical.csv
for f in outputs/two_stage/maps/*.csv; do $s3 cp --no-progress --follow-symlinks "$f" "$D/ir_cube/$f"; done
for t in Alpha-cypermethrin Deltamethrin Permethrin; do
  $s3 sync --no-progress --follow-symlinks outputs/two_stage/maps/$t $D/ir_cube/outputs/two_stage/maps/$t
done
mkdir -p $D 2>/dev/null || true
cd ~/ir_cube_checks/2026-11-30_epi_impact/fig5draws_runpod
$s3 cp --no-progress pod_run.sh $D/pod_run.sh
$s3 sync --no-progress attempts $D/attempts
echo UPLOAD DONE $(date)
