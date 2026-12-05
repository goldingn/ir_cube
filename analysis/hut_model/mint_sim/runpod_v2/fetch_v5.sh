#!/usr/bin/env bash
# Copy the design-v5 results (runs/, burn_ins/) and the pod job logs from the volume to the working folder.
S3=$(cd "$(dirname "$0")/../../share_v1/runpod" && pwd)/s3.sh   # this repository
L=${HUT_OUT:-$HOME/ir_cube_checks/2026-11-30_epi_impact}/mint_sim   # output folder (paths.R)
$S3 sync --no-progress s3://x48lck7qih/mint_v2/checks/mint_sim/results/malariasimulation_v5/ "$L/results/malariasimulation_v5/" > /dev/null
$S3 sync --no-progress s3://x48lck7qih/mint_v2/jobs/ "$L/runpod_v2/jobs/" > /dev/null
echo "runs: $(ls "$L/results/malariasimulation_v5/runs" | wc -l), burn-ins: $(ls "$L/results/malariasimulation_v5/burn_ins" | wc -l)"
