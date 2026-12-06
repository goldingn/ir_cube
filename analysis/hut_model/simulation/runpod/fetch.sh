#!/usr/bin/env bash
# Copy the simulation results (runs/, burn_ins/) and the pod jobs' logs from the network volume RUNPOD_VOLUME to
# HUT_OUT/sim (runpod/s3.sh).
#   RUNPOD_VOLUME=<volume id> bash analysis/hut_model/simulation/runpod/fetch.sh   (from the repository root)
set -eu
hut=${HUT_DIR:-analysis/hut_model}
out=$(Rscript -e "source('$hut/paths.R'); cat(HUT_OUT)")/sim
s3=$hut/runpod/s3.sh
for d in runs burn_ins; do "$s3" sync --no-progress "s3://$RUNPOD_VOLUME/sim/out/sim/$d/" "$out/$d/" > /dev/null; done
"$s3" sync --no-progress "s3://$RUNPOD_VOLUME/sim/jobs/" "$out/jobs/" > /dev/null
echo "runs: $(ls "$out/runs" | wc -l), burn-ins: $(ls "$out/burn_ins" | wc -l)"
