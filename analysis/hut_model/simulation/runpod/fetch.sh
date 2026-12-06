#!/usr/bin/env bash
# Copy the simulation results (runs/, burn_ins/) and the pod jobs' logs from the network volume ir-cube-greta
# (x48lck7qih, EU-RO-1) to <HUT_OUT>/sim, through its S3 API with the AWS CLI profile runpod (an S3 API key from the
# RunPod console, in ~/.aws; never in the repository).
#   bash analysis/hut_model/simulation/runpod/fetch.sh
set -eu
out=${HUT_OUT:-$HOME/ir_cube_checks/hut_model_final}/sim
s3() { AWS_RETRY_MODE=standard AWS_MAX_ATTEMPTS=10 aws --profile runpod --region eu-ro-1 \
  --endpoint-url https://s3api-eu-ro-1.runpod.io s3 "$@"; }
for d in runs burn_ins; do s3 sync --no-progress "s3://x48lck7qih/sim/out/sim/$d/" "$out/$d/" > /dev/null; done
s3 sync --no-progress s3://x48lck7qih/sim/jobs/ "$out/jobs/" > /dev/null
echo "runs: $(ls "$out/runs" | wc -l), burn-ins: $(ls "$out/burn_ins" | wc -l)"
