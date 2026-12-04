#!/usr/bin/env bash
# aws s3 against the network volume ir-cube-greta (x48lck7qih, EU-RO-1), with the irpod virtual environment's aws and
# the profile runpod (an S3 API key from the RunPod console)
#   runpod/s3.sh ls s3://x48lck7qih/joint_v4_greta/jobs/<name>/
export AWS_RETRY_MODE=standard AWS_MAX_ATTEMPTS=10
exec "$HOME/.local/share/irpod/venv/bin/aws" --profile runpod --region eu-ro-1 \
  --endpoint-url https://s3api-eu-ro-1.runpod.io s3 "$@"
