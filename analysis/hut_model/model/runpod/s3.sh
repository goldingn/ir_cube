#!/usr/bin/env bash
# aws s3 against the RunPod network volume (VOLUME, default x48lck7qih, in EU-RO-1), with the irpod virtual environment's
# aws and the profile runpod (an S3 API key from the RunPod console, in ~/.aws)
#   model/runpod/s3.sh ls s3://x48lck7qih/hut_model/jobs/<job>/
export AWS_RETRY_MODE=standard AWS_MAX_ATTEMPTS=10
exec "$HOME/.local/share/irpod/venv/bin/aws" --profile runpod --region eu-ro-1 \
  --endpoint-url https://s3api-eu-ro-1.runpod.io s3 "$@"
