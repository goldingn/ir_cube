#!/usr/bin/env bash
# aws s3 against a RunPod network volume in EU-RO-1 through its S3 API: the AWS CLI (aws on the PATH) with the profile
# runpod, an S3 API key from the RunPod console in ~/.aws (never in the repository). The volume's id is the bucket.
#   RUNPOD_VOLUME=<volume id> analysis/hut_model/runpod/s3.sh ls s3://<volume id>/hut_model/jobs/
: "${RUNPOD_VOLUME:?set RUNPOD_VOLUME to the network volume id}"
export AWS_RETRY_MODE=standard AWS_MAX_ATTEMPTS=10
exec aws --profile runpod --region eu-ro-1 --endpoint-url https://s3api-eu-ro-1.runpod.io s3 "$@"
