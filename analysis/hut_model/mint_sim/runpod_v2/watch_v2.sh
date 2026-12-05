#!/usr/bin/env bash
# End watcher for a design-v2 pod job: polls the volume every 60 s; exits on <p>.DONE / <p>.FAILED (exit 0 / 1), when
# neither <p>.started nor <p>.log exists after 35 min (2), or after <max_minutes> (default 300; 3). <p> (arg 3) is the
# marker prefix: job, or job2 for the runner relaunched on pod b.
S3=$(cd "$(dirname "$0")/../../share_v1/runpod" && pwd)/s3.sh   # this repository
name=${1:?job}; max=${2:-300}; p=${3:-job}; remote=s3://x48lck7qih/mint_v2/jobs/$name/; t0=$(date +%s)
while true; do
  l=$($S3 ls "$remote" 2>/dev/null || true); el=$(( ($(date +%s) - t0) / 60 ))
  if grep -q " $p.DONE\$" <<< "$l"; then echo "$name DONE $(date '+%H:%M AWST')"; $S3 cp "${remote}$p.log" - | tail -5; exit 0; fi
  if grep -q " $p.FAILED\$" <<< "$l"; then echo "$name FAILED $(date '+%H:%M AWST')"; $S3 cp "${remote}$p.log" - | tail -30; exit 1; fi
  if ! grep -q -e " $p.started\$" -e " $p.log\$" <<< "$l" && [ $el -ge 35 ]; then echo "$name not started after $el min"; exit 2; fi
  [ $el -ge $max ] && { echo "$name still running after $el min"; exit 3; }
  sleep 60
done
