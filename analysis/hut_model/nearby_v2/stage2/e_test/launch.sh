#!/usr/bin/env bash
# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# (stage 2 e-test copy of ../../runpod/launch.sh) Package pod jobs and upload them to the network volume (ir-cube-greta, x48lck7qih, EU-RO-1) under
# s3://x48lck7qih/nearby_v2_stage2/jobs/<job>/. Spreads the 42 fits of runpod/tasks.csv over <npods> jobs with 2 streams
# each (4 chains per fit: 8 vCPU per pod), balancing by data size (largest first, greedy). Each job: compile once,
# then its two streams of pod_fit.R in parallel. Pod start command: bash /workspace/nearby_v2_stage2/pod_run.sh <job>.
#   runpod/launch.sh <prefix> <npods> [<file of fit names: only these>] [<env settings for pod_fit.R, e.g. "WARM=2000 DRAWS=2000 ADAPT=0.99">]
set -euo pipefail
here=/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/nearby_v2/stage2/e_test
prefix=${1:?prefix}; npods=${2:?npods}; only=${3:-}; envs=${4:-}
[[ $envs =~ ^[A-Z0-9=.\ ]*$ ]] || { echo "invalid env settings" >&2; exit 1; }
[[ $prefix =~ ^[A-Za-z0-9][A-Za-z0-9_-]*$ ]] || { echo "invalid prefix" >&2; exit 1; }
streams=$(Rscript -e "
  t <- read.csv('$here/runpod/tasks.csv'); if (nchar('$only')) t <- t[t\$name %in% readLines('$only'), ]; t <- t[order(-(t\$NN + t\$NB)), ]
  ns <- 2 * $npods; load <- numeric(ns); s <- integer(nrow(t))
  for (j in seq_len(nrow(t))) { k <- which.min(load); s[j] <- k; load[k] <- load[k] + 30 + t\$NN[j] + t\$NB[j] }
  for (k in 1:ns) cat(k, paste(t\$name[s == k], collapse = ' '), '\n')")
for p in $(seq 1 "$npods"); do
  job=$here/../jobs/${prefix}$p
  [ ! -e "$job" ] || { echo "job exists: $job" >&2; exit 1; }
  mkdir -p "$job/data" "$job/fits"
  cp "$here/nearby_v2e.stan" "$here/pod_fit.R" "$job/"
  {
    echo 'set -u; status=0; mkdir -p fits'
    echo 'Rscript -e "if (!requireNamespace(\"rstan\", quietly = TRUE)) install.packages(\"rstan\", Ncpus = 8); library(rstan); rstan_options(auto_write = TRUE); invisible(stan_model(\"nearby_v2e.stan\"))" > compile.log 2>&1 || exit 1'
    echo 'echo "compiled $(date -u "+%F %T UTC")"'
    for k in $((2 * p - 1)) $((2 * p)); do
      names=$(awk -v k=$k '$1 == k { $1 = ""; print }' <<< "$streams")
      for n in $names; do cp "$here/runpod/data/$n.rds" "$job/data/"; done
      echo "($envs Rscript pod_fit.R $names > stream_$k.log 2>&1; echo \"stream $k exit \$? \$(date -u '+%F %T UTC')\") &"
    done
    echo 'wait'
    echo 'grep -q "exit [1-9]" job.log && status=1'
    echo 'exit $status'
  } > "$job/job.sh"
  "$here/../runpod/s3.sh" sync --no-progress "$job" "s3://x48lck7qih/nearby_v2_stage2/jobs/${prefix}$p" > /dev/null
  echo "uploaded ${prefix}$p: $(ls "$job/data" | wc -l) fits"
done
"$here/../runpod/s3.sh" cp --no-progress "$here/../runpod/pod_run.sh" s3://x48lck7qih/nearby_v2_stage2/pod_run.sh
