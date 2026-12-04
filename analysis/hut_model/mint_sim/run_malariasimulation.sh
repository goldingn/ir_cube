#!/bin/bash
# The full malariasimulation design, detached, then post-processing, then the
# validation runs at MINT's own net parameters and their comparison with MINT.
# Launch with:
#   setsid nohup analysis/hut_model/mint_sim/run_malariasimulation.sh > <output folder>/mint_sim/logs/malariasimulation.log 2>&1 &
# Resume after a crash or kill: the same command. Finished branches are
# skipped (results/malariasimulation/runs/<run>.rds), and burn-ins whose
# state file exists are not rerun.
# Workers: WORKERS (default 8), each one burn-in at a time (burn-in, then its
# 9 branches); burn-ins queued by Sobol index, then stratum, so the burn-ins
# finished at any time are a space-filling design in every stratum.
set -u
CODE=$(cd "$(dirname "$0")" && pwd)   # this folder (code); the run works in the output folder
export HUT_DIR=$(dirname "$CODE")
cd "${HUT_OUT:-$HOME/ir_cube_checks/2026-11-30_epi_impact}/mint_sim"
WORKERS=${WORKERS:-8}
LOGS=logs/malariasimulation
mkdir -p "$LOGS" results/malariasimulation
stamp() { echo "$(date '+%Y-%m-%d %H:%M:%S %Z') $*"; }

# queues of burn-in ids
Rscript -e '
d <- read.csv("results/design.csv")
b <- unique(d[order(d$burn_in_index, d$stratum), "burn_in"])
writeLines(b, "results/malariasimulation/queue_design.txt")
v <- read.csv("results/validation_design.csv")
vb <- unique(v[order(v$burn_in_index, v$stratum), "burn_in"])
writeLines(vb, "results/malariasimulation/queue_validation.txt")'

run_queue() {
  # $1 design csv, $2 queue file; two passes, the second retrying failures
  for pass in 1 2; do
    stamp "queue $2, pass $pass, $WORKERS workers"
    xargs -P "$WORKERS" -I{} sh -c \
      "Rscript '$CODE/run_malsim_group.R' '$1' '{}' >> '$LOGS/{}.log' 2>&1 || echo 'FAILED {}' >> '$LOGS/failures.txt'" \
      < "$2"
  done
}

stamp "start; pid $$"
run_queue results/design.csv results/malariasimulation/queue_design.txt
stamp "design done: $(ls results/malariasimulation/runs | grep -c '^s') runs"
"$CODE/postprocess_malariasimulation.sh" final
stamp "post-processing done"
run_queue results/validation_design.csv results/malariasimulation/queue_validation.txt
stamp "validation runs done: $(ls results/malariasimulation/runs | grep -c '^v') runs"
Rscript "$CODE/validate_mint.R" malariasimulation > logs/validate_mint_malariasimulation.log 2>&1
"$CODE/postprocess_malariasimulation.sh" summary
stamp "all done"
