#!/bin/bash
# Post-processing of the malariasimulation design (also on a partly finished
# design: it uses the burn-ins with every branch done). Modes:
#   final | interim   emulator, curves, the Fig. 5 test render (worktree
#                     /home/nick/Dropbox/github/ir_cube_sim_curves, through
#                     the cache guard), then the summary
#   summary           the summary only (results/malariasimulation/SUMMARY.txt)
set -u
cd /home/nick/ir_cube_checks/2026-11-30_epi_impact/mint_sim
MODE=${1:-final}
GUARD=/home/nick/ir_cube_checks/2026-11-30_epi_impact/mint_sim/run_guarded.R  # a copy of the session scratchpad guard (dual_ai/run_guarded.R)
WORKTREE=/home/nick/Dropbox/github/ir_cube_sim_curves
stamp() { echo "$(date '+%Y-%m-%d %H:%M:%S %Z') $*"; }

if [ "$MODE" != "summary" ]; then
  stamp "post-processing ($MODE): emulator"
  Rscript emulator.R malariasimulation > logs/emulator_malariasimulation.log 2>&1 \
    || stamp "emulator FAILED"
  # hut mortality draw sets: hazard (main; the Fig. 5 render), hazard_no_pbo,
  # bma_both_forms, bma_logistic, F; then the five compared
  for SET in hazard hazard_no_pbo bma_both_forms bma_logistic F; do
    stamp "curves (hut mortality draws $SET)"
    Rscript curves.R malariasimulation "$SET" > "logs/curves_malariasimulation_$SET.log" 2>&1 \
      || stamp "curves $SET FAILED"
  done
  Rscript compare_draw_sets.R malariasimulation > logs/compare_draw_sets_malariasimulation.log 2>&1 \
    || stamp "draw-set comparison FAILED"
  stamp "Fig. 5 test render"
  if [ -f "$GUARD" ]; then
    (cd "$WORKTREE" && Rscript "$GUARD" R/fig_ento_epi_impact.R) \
      > logs/fig5_render_malariasimulation.log 2>&1 || stamp "Fig. 5 render FAILED"
  else
    stamp "guard script missing ($GUARD): Fig. 5 render skipped, not run unguarded"
  fi
fi
Rscript summary.R malariasimulation "$MODE" > logs/summary_malariasimulation.log 2>&1 \
  || stamp "summary FAILED"
stamp "post-processing ($MODE) done"
