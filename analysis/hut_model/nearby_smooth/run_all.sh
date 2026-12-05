#!/bin/bash
# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# All fits on the box, one Rscript at a time, each in its own capped scope (8 GB, 4 cores). Run detached in tmux.
# 1. linear (nearby_v2) refits on the cleaned nearby set, first pass, then nearby_v2's refit rule on flagged fits
# 2. monotone fits (fit.R applies the same refit rule itself)
D=/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/nearby_smooth
SCOPE=(systemd-run --user --scope -p MemoryMax=8G -p CPUQuota=400%)
cd "$D/linear" || exit 1
"${SCOPE[@]}" Rscript fit_linear.R $(cat data/tasks.txt) > "$D/logs/linear_pass1.log" 2>&1
"${SCOPE[@]}" Rscript -e 'f <- list.files("fits", full.names = TRUE); d <- do.call(rbind, lapply(f, function(x) readRDS(x)$diag)); b <- d$name[d$divergences > 0 | d$max_rhat > 1.01 | d$min_bulk_ess < 400 | d$min_tail_ess < 400]; writeLines(b, "refit_list.txt")' > /dev/null 2>&1
if [ -s refit_list.txt ]; then
  WARM=2000 DRAWS=2000 ADAPT=0.99 "${SCOPE[@]}" Rscript fit_linear.R $(cat refit_list.txt) > "$D/logs/linear_refit.log" 2>&1
fi
cd "$D" || exit 1
"${SCOPE[@]}" Rscript fit.R $(cat data/tasks.txt) > "$D/logs/monotone.log" 2>&1
echo "ALL DONE $(date)" >> "$D/logs/monotone.log"
