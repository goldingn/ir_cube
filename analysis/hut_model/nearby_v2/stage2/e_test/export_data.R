# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# e-test: stage 1's Stan data (../../runpod/data/) for the baseline and 25 km +-3 y ranges (all-data fit and the 20
# leave-one-site-out folds), with the (population, pyrethroid) pairs of the fit's own bioassays added (Q, pair_b).
# Writes runpod/data/<range>__<fold>.rds and runpod/tasks.csv.
here <- "/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/nearby_v2"
files <- list.files(file.path(here, "runpod", "data"), pattern = "^(base|r25w3)__.*\\.rds$")
tasks <- data.frame()
for (f in files) {
  d <- readRDS(file.path(here, "runpod", "data", f))
  key <- paste(d$pop_b, d$pyr_b)
  d$Q <- length(unique(key)); d$pair_b <- match(key, unique(key))
  saveRDS(d, file.path(here, "stage2", "e_test", "runpod", "data", f))
  tasks <- rbind(tasks, data.frame(name = sub("\\.rds$", "", f), NN = d$NN, NB = d$NB))
}
write.csv(tasks, file.path(here, "stage2", "e_test", "runpod", "tasks.csv"), row.names = FALSE)
cat(nrow(tasks), "tasks\n")
