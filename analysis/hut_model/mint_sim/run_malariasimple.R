# Run a design with malariasimple, one burn-in and its branches per task, in
# parallel; each burn-in's runs are saved to results/malariasimple/
# <burn_in>.rds (skipped if present, so a rerun resumes), then all are
# combined into results/malariasimple/runs.csv (or validation_runs.csv).
# Usage: Rscript run_malariasimple.R [workers] [design | validation]
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
source(file.path(HUT, "mint_sim/common.R"))
source(file.path(HUT, "mint_sim", "sim_malariasimple.R"))
args <- commandArgs(trailingOnly = TRUE)
workers <- if (length(args) > 0) as.integer(args[1]) else 8
which_design <- if (length(args) > 1) args[2] else "design"
stopifnot(which_design %in% c("design", "validation"))

design <- read.csv(file.path(mint_sim_dir, "results",
                             if (which_design == "design") "design.csv"
                             else "validation_design.csv"))
run_group <- if (which_design == "design") run_burn_in_simple else
  run_validation_simple
out_dir <- results_dir("malariasimple")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
groups <- split(design, design$burn_in)
groups <- groups[order(sapply(groups, function(g) g$burn_in_index[1]),
                       sapply(groups, function(g) g$stratum[1]))]
t0 <- Sys.time()
done <- parallel::mclapply(groups, function(g) {
  file <- file.path(out_dir, paste0(g$burn_in[1], ".rds"))
  if (!file.exists(file)) {
    saveRDS(run_group(g), file)
  }
  file
}, mc.cores = workers, mc.preschedule = FALSE)
failed <- !vapply(done, is.character, logical(1))
if (any(failed)) {
  stop(sum(failed), " burn-ins failed: ",
       paste(unique(unlist(done[failed])), collapse = "; "))
}
runs <- do.call(rbind, lapply(unlist(done), readRDS))
write.csv(runs, file.path(out_dir, if (which_design == "design") "runs.csv"
                          else "validation_runs.csv"),
          row.names = FALSE)
cat("malariasimple:", nrow(runs), "runs in",
    format(round(difftime(Sys.time(), t0, units = "mins"), 1)), "\n")
