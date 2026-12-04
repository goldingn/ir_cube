# A short plain-text summary of one simulator's results so far:
# results/<simulator>/SUMMARY.txt. Reads what exists: runs done, timing, the
# emulator's held-out error, the break-even k* table, the Fig. 5 test
# render's class shares, the validation against MINT.
# Usage: Rscript summary.R <simulator> [mode]
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
suppressMessages(library(tidyverse))
source(file.path(HUT, "mint_sim/common.R"))
source(file.path(HUT, "mint_sim", "load_runs.R"))
args <- commandArgs(trailingOnly = TRUE)
simulator <- args[1]
mode <- if (length(args) > 1) args[2] else ""
dir <- results_dir(simulator)
out <- character()
add <- function(...) out <<- c(out, paste0(...))
awst <- function(t) format(t, "%Y-%m-%d %H:%M", tz = "Australia/Perth")

add(simulator, " results (", mode, "), written ", awst(Sys.time()), " AWST")
design <- read_csv(file.path(mint_sim_dir, "results", "design.csv"),
                   show_col_types = FALSE)
runs <- tryCatch(load_runs(simulator), error = function(e) NULL)
if (!is.null(runs)) {
  add("Design: ", n_distinct(runs$burn_in), " of ",
      n_distinct(design$burn_in), " burn-ins complete (", nrow(runs),
      " of ", nrow(design), " runs); per stratum: ",
      paste(table(runs$stratum[runs$branch == 0]), collapse = " "))
  if ("branch_seconds" %in% names(runs)) {
    add("Mean wall time per run (s): burn-in (6 years) ",
        round(mean(unique(runs$burn_seconds))), ", no-net branch (3 years) ",
        round(mean(runs$branch_seconds[runs$branch == 0])),
        ", net branch (3 years) ",
        round(mean(runs$branch_seconds[runs$branch > 0])))
  }
}
read_if <- function(file) {
  if (file.exists(file)) read_csv(file, show_col_types = FALSE) else NULL
}
v <- read_if(file.path(dir, "emulator_validation.csv"))
if (!is.null(v)) {
  add("")
  add("Emulator held-out error (5-fold CV by burn-in; y = log(cases with",
      " nets / without), no units; e = cases averted relative to the",
      " burn-in's branch 8, no units; prevalence on the logit scale):")
  out <- c(out, capture.output(print(as.data.frame(v), digits = 3,
                                     row.names = FALSE)))
}
pct <- function(x) if_else(x >= 1, "none", sprintf("%.1f", 100 * x))
sets <- c(hazard = "", hazard_no_pbo = "_hazard_no_pbo",
          bma_both_forms = "_bma_both_forms", bma_logistic = "_bma_logistic",
          F = "_F")
set_labels <- c(
  hazard = "hazard (additive-hazard hut-trial model; main)",
  hazard_no_pbo = "hazard_no_pbo (the same model without the PBO arms)",
  bma_both_forms = paste("bma_both_forms (earlier joint model, average across",
                         "both of Nash's forms)"),
  bma_logistic = "bma_logistic (model average of the logistic scenarios)",
  F = "F (logistic general scenario)")
for (set in names(sets)) {
  k <- read_if(file.path(dir, paste0("k_star", sets[[set]], ".csv")))
  if (is.null(k)) {
    next
  }
  add("")
  add("Break-even k* (bioassay mortality, %) by PfPR2-10 (%), hut mortality",
      " draws ", set_labels[[set]],
      ": posterior median [95% interval]; P(none), the share of draws where",
      " dual-AI nets are the better buy at every k; MINT's k* (at PfPR0-5):")
  add(sprintf("  %2.0f: %s [%s, %s], P(none) %.2f; MINT %s",
              100 * k$prevalence, pct(k$median), pct(k$lower),
              pct(k$upper), k$p_none, pct(k$mint)))
}
render_log <- file.path(mint_sim_dir, "logs",
                        paste0("fig5_render_", simulator, ".log"))
if (file.exists(render_log)) {
  lines <- readLines(render_log)
  shares <- grep(paste0("^sim_", simulator, ".*share"), lines, value = TRUE)
  if (length(shares) > 0) {
    add("")
    add("Fig. 5 test render, panel C classes (share: % of the population at",
        " risk in 2025, within the limits of transmission):")
    add(paste0("  ", shares))
  }
  if (any(grepl("^Error|stale or missing", lines))) {
    add("Fig. 5 render error: ", paste(grep("^Error|stale", lines,
                                            value = TRUE), collapse = " | "))
  }
}
m <- read_if(file.path(dir, "validation_mint_summary.csv"))
if (!is.null(m)) {
  add("")
  add("At MINT's own net parameters against MINT's tables (means over strata",
      " and k; differences ours minus MINT, proportions):")
  out <- c(out, capture.output(print(as.data.frame(m), digits = 3,
                                     row.names = FALSE)))
}
writeLines(out, file.path(dir, "SUMMARY.txt"))
cat(out, sep = "\n")
