# Paths for the hut-trial model and the Fig. 5 analysis (#75). Run scripts from the repository root, or set HUT_DIR.
#   HUT      this folder: code and input data
#   HUT_OUT  outputs, not in git (environment variable HUT_OUT): model data, fits, results, figures, logs, simulations
#   epi_dir("figures"), epi_dir("outputs")  in the repository: Fig. 5's supplementary figures (figures/epi_impact, in
#            git), and the logs and tables of the statistics the docs quote (outputs/epi_impact, not in git)
HUT <- normalizePath(Sys.getenv("HUT_DIR", "analysis/hut_model"), mustWork = TRUE)
HUT_OUT <- path.expand(Sys.getenv("HUT_OUT", "~/ir_cube_checks/hut_model_final"))
out_dir <- function(...) { d <- file.path(HUT_OUT, ...); dir.create(d, recursive = TRUE, showWarnings = FALSE); d }
epi_dir <- function(root) { d <- file.path(root, "epi_impact"); dir.create(d, recursive = TRUE, showWarnings = FALSE); d }
# the fits: the final model, and the k-form comparison (mortality only)
FIT <- "final"
KFORM_FITS <- c(spline = "kform_spline", linear = "kform_linear", churcher_fixed = "kform_churcher_fixed",
                churcher_refit = "kform_churcher_refit", nash_logistic = "kform_nash_logistic")
