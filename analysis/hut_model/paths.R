# Paths for the hut-trial model and the Fig. 5 analysis (#75). Run scripts from the repository root, or set HUT_DIR.
#   HUT      this folder: code and input data
#   HUT_OUT  large outputs, not in git (environment variable HUT_OUT, required): model data, fits, marginal
#            likelihoods, simulations, and the tables one step passes to the next
#   FIGS     the supplement's hut-model figures, in git: figures/hut_model in the repository
#   STATS    the statistics and logs the documents quote, not in git: outputs/hut_model in the repository
#   epi_dir("figures"), epi_dir("outputs")  the same for Fig. 5's supplement: figures/epi_impact (in git) and
#            outputs/epi_impact (not in git)
#   step_file(name, dir), write_step(x, name, dir, docs)  a table one step passes to the next: read from
#            HUT_OUT/<dir> (default results), written there and copied to docs (default STATS) for the documents
HUT <- normalizePath(Sys.getenv("HUT_DIR", "analysis/hut_model"), mustWork = TRUE)
if (Sys.getenv("HUT_OUT") == "") {
  stop("Set the environment variable HUT_OUT to the folder of the hut model's large outputs (model data, fits, ",
       "marginal likelihoods, simulations), e.g. HUT_OUT=~/ir_cube_checks/hut_model_greta", call. = FALSE)
}
HUT_OUT <- path.expand(Sys.getenv("HUT_OUT"))
FIGS <- file.path(dirname(dirname(HUT)), "figures", "hut_model")
STATS <- file.path(dirname(dirname(HUT)), "outputs", "hut_model")
out_dir <- function(...) { d <- file.path(HUT_OUT, ...); dir.create(d, recursive = TRUE, showWarnings = FALSE); d }
fig_file <- function(name) { dir.create(FIGS, recursive = TRUE, showWarnings = FALSE); file.path(FIGS, name) }
stat_file <- function(name) { dir.create(STATS, recursive = TRUE, showWarnings = FALSE); file.path(STATS, name) }
epi_dir <- function(root) { d <- file.path(dirname(dirname(HUT)), root, "epi_impact"); dir.create(d, recursive = TRUE, showWarnings = FALSE); d }
step_file <- function(name, dir = "results") file.path(out_dir(dir), name)
write_step <- function(x, name, dir = "results", docs = STATS) {
  readr::write_csv(x, step_file(name, dir))
  dir.create(docs, recursive = TRUE, showWarnings = FALSE); readr::write_csv(x, file.path(docs, name))
}
# the fits: the final model, and the k-form comparison (mortality only)
FIT <- "final"
KFORM_FITS <- c(spline = "kform_spline", linear = "kform_linear", churcher_fixed = "kform_churcher_fixed",
                churcher_refit = "kform_churcher_refit", nash_logistic = "kform_nash_logistic")
