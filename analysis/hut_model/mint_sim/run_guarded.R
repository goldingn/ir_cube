# Run a figure script with its caches read-only: stop, rather than
# recompute, if a cache's fingerprint doesn't match
.script_exprs <- parse(commandArgs(TRUE)[1], keep.source = FALSE)
.guarded <- FALSE
for (.expr in .script_exprs) {
  eval(.expr, globalenv())
  if (!.guarded && exists("cached_figure_data", globalenv())) {
    .cached_original <- cached_figure_data
    cached_figure_data <- function(file, compute, args = list(),
                                   sources = character(),
                                   inputs = character()) {
      fingerprint <- figure_fingerprint(compute, args, sources, inputs)
      if (!file.exists(file) ||
          !identical(readRDS(file)$fingerprint, fingerprint)) {
        stop("cache stale or missing, not recomputing: ", file)
      }
      .cached_original(file, compute, args, sources, inputs)
    }
    .guarded <- TRUE
  }
}
