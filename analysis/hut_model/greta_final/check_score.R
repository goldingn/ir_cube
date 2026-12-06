# Are a greta fit's draws from its target? Under the target density p on the free state, E[d log p / d x_i] = 0 for
# every free coordinate x_i (the score identity; the free state is unbounded, so there are no boundary terms). The
# gradient of the log density (with Jacobians) at every draw of a fit, by the fit's own frozen model.R; per coordinate
# its mean over draws, over its Monte Carlo SE (posterior::mcse_mean from the chains): z-scores that should look
# standard normal. 2 TensorFlow threads, < 4 GB.
#   Rscript analysis/hut_model/greta_final/check_score.R <job> [coordinates to list]   (from the repository root)
# Writes outputs/score_<job>.csv.
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
source(file.path(HUT, "..", "..", "R", "greta_setup.R"))
start_greta(threads = 2)
GF <- file.path(HUT_OUT, "greta_final")
args <- commandArgs(TRUE)
job <- args[1]
source(file.path(GF, "jobs", job, "model.R"))         # the fit's own model
fit <- readRDS(file.path(GF, "jobs", job, "fit.rds"))
d <- readRDS(file.path(GF, "jobs", job, "data", paste0(fit$settings$fit, ".rds")))
built <- build_hut_model(d, fit$settings$k_form)
dag <- built$model$dag
tf <- tensorflow::tf
`%as%` <- tensorflow::`%as%`
free_blocks <- dag$example_parameters(free = TRUE)
stopifnot(identical(unname(vapply(free_blocks, length, 1L)), fit$layout$size))
col_names <- unlist(Map(function(v, n) if (n == 1) v else sprintf("%s[%d]", v, seq_len(n)), fit$layout$variable,
                        fit$layout$size))
grad_of <- function(x) {
  x <- tf$Variable(x, dtype = tf$float64)
  with(tf$GradientTape() %as% tape, {
    lp <- dag$tf_log_prob_function(x)$adjusted
  })
  as.matrix(tape$gradient(lp, x))
}
# gradient at every draw, per chain (iterations x coordinates)
grads <- lapply(fit$free, function(chain) {
  do.call(rbind, lapply(split(seq_len(nrow(chain)), ceiling(seq_len(nrow(chain)) / 250)),
                        function(rows) grad_of(chain[rows, , drop = FALSE])))
})
arr <- simplify2array(grads)                           # iterations x coordinates x chains
z <- vapply(seq_along(col_names), function(i) {
  g <- arr[, i, ]
  mean(g) / posterior::mcse_mean(g)
}, 1)
out <- data.frame(coordinate = col_names, mean_gradient = apply(arr, 2, mean), z = z)
write.csv(out, file.path(GF, "outputs", paste0("score_", job, ".csv")), row.names = FALSE)
cat(job, ": ", length(z), " coordinates; |z| > 2: ", sum(abs(z) > 2), ", > 3: ", sum(abs(z) > 3), ", > 4: ", sum(abs(z) > 4),
    "; largest ", paste(sprintf("%s %.1f", col_names[order(-abs(z))[1:8]], z[order(-abs(z))[1:8]]), collapse = ", "), "\n",
    sep = "")
if (length(args) > 1) print(out[out$coordinate %in% args[-1], ], digits = 3)
