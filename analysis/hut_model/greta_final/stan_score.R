# The score identity (check_score.R) for a Stan fit: under the target, the mean over posterior draws of the gradient
# of the log density (on Stan's unconstrained scale, with Jacobians) is 0 in every coordinate. Fits the Stan model
# (4 chains, 1000 warmup + 2000 draws, seed as given, adapt_delta 0.8, 4 cores; the compiled model of
# stan_reference.R), then grad_log_prob at every draw; per coordinate the mean gradient over its Monte Carlo SE. < 4 GB.
#   Rscript analysis/hut_model/greta_final/stan_score.R <fit> [seed]   (from the repository root)
# Writes outputs/stan_score_<fit>_seed<seed>.csv.
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
suppressMessages(library(rstan))
GF <- file.path(HUT_OUT, "greta_final")
args <- commandArgs(TRUE)
fit_name <- args[1]; seed <- if (length(args) > 1) as.integer(args[2]) else 2026L
sm <- readRDS(file.path(SV_OUT, "jobs/box_kform_fin/joint_cond.rds"))
d <- readRDS(file.path(GF, "data", paste0("stan_", fit_name, ".rds")))
fit <- sampling(sm, data = d, chains = 4, cores = 4, warmup = 1000, iter = 3000, seed = seed,
                control = list(adapt_delta = 0.8, max_treedepth = 12), refresh = 0)
template <- get_inits(fit)[[1]]
template <- template[seq_len(match("rho_exit", names(template)))]
draws <- rstan::extract(fit, pars = names(template), permuted = FALSE)   # iterations x chains x columns
point <- function(x) lapply(setNames(names(template), names(template)), function(p) {
  t <- template[[p]]
  if (length(t) == 0) return(t)
  cols <- if (p %in% names(x)) p else grep(paste0("^", p, "\\["), names(x), value = TRUE)
  v <- unname(x[cols])
  if (is.null(dim(t))) v else array(v, dim(t))
})
sizes <- vapply(template, length, 1L)
coordinate <- unlist(Map(function(p, n) if (n == 1) p else sprintf("%s[%d]", p, seq_len(n)), names(sizes), sizes))
grads <- array(NA, c(dim(draws)[1], length(coordinate), dim(draws)[2]))
for (ch in seq_len(dim(draws)[2])) for (it in seq_len(dim(draws)[1])) {
  grads[it, , ch] <- grad_log_prob(fit, unconstrain_pars(fit, point(draws[it, ch, ])), adjust_transform = TRUE)
}
z <- vapply(seq_along(coordinate), function(i) mean(grads[, i, ]) / posterior::mcse_mean(grads[, i, ]), 1)
out <- data.frame(coordinate = coordinate, mean_gradient = apply(grads, 2, mean), z = z)
write.csv(out, file.path(GF, "outputs", sprintf("stan_score_%s_seed%d.csv", fit_name, seed)), row.names = FALSE)
cat(fit_name, " seed ", seed, ": ", length(z), " coordinates; |z| > 2: ", sum(abs(z) > 2, na.rm = TRUE), ", > 3: ",
    sum(abs(z) > 3, na.rm = TRUE), ", > 4: ", sum(abs(z) > 4, na.rm = TRUE), "; largest ",
    paste(sprintf("%s %.1f", coordinate[order(-abs(z))[1:8]], z[order(-abs(z))[1:8]]), collapse = ", "), "\n", sep = "")
print(out[out$coordinate %in% c("mu[5]", "beta[5]", "mu_f[1]", "mu_c0[1]"), ], digits = 3)
print(apply(draws[, , c("mu[5]", "beta[5]")], 3, mean))
