# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# The sampler's measured state for one greta fit (fit.R's fit.rds), by the mcmc-sampler-tuning skill's steps 1, 2 and
# 5 (its scripts/hmc_diagnostics.R): numerical rejections; the tuned scales against the posterior SDs, the
# trajectory length in posterior SDs and the lag-1 autocorrelation of each free parameter; the within-chain
# correlations of the hyperparameters (free scale) and of summaries of the latent blocks (each z block's log norm and
# mean), grouped into blocks; and the efficiency row (max R-hat, bulk ESS of the hyperparameters, ESS per second of
# sampling). Plain R, small.
#   Rscript analyse_fit.R <fit> <change made>    (fit: the directory under jobs/, e.g. podA/b0_base)
# Appends the row to outputs/tuning_table.csv and writes outputs/state_<job>.csv (per free parameter).
G <- "/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/joint_v4_greta"
source("/home/nick/.claude/skills/mcmc-sampler-tuning/scripts/hmc_diagnostics.R")
args <- commandArgs(TRUE)
fit_dir <- args[1]; change <- if (length(args) > 1) args[2] else ""
job <- basename(fit_dir)
fit <- readRDS(file.path(G, "jobs", fit_dir, "fit.rds"))

# free-state column names, from the layout (variable and element)
col_names <- unlist(Map(function(v, n) if (n == 1) v else sprintf("%s[%d]", v, seq_len(n)),
                        fit$layout$variable, fit$layout$size))
free <- lapply(fit$free, function(x) { colnames(x) <- col_names; x })
latent <- rep(fit$layout$size > 4, fit$layout$size)   # the latent blocks (sites, trials, populations, arms)
hyper <- col_names[!latent]

# step 1: rejections and sampler state (per free parameter)
n_draws <- nrow(free[[1]]) * length(free)
p <- fit$sampler
x <- do.call(rbind, free)
posterior_sd <- apply(x, 2, sd)
step <- p$epsilon * p$diag_sd / sum(p$diag_sd)
L_mid <- mean(c(p$Lmin, p$Lmax))
lag1 <- rowMeans(vapply(free, function(r) apply(r, 2, function(v) acf(v, 1, plot = FALSE)$acf[2]),
                        numeric(ncol(x))))
moved <- vapply(free, function(r) mean(rowSums(abs(diff(r))) > 0), 1)
state <- data.frame(parameter = col_names, diag_over_posterior = p$diag_sd / posterior_sd,
                    trajectory_over_posterior = step * L_mid / posterior_sd, lag1 = lag1,
                    posterior_sd = posterior_sd, diag_sd = p$diag_sd)
write.csv(state, file.path(G, "outputs", paste0("state_", job, ".csv")), row.names = FALSE)

# step 2: correlations within chains, of the hyperparameters and the latent blocks' summaries
summaries <- lapply(free, function(r) {
  blocks <- fit$layout$variable[fit$layout$size > 4]
  s <- do.call(cbind, lapply(blocks, function(b) {
    z <- r[, grepl(paste0("^", b, "\\["), col_names), drop = FALSE]
    cbind(log(sqrt(rowSums(z^2))), rowMeans(z))
  }))
  colnames(s) <- c(rbind(paste0("lognorm_", blocks), paste0("mean_", blocks)))
  cbind(r[, hyper], s)
})
correlation <- within_chain_cor(summaries)
blocks <- correlated_blocks(correlation, min_r = 0.5)

# step 5: efficiency, on the hyperparameters' constrained draws (traced), over sampling seconds
# the model's main parameters, as traced in every parameterisation
main <- c("mu_bar", "m", "beta_year", "sigma_c", "sigma_b", "alpha", "delta0", "sigma_0", "sigma_eps0", "sigma_x",
          "sigma_epsx", "sigma_xi", "psi0", "psi1", "kappa", "theta", "lambda", "tau", "rho_h")
traced <- lapply(fit$draws, function(m) m[, sub("\\[.*$", "", colnames(m)) %in% main, drop = FALSE])
eff <- efficiency_row(job, traced, fit$sampling_seconds)
ess <- vapply(colnames(traced[[1]]), function(n) {
  posterior::ess_bulk(vapply(traced, function(m) m[, n], numeric(nrow(traced[[1]]))))
}, 1)
row <- data.frame(fit = job, change = change, L = sprintf("%d-%d", p$Lmin, p$Lmax),
                  warmup_s = round(fit$warmup_seconds), sampling_s = round(fit$sampling_seconds),
                  draws = n_draws, rejections_share = fit$numerical_rejections / n_draws,
                  max_rhat = eff$max_rhat, lp_rhat = fit$check$lp_rhat,
                  max_rhat_all = max(fit$check$rhat, na.rm = TRUE), min_ess = eff$min_ess,
                  min_ess_par = names(which.min(ess)), median_ess = eff$median_ess,
                  min_ess_per_s = eff$min_ess_per_s, median_ess_per_s = eff$median_ess_per_s,
                  min_ess_per_s_total = eff$min_ess / (fit$warmup_seconds + fit$sampling_seconds),
                  # hardware-free: leapfrog steps of sampling (all chains at once), and ESS per 1000 of them
                  ms_per_step = 1000 * fit$sampling_seconds / (fit$settings$samples * L_mid),
                  min_ess_per_1000_steps = 1000 * eff$min_ess / (fit$settings$samples * L_mid),
                  median_ess_per_1000_steps = 1000 * eff$median_ess / (fit$settings$samples * L_mid),
                  epsilon_whitened = p$epsilon / sum(p$diag_sd),
                  traj_median = median(state$trajectory_over_posterior),
                  traj_min = min(state$trajectory_over_posterior),
                  lag1_median = median(lag1), lag1_hyper_median = median(lag1[!latent]),
                  share_moved = mean(moved))
table_file <- file.path(G, "outputs", "tuning_table.csv")
old <- if (file.exists(table_file)) read.csv(table_file) else NULL
write.csv(rbind(old[old$fit != job, , drop = FALSE], row), table_file, row.names = FALSE)

options(width = 160)
cat("== ", job, ": ", change, "\n", sep = "")
print(t(row[, -(1:3)]), quote = FALSE)
cat("\nper chain mean log density:", round(fit$check$chains$lp_mean), " stuck:", fit$check$chains$stuck, "\n")
cat("\nsampler state, hyperparameters (free scale):\n")
print(signif(state[!latent, -1], 3), row.names = FALSE)
rownames_hyper <- state$parameter[!latent]
cat("rows:", paste(rownames_hyper, collapse = ", "), "\n")
cat("\nlatent blocks: median diag/posterior, median trajectory/posterior, median lag1\n")
print(do.call(rbind, lapply(split(state[latent, ], sub("\\[.*$", "", state$parameter[latent])), function(s)
  signif(c(diag = median(s$diag_over_posterior), traj = median(s$trajectory_over_posterior),
           traj_min = min(s$trajectory_over_posterior), lag1 = median(s$lag1)), 3))))
cat("\ncorrelated blocks (|r| >= 0.5, within chains):\n")
print(blocks, row.names = FALSE)
cat("\nlargest within-chain correlations:\n")
r <- correlation; r[upper.tri(r, diag = TRUE)] <- NA
top <- head(order(-abs(r)), 15)
print(data.frame(a = rownames(r)[row(r)[top]], b = colnames(r)[col(r)[top]], r = round(r[top], 2)), row.names = FALSE)
cat("\nbulk ESS by hyperparameter:\n")
print(round(sort(ess)))
