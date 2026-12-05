# Efficiency and divergence summary of a sampler test fit:  Rscript analyse_fit.R jobs/<tag>/fits/f3a_splPDEN_<tag>.rds
suppressMessages({library(rstan); library(posterior)})
x <- readRDS(commandArgs(TRUE)[1]); fit <- x$fit
tag <- sub(".*_(\\w+)\\.rds$", "\\1", commandArgs(TRUE)[1])
sp <- get_sampler_params(fit, inc_warmup = FALSE)
et <- get_elapsed_time(fit)
a <- as.array(fit)                                    # iterations x chains x parameters
hyp <- c("alpha", "sigma_0", "sigma_eps0", "sigma_x", "sigma_epsx", "sigma_xi", "eta_chl", "ell_B", "ell_D", "phi", "phi_E[1]",
         "c1_s[1]", "tau_s[1]", "sigma_nu[1]", "mu_x[1]", "mu_f[1]", "rho_h", "sigma_f[1]", "sigma_c", "sigma_a", "sigma_g",
         "sigma_d", "eta0", "eta1", "T_half[1]", "T_half[2]", "T_half[3]", paste0("beta_f[", 1:4, "]"), paste0("gamma_f[", 1:3, "]"))
hyp <- hyp[hyp %in% dimnames(a)[[3]]]
dv <- as_draws_array(a[, , hyp])
ess <- sapply(hyp, function(p) ess_bulk(extract_variable_matrix(dv, p)))
esst <- sapply(hyp, function(p) ess_tail(extract_variable_matrix(dv, p)))
rh <- sapply(hyp, function(p) rhat(extract_variable_matrix(dv, p)))
allp <- dimnames(a)[[3]]; allp <- allp[!grepl("^(ll_|lp__|k\\[)", allp)]
rh_all <- sapply(allp, function(p) rhat(a[, , p]))
samp_s <- max(et[, "sample"]); warm_s <- max(et[, "warmup"])
lag1 <- sapply(hyp, function(p) mean(sapply(1:dim(a)[2], function(ch) { y <- a[, ch, p]; cor(y[-1], y[-length(y)]) })))
div <- sapply(sp, function(s) sum(s[, "divergent__"]))
cat(sprintf("\n== %s: total %.1f min (warmup max %.1f, sampling max %.1f min); divergent %d (by chain %s); treedepth>=%d: %d\n", tag,
            x$minutes, warm_s / 60, samp_s / 60, sum(div), paste(div, collapse = ","), x$treedepth,
            sum(sapply(sp, function(s) sum(s[, "treedepth__"] >= x$treedepth)))))
cat("step size by chain:", paste(signif(sapply(sp, function(s) s[1, "stepsize__"]), 3), collapse = " "),
    "; mean leapfrog by chain:", paste(round(sapply(sp, function(s) mean(s[, "n_leapfrog__"]))), collapse = " "),
    "; max Rhat (all params)", round(max(rh_all, na.rm = TRUE), 3), "worst", names(which.max(rh_all)), "\n")
cat(sprintf("hyper bulk ESS min %.0f (%s), median %.0f; min ESS/s (sampling) %.2f, median ESS/s %.2f; median lag-1 %.2f\n",
            min(ess), names(which.min(ess)), median(ess), min(ess) / samp_s, median(ess) / samp_s, median(lag1)))
tab <- data.frame(ess_bulk = round(ess), ess_tail = round(esst), ess_per_s = round(ess / samp_s, 2), rhat = round(rh, 3), lag1 = round(lag1, 2))
print(tab[order(tab$ess_bulk), ][1:12, ])
saveRDS(list(tag = tag, ess = ess, esst = esst, rh = rh, samp_s = samp_s, warm_s = warm_s, minutes = x$minutes, div = sum(div),
             lag1 = lag1, step = sapply(sp, function(s) s[1, "stepsize__"]), nleap = sapply(sp, function(s) mean(s[, "n_leapfrog__"]))),
        sub("\\.rds$", "_summary.rds", commandArgs(TRUE)[1]))
# where the divergent iterations sit: standardised offset of their (unconstrained-scale) values from the posterior mean,
# and their percentile, for the hyperparameters and the summaries of the non-centred blocks
if (sum(div) > 0) {
  dflag <- do.call(c, lapply(sp, function(s) s[, "divergent__"] == 1))
  pull <- function(p) as.numeric(a[, , p])
  lg <- function(p) { y <- pull(p); if (all(y > 0) && all(y < 1) && grepl("phi|rho", p)) qlogis(y) else if (all(y > 0)) log(y) else y }
  M <- sapply(hyp, lg)
  for (b in list(c("z_r0", 38), c("z_eps0", 75), c("z_rx", 38), c("z_epsx", 75), c("z_xi", 63), c("z_f", 75), c("z_nu", 20), c("z_c", 73), c("dz_s", 11))) {
    pp <- grep(paste0("^", b[1], "\\["), dimnames(a)[[3]], value = TRUE)
    if (length(pp)) { Z <- sapply(pp, pull); M <- cbind(M, setNames(data.frame(log(sqrt(rowSums(Z^2)))), paste0("log||", b[1], "||"))) }
  }
  M <- as.matrix(M)
  zsc <- (colMeans(M[dflag, , drop = FALSE]) - colMeans(M)) / apply(M, 2, sd)
  pct <- sapply(colnames(M), function(p) mean(ecdf(M[, p])(M[dflag, p])))
  o <- order(-abs(zsc))
  cat("\ndivergent iterations: mean standardised offset (unconstrained scale) and mean percentile, largest offsets first\n")
  print(round(cbind(offset = zsc, pctile = pct)[o[1:15], ], 2))
  cat("\nper-divergence percentiles of the top 6:\n")
  print(round(sapply(colnames(M)[o[1:6]], function(p) ecdf(M[, p])(M[dflag, p])), 2))
}
