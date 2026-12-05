# Posterior structure of the f3a_splPDEN fit from its saved (chain-permuted) draws; chains agree (max Rhat 1.006),
# so pooled correlations describe the posterior
f <- readRDS("../fits/f3a_splPDEN.rds"); dr <- f$draws
d <- readRDS("../runpod/data/f3a_splPDEN.rds")
cat("T", d$T, "S", d$S, "K", d$K, "NP", d$NP, "A", d$A, "early trials", sum(d$era_t), "NBS", d$NBS, "\n")
v <- function(x) as.matrix(x)
e1 <- d$era_t == 1
blk <- function(s, z) cbind(ls = log(s), lz = log(sqrt(rowSums(v(z)^2))), zbar = rowMeans(v(z)))
cat("\n-- non-centred blocks: contraction (median post SD of z), r(log sigma, log ||z||), r(log sigma, mean z)\n")
for (b in list(c("sigma_0", "z_r0"), c("sigma_eps0", "z_eps0"), c("sigma_x", "z_rx"), c("sigma_epsx", "z_epsx"),
               c("sigma_xi", "z_xi"), c("sigma_f", "z_f"), c("sigma_nu", "z_nu"), c("sigma_c", "z_c"))) {
  s <- dr[[b[1]]]; z <- v(dr[[b[2]]])
  m <- blk(s, z)
  cat(sprintf("%-10s n=%3d  contraction %.2f  r(ls,l||z||) %+.2f  r(ls,zbar) %+.2f  post mean log s %.2f sd %.2f\n", b[1], ncol(z),
              median(apply(z, 2, sd)), cor(m[, 1], m[, 2]), cor(m[, 1], m[, 3]), mean(m[, 1]), sd(m[, 1])))
}
H <- list(alpha = dr$alpha, ls0 = log(dr$sigma_0), lse0 = log(dr$sigma_eps0), lsx = log(dr$sigma_x),
           lsex = log(dr$sigma_epsx), lsxi = log(dr$sigma_xi), leta_chl = log(dr$eta_chl), lellB = log(dr$ell_B),
           lellD = log(dr$ell_D), lgphi = qlogis(dr$phi), lgphiE = qlogis(dr$phi_E), c1 = dr$c1_s, ltau = log(dr$tau_s),
           cNB = v(dr$c_spl)[, ncol(v(dr$c_spl))], lsnu = log(dr$sigma_nu), mu_x = dr$mu_x, mu_f = dr$mu_f,
           lgrho_h = qlogis(dr$rho_h), lsf = log(dr$sigma_f), lT1 = log(dr$T_half[,1]), lT2 = log(dr$T_half[,2]), lT3 = log(dr$T_half[,3]), bf1 = dr$beta_f[,1], bf2 = dr$beta_f[,2], bf3 = dr$beta_f[,3], bf4 = dr$beta_f[,4], gf1 = dr$gamma_f[,1], gf2 = dr$gamma_f[,2], gf3 = dr$gamma_f[,3],
           bg0_site = rowMeans(v(dr$z_r0)) * dr$sigma_0, bg0_trial = rowMeans(v(dr$z_eps0)) * dr$sigma_eps0,
           x_site = rowMeans(v(dr$z_rx)) * dr$sigma_x, x_trial = rowMeans(v(dr$z_epsx)) * dr$sigma_epsx,
           x_trial_early = rowMeans(v(dr$z_epsx)[, e1, drop = FALSE]) * dr$sigma_epsx,
           x_trial_late = rowMeans(v(dr$z_epsx)[, !e1, drop = FALSE]) * dr$sigma_epsx,
           xi_mean = rowMeans(v(dr$z_xi)) * dr$sigma_xi, nu_mean = rowMeans(v(dr$z_nu)) * dr$sigma_nu,
           f_trial = rowMeans(v(dr$z_f)) * dr$sigma_f, f_trial_early = rowMeans(v(dr$z_f)[, e1, drop = FALSE]) * dr$sigma_f)
H <- sapply(H, as.numeric); R <- cor(H)
cat("\n-- pairs with |r| > 0.4\n")
ix <- which(abs(R) > 0.4 & upper.tri(R), arr.ind = TRUE)
o <- order(-abs(R[ix]))
for (i in o) cat(sprintf("%-15s %-15s %+.2f\n", rownames(R)[ix[i, 1]], colnames(R)[ix[i, 2]], R[ix[i, 1], ix[i, 2]]))
cat("\n-- blocks (hclust on 1-|r|, cut 0.5)\n")
cl <- cutree(hclust(as.dist(1 - abs(R)), "average"), h = 0.5)
for (k in unique(cl)) { m <- names(cl)[cl == k]; if (length(m) > 1) cat(sprintf("mean|r| %.2f: %s\n", mean(abs(R[m, m][upper.tri(R[m, m])])), paste(m, collapse = " "))) }
cat("\n-- PCA of standardised H: smallest eigenvalues\n")
ev <- eigen(cor(H)); print(round(tail(ev$values, 6), 3))
for (j in ncol(H):(ncol(H) - 2)) { w <- ev$vectors[, j]; names(w) <- colnames(H); print(round(w[abs(w) > 0.2], 2)) }
