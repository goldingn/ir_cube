f <- readRDS("../fits/f3a_splPDEN.rds"); dr <- f$draws; v <- function(x) as.matrix(x)
for (b in list(c("sigma_0", "z_r0"), c("sigma_eps0", "z_eps0"), c("sigma_x", "z_rx"), c("sigma_epsx", "z_epsx"),
               c("sigma_xi", "z_xi"), c("sigma_f", "z_f"), c("sigma_nu", "z_nu"))) {
  ls <- log(as.numeric(dr[[b[1]]])); z <- v(dr[[b[2]]])
  r1 <- cor(ls, z); r2 <- cor(ls, log(abs(z)))
  sdz <- apply(z, 2, sd)
  cat(sprintf("%-10s r(ls,z_j) range %+.2f..%+.2f; r(ls,log|z_j|) min %+.2f; groups with sd(z)<0.5: %d; quantiles log s %s\n", b[1],
              min(r1), max(r1), min(r2), sum(sdz < 0.5), paste(round(quantile(ls, c(.005, .025, .5, .975)), 2), collapse = " ")))
}
# cross-correlations of the low-ESS sigmas with all scalar parameters
sc <- sapply(dr[sapply(dr, function(x) NCOL(as.matrix(x)) == 1)], as.numeric)
sc <- cbind(sc, lsx = log(sc[, "sigma_x"]), lsex = log(sc[, "sigma_epsx"]), lse0 = log(sc[, "sigma_eps0"]), ls0 = log(sc[, "sigma_0"]), lrho = qlogis(sc[, "rho_h"]))
R <- cor(sc)
for (p in c("lsx", "lsex", "lse0", "ls0", "lrho", "mu_x", "eta_chl", "ell_D")) { r <- R[p, ]; r <- r[order(-abs(r))][2:7]; cat(p, ":", paste(names(r), round(r, 2), collapse = "  "), "\n") }
