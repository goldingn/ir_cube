# within-chain correlations of the slow SDs (log scale) with every sampled parameter (unconstrained scale) in b0
suppressMessages(library(rstan))
fit <- readRDS("jobs/b0/fits/f3a_splPDEN_b0.rds")$fit
a <- as.array(fit); p <- dimnames(a)[[3]]
p <- p[!grepl("^(k\\[|ll_|lp__|c_spl|ell_D$|m\\[)", p)]
u <- function(nm) { y <- a[, , nm]; if (all(y > 0) && all(y < 1) && grepl("^(phi|rho)", nm)) qlogis(y) else if (all(y > 0) && !grepl("^z_", nm)) log(y) else y }
cen <- function(y) sweep(y, 2, colMeans(y))
X <- sapply(p, function(nm) as.numeric(cen(u(nm))))
add <- function(nm, v) X <<- cbind(X, setNames(as.data.frame(as.numeric(cen(v))), nm) |> as.matrix())
for (b in c("z_r0", "z_eps0", "z_rx", "z_epsx", "z_f", "z_xi")) {
  pp <- grep(paste0("^", b, "\\["), dimnames(a)[[3]], value = TRUE)
  Z <- simplify2array(lapply(pp, function(q) a[, , q]))
  add(paste0("logn_", b), log(sqrt(apply(Z^2, c(1, 2), sum))))
}
R <- cor(X)
for (s in c("sigma_x", "sigma_epsx", "sigma_eps0", "sigma_0", "rho_h")) { r <- R[s, ]; r <- r[names(r) != s]; r <- r[order(-abs(r))][1:8]; cat(s, ":", paste(names(r), round(r, 2), collapse = "  "), "\n") }
