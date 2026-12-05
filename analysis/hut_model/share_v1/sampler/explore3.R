f <- readRDS("../fits/f3a_splPDEN.rds"); dr <- f$draws; v <- function(x) as.matrix(x); n <- function(x) as.numeric(x)
d <- readRDS("../runpod/data/f3a_splPDEN.rds"); e1 <- d$era_t == 1
for (pr in list(c("sigma_x", "sigma_epsx"), c("sigma_0", "sigma_eps0"))) {
  a <- n(dr[[pr[1]]]); b <- n(dr[[pr[2]]])
  lV <- log(a^2 + b^2); lr <- qlogis(a^2 / (a^2 + b^2))
  cat(pr, ": r(log a, log b)", round(cor(log(a), log(b)), 2), " r(log V, logit rho)", round(cor(lV, lr), 2),
      " sd log V", round(sd(lV), 2), " sd logit rho", round(sd(lr), 2), " q logit rho", round(quantile(lr, c(.01, .5, .99)), 1), "\n")
}
# shears: intercept against the scaled mean of its non-centred effects
sh <- function(m, s, z) { zb <- rowMeans(z); w1 <- zb * sqrt(ncol(z)); mp <- m + s * zb
  c(r_before = cor(m, s * zb), r_after = cor(mp, w1), sd_m = sd(m), sd_mp = sd(mp)) }
print(round(rbind(alpha_site = sh(n(dr$alpha), n(dr$sigma_0), v(dr$z_r0)),
                  mux_early = sh(n(dr$mu_x), n(dr$sigma_epsx), v(dr$z_epsx)[, e1]),
                  muf_early = sh(n(dr$mu_f), n(dr$sigma_f), v(dr$z_f)[, e1])), 2))
