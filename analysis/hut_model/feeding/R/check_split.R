# feedsplit identity (#75, 6 Dec 2026): joint_cond.stan with fed_pow 2 (split power). (a) All eight zeta_s = 1 vs
# fed_pow 0 on the feedro data: log density (no Jacobian) minus the eight LogNormal(1 | 0, 0.5) priors, and the gradient
# over every other parameter. (b) Random zeta_s: Xf and Cf against the formula from the saved Hf, Hc and the exposure,
# product and decay pieces (header of joint_cond.stan, fed_pow 2). 20 points.   Rscript check_split.R
suppressMessages({library(rstan); library(dplyr)})
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
rstan_options(auto_write = TRUE)
m <- stan_model(file.path(HUT, "share_v1/joint_cond.stan"))
d0 <- readRDS(file.path(SV_OUT, "runpod/data/f3a_splPDENL_v7_feedro.rds")); stopifnot(d0$fed_pow == 0)
d2 <- d0; d2$fed_pow <- 2L
fx <- function(d) sampling(m, data = d, chains = 1, iter = 1, algorithm = "Fixed_param", refresh = 0, seed = 1)
f0 <- fx(d0); f2 <- fx(d2); np <- get_num_upars(f0); set.seed(13)
ty <- d0$type_a; tr <- d0$trial_a; si <- d0$site_t[tr]; age <- d0$age_a
res <- t(sapply(1:20, function(r) {
  u <- rnorm(np, 0, if (r <= 10) 0.3 else 0.6); p <- constrain_pars(f0, u)
  q <- p[names(p) %in% f2@model_pars]; q$zeta_s <- rep(1, 8); u2 <- unconstrain_pars(f2, q)
  qq <- q; qq$zeta_s <- rep(1.5, 8); jz <- which(unconstrain_pars(f2, qq) != u2)
  a_lp <- log_prob(f2, u2, adjust_transform = FALSE) - log_prob(f0, u, adjust_transform = FALSE) - 8 * dlnorm(1, 0, 0.5, log = TRUE)
  a_gr <- max(abs(grad_log_prob(f2, u2, adjust_transform = FALSE)[-jz] - grad_log_prob(f0, u, adjust_transform = FALSE)))
  z <- exp(rnorm(8, 0, 0.4)); qb <- q; qb$zeta_s <- z; c2 <- constrain_pars(f2, unconstrain_pars(f2, qb))
  lx <- c2$sigma_x * c2$z_rx[si] + c2$sigma_epsx * c2$z_epsx[tr]; lera <- as.vector(c2$mu_x) * d0$era_t[tr]
  lxi <- ifelse(ty == 3, c2$sigma_xi * c(0, c2$z_xi)[d0$xi_a + 1], 0); lnu <- as.vector(c2$sigma_nu) * c(0, c2$z_nu)[d0$prod_a + 1]
  E1 <- exp(lx + lera + lxi + lnu); Ez <- exp(z[1] * lx + z[2] * lera + z[3] * lxi + z[4] * lnu)
  dpy <- 2^(-age / c2$T_half[1]); dpb <- 2^(-age / c2$T_half[2]); dch <- 2^(-age / c2$T_half[3])
  ea <- d0$east_s[si]; phia <- ifelse(ea == 1, c2$phi_E, c2$phi)
  P0 <- ifelse(ty == 1 | ty == 3, (c2$Hf - c2$Hc) / (E1 * dpy * ifelse(ty == 3, c2$ell_D, 1)), NA)
  # PBO: Hf = E1 g1 (ell_B R d_pyr + phi (1 - R) d_PBO); R from the feeding resistance term of the spline
  lro <- c2$log_rho_or; ps <- ifelse(ea == 1, exp(lro[3]), exp(lro[2]))
  cs <- c2$c_spl; source(file.path(HUT, "share_v1", "pyr_hazard.R"), local = TRUE)
  ka <- rep(1, length(ty)); ka[ty > 0] <- c2$k[d0$lat_a[ty > 0]]
  Dl <- as.vector(spline_basis(ka, length(cs)) %*% cs) - cs[length(cs)]; R <- exp(ps * Dl); g1 <- exp(cs[length(cs)])
  ratio <- phia * (1 - R) / R; Nb <- c2$ell_B + ratio
  X <- case_when(ty == 1 ~ Ez * P0 * dpy^z[6], ty == 3 ~ Ez * P0 * c2$ell_D * dpy^z[6],
                 ty == 2 ~ Ez * g1 * R * Nb^z[5] * ((c2$ell_B * dpy + ratio * dpb) / Nb)^z[7], TRUE ~ 0)
  C <- ifelse(ty == 3, Ez * c2$eta_chl * dch^z[8], 0)
  pb <- ty == 2; chk_pbo <- max(abs(c2$Hf[pb] - E1[pb] * g1 * (c2$ell_B * R[pb] * dpy[pb] + phia[pb] * (1 - R[pb]) * dpb[pb])) / c2$Hf[pb])
  c(lp = a_lp, grad = a_gr, X = max(abs(c2$Xf - X) / pmax(X, 1e-300), na.rm = TRUE), C = max(abs(c2$Cf - C) / pmax(C, 1e-300)), pbo_R = chk_pbo)
}))
print(signif(res, 3))
cat("max |lp diff|", max(abs(res[, "lp"])), "; max |grad diff|", max(res[, "grad"]), "; max rel X", max(res[, "X"]), "; max rel C", max(res[, "C"]),
    "; PBO R check", max(res[, "pbo_R"]), "\n")
