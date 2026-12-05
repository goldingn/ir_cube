# feedpw3t identity: (1) the new model with re_t 0 on feedpw3 data vs the feedpw2/feedpw3 model code
# (stan/joint_cond_feed_pw2.stan), log density and gradient at 20 points; (2) re_t 1 with nu_re = 1e9 vs re_t 0 at the
# same constrained points (one compiled model), after removing the Gamma(2, 0.1) prior term of nu_re (log_prob without
# Jacobians).   Rscript check_t.R <new.stan>
suppressMessages(library(rstan))
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
SV <- file.path(HUT, "share_v1"); FD <- file.path(HUT, "feeding")
source(file.path(FD, "R/beh_defaults.R"))
d0 <- beh_defaults(readRDS(file.path(SV_OUT, "runpod/data/f3a_splPDENL_v7_feedpw3.rds")))
d1 <- d0; d1$re_t <- 1L
old <- stan_model(file.path(FD, "stan/joint_cond_feed_pw2.stan")); new <- stan_model(commandArgs(TRUE)[1])
fx <- function(m, d) sampling(m, data = d, chains = 1, iter = 1, algorithm = "Fixed_param", refresh = 0, seed = 1)
f_old <- fx(old, d0); f0 <- fx(new, d0); f1 <- fx(new, d1)
np <- get_num_upars(f_old); set.seed(11)
nu <- 1e9
res <- t(sapply(1:20, function(r) {
  u <- rnorm(np, 0, if (r <= 10) 0.3 else 0.6)
  p <- constrain_pars(f0, u); p <- p[names(p) %in% f0@model_pars]
  p1 <- p; p1$nu_re <- array(nu, 1)
  b <- log_prob(f0, u, adjust_transform = FALSE)
  c(off_lp = log_prob(f0, u) - log_prob(f_old, u),
    off_grad = max(abs(grad_log_prob(f0, u) - grad_log_prob(f_old, u))),
    t_big_nu = log_prob(f1, unconstrain_pars(f1, p1), adjust_transform = FALSE) - b - dgamma(nu, 2, 0.1, log = TRUE),
    lp = b)
}))
print(signif(res, 4))
# convergence in nu: the difference should shrink as 1/nu until lgamma rounding of the normalising constant dominates
conv <- sapply(10^(3:9), function(nu) sapply(1:5, function(r) {
  set.seed(100 + r); u <- rnorm(np, 0, 0.3)
  p <- constrain_pars(f0, u); p <- p[names(p) %in% f0@model_pars]; p1 <- p; p1$nu_re <- array(nu, 1)
  log_prob(f1, unconstrain_pars(f1, p1), adjust_transform = FALSE) - log_prob(f0, u, adjust_transform = FALSE) - dgamma(nu, 2, 0.1, log = TRUE)
}))
colnames(conv) <- paste0("nu=1e", 3:9); print(signif(conv, 3))
nz <- 0; for (v in c("z_a", "z_b", "z_d", "z_e", "z_c", "z_r0_raw", "z_eps0_raw", "z_rx_raw", "z_epsx_raw", "z_xi", "z_nu", "z_f", "z_r0f", "z_eps0f", "z_c0", "z_cs", "z_ct")) nz <- nz + length(constrain_pars(f0, rep(0, np))[[v]])
cat("random effects:", nz, "; R's normalising-constant rounding at nu = 1e9 over them:",
    nz * (lgamma((1e9 + 1) / 2) - lgamma(1e9 / 2) - 0.5 * log(1e9 * pi) + 0.5 * log(2 * pi)), "\n")
cat("re_t 0 vs feedpw2 code: max |lp diff|", max(abs(res[, "off_lp"])), "max |grad diff|", max(res[, "off_grad"]),
    "; re_t 1, nu = 1e9 vs re_t 0: max |diff|", max(abs(res[, "t_big_nu"])), "\n")
