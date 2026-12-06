# feedpow4 identity (#75, 6 Dec 2026): joint_cond.stan with fed_pow 3, det_pow 2 on the feedro data. (a) All four powers
# = 1 vs fed_pow 0, det_pow 0: log density (no Jacobian) minus the four LogNormal(1 | 0, 0.5) priors, and the gradient
# over every other parameter. (b) zeta_fc = (g, g), zeta_dc = (z, z) vs fed_pow 1 (gam_fed = g), det_pow 1 (zeta_d = z):
# log density minus each model's own power priors. 20 points.   Rscript check_pow4.R
suppressMessages(library(rstan))
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
rstan_options(auto_write = TRUE)
m <- stan_model(file.path(HUT, "share_v1/joint_cond.stan"))
d0 <- readRDS(file.path(SV_OUT, "runpod/data/f3a_splPDENL_v7_feedro.rds")); stopifnot(d0$fed_pow == 0, d0$det_pow == 0)
d4 <- d0; d4$fed_pow <- 3L; d4$det_pow <- 2L; d1 <- d0; d1$fed_pow <- 1L; d1$det_pow <- 1L
fx <- function(d) sampling(m, data = d, chains = 1, iter = 1, algorithm = "Fixed_param", refresh = 0, seed = 1)
f0 <- fx(d0); f4 <- fx(d4); f1 <- fx(d1); np <- get_num_upars(f0); set.seed(13)
lp <- function(f, q) log_prob(f, unconstrain_pars(f, q), adjust_transform = FALSE)
res <- t(sapply(1:20, function(r) {
  u <- rnorm(np, 0, 0.3); p <- constrain_pars(f0, u)
  q <- p[names(p) %in% f4@model_pars]; q$zeta_fc <- c(1, 1); q$zeta_dc <- c(1, 1); u4 <- unconstrain_pars(f4, q)
  qq <- q; qq$zeta_fc <- c(1.5, 1.5); qq$zeta_dc <- c(1.5, 1.5); jz <- which(unconstrain_pars(f4, qq) != u4)
  a_lp <- log_prob(f4, u4, adjust_transform = FALSE) - log_prob(f0, u, adjust_transform = FALSE) - 4 * dlnorm(1, 0, 0.5, log = TRUE)
  a_gr <- max(abs(grad_log_prob(f4, u4, adjust_transform = FALSE)[-jz] - grad_log_prob(f0, u, adjust_transform = FALSE)))
  g <- exp(rnorm(1, 0, 0.4)); z <- exp(rnorm(1, 0, 0.4))
  qb <- q; qb$zeta_fc <- c(g, g); qb$zeta_dc <- c(z, z)
  q1 <- p[names(p) %in% f1@model_pars]; q1$gam_fed <- array(g, 1); q1$zeta_d <- array(z, 1)
  b_lp <- (lp(f4, qb) - 2 * dlnorm(g, 0, 0.5, log = TRUE) - 2 * dlnorm(z, 0, 0.5, log = TRUE)) -
          (lp(f1, q1) - dlnorm(g, 0, 0.5, log = TRUE) - dlnorm(z, 0, 0.5, log = TRUE))
  c(a_lp = a_lp, a_grad = a_gr, b_lp = b_lp)
}))
print(signif(res, 3)); cat("max |diff|:", apply(abs(res), 2, max), "\n")
