# feedpw3nn identity: (1) nn 0 on feedpw3 data vs the feedpw3 code (stan/joint_cond_feed_pw3.stan): log density and
# gradient at 20 points; (2) nn 1 on feedpw3 data with every arm netted (net_a = 1, no no-net arm) and the barrier terms
# at 0 (bn_fed = 1e-300 on its lower bound, bn_mort = 0, bn_det = 0) vs nn 0, after removing the three barrier prior
# terms (N+(0, 2) at 0, N(0, 0.2) at 0 with its truncation term at the lower bound, N(0, 1) at 0); log_prob without
# Jacobians.   Rscript check_nn.R <new.stan>
suppressMessages(library(rstan))
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
SV <- file.path(HUT, "share_v1"); FD <- file.path(HUT, "feeding")
source(file.path(FD, "R/beh_defaults.R"))
d0 <- beh_defaults(readRDS(file.path(SV_OUT, "runpod/data/f3a_splPDENL_v7_feedpw3.rds")))
d1 <- d0; d1$nn <- 1L; d1$net_a <- rep(1L, d0$A)
old <- stan_model(file.path(FD, "stan/joint_cond_feed_pw3.stan")); new <- stan_model(commandArgs(TRUE)[1])
fx <- function(m, d) sampling(m, data = d, chains = 1, iter = 1, algorithm = "Fixed_param", refresh = 0, seed = 1)
f_old <- fx(old, d0); f0 <- fx(new, d0); f1 <- fx(new, d1)
np <- get_num_upars(f_old); set.seed(13)
res <- t(sapply(1:20, function(r) {
  u <- rnorm(np, 0, if (r <= 10) 0.3 else 0.6)
  p <- constrain_pars(f0, u)
  lb <- -min(exp(p$alpha + p$sigma_0 * p$z_r0[d0$site_t] + p$sigma_eps0 * p$z_eps0))
  q <- p[names(p) %in% f0@model_pars]; q$bn_fed <- array(1e-300, 1); q$bn_mort <- array(0, 1); q$bn_det <- array(0, 1)
  pri <- dnorm(0, 0, 2, log = TRUE) + log(2) + dnorm(0, 0, 0.2, log = TRUE) - pnorm(lb, 0, 0.2, lower.tail = FALSE, log.p = TRUE) + dnorm(0, 0, 1, log = TRUE)
  c(off_lp = log_prob(f0, u) - log_prob(f_old, u), off_grad = max(abs(grad_log_prob(f0, u) - grad_log_prob(f_old, u))),
    beta0 = log_prob(f1, unconstrain_pars(f1, q), adjust_transform = FALSE) - log_prob(f0, u, adjust_transform = FALSE) - pri,
    lp = log_prob(f0, u, adjust_transform = FALSE))
}))
print(signif(res, 4))
cat("nn 0 vs feedpw3 code: max |lp diff|", max(abs(res[, 1])), "max |grad diff|", max(res[, 2]),
    "; nn 1, all netted, barriers 0 vs nn 0 (priors removed): max |diff|", max(abs(res[, 3])), "\n")
