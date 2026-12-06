# feedpow4nx identity (#75, 6 Dec 2026): joint_cond.stan on the feedpow4nx data (K = 0) vs the feedpow4 data with every
# z_xi = 0: log density (no Jacobian) minus the 65 N(0 | 0, 1) priors of z_xi, and the gradient over every other
# parameter. 20 points.   Rscript check_noxi.R
suppressMessages(library(rstan))
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
rstan_options(auto_write = TRUE)
m <- stan_model(file.path(HUT, "share_v1/joint_cond.stan"))
d1 <- readRDS(file.path(SV_OUT, "runpod/data/f3a_splPDENL_v7_feedpow4.rds")); d0 <- readRDS(file.path(SV_OUT, "runpod/data/f3a_splPDENL_v7_feedpow4nx.rds"))
fx <- function(d) sampling(m, data = d, chains = 1, iter = 1, algorithm = "Fixed_param", refresh = 0, seed = 1)
f1 <- fx(d1); f0 <- fx(d0); np <- get_num_upars(f0); set.seed(13)
res <- t(sapply(1:20, function(r) {
  u <- rnorm(np, 0, 0.3); p <- constrain_pars(f0, u)
  q <- p[names(p) %in% f1@model_pars]; q$z_xi <- rep(0, d1$K); u1 <- unconstrain_pars(f1, q)
  qq <- q; qq$z_xi <- rep(0.5, d1$K); jz <- which(unconstrain_pars(f1, qq) != u1)
  c(lp = log_prob(f1, u1, adjust_transform = FALSE) - log_prob(f0, u, adjust_transform = FALSE) - d1$K * dnorm(0, log = TRUE),
    grad = max(abs(grad_log_prob(f1, u1, adjust_transform = FALSE)[-jz] - grad_log_prob(f0, u, adjust_transform = FALSE))))
}))
print(signif(res, 3)); cat("max |lp diff|", max(abs(res[, "lp"])), "; max |grad diff|", max(res[, "grad"]), "\n")
