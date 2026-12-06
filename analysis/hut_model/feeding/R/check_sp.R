# feedsp identity (#75, 6 Dec 2026): joint_cond.stan reg_res 3 with every fun_t = 0 vs reg_res 2 (feedpow4nx data), at
# matched values: lr_main = (b_feed, b_enter, g, d) = (x2, x4, x1, 0), tau_lr = 1, z_lr = (x3 - x2 - x1, x5 - x4 - x1, 0, 0, 0)
# reproduce log_rho_or = x. Log density (no Jacobian) minus the difference of the two priors, and the gradient over the
# parameters the two share (relative difference). 20 points.   Rscript check_sp.R
suppressMessages(library(rstan))
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R")); source(file.path(HUT, "feeding/R/beh_defaults.R"))
rstan_options(auto_write = TRUE)
m <- stan_model(file.path(HUT, "share_v1/joint_cond.stan"))
d0 <- beh_defaults(readRDS(file.path(SV_OUT, "runpod/data/f3a_splPDENL_v7_feedpow4nx.rds"))); d1 <- readRDS(file.path(SV_OUT, "runpod/data/f3a_splPDENL_v7_feedsp.rds"))
d1$fun_t[] <- 0L
fx <- function(d) sampling(m, data = d, chains = 1, iter = 1, algorithm = "Fixed_param", refresh = 0, seed = 1)
f1 <- fx(d1); f0 <- fx(d0); np <- get_num_upars(f0); set.seed(13)
res <- t(sapply(1:20, function(r) {
  u <- rnorm(np, 0, 0.3); p <- constrain_pars(f0, u); x <- p$log_rho_or
  q <- p[names(p) %in% f1@model_pars]; q$log_rho_or <- numeric(0)
  q$lr_main <- c(x[2], x[4], x[1], 0); q$tau_lr <- array(1); q$z_lr <- c(x[3] - x[2] - x[1], x[5] - x[4] - x[1], 0, 0, 0)
  u1 <- unconstrain_pars(f1, q)
  pri <- sum(dnorm(q$lr_main, 0, 0.5, log = TRUE)) + sum(dnorm(q$z_lr, log = TRUE)) + dnorm(1, 0, 0.5, log = TRUE) - sum(dnorm(x, 0, 0.5, log = TRUE))
  # shared parameters: drop log_rho_or (last-declared block in f0) and lr_main, z_lr, tau_lr in f1 by matching names
  g0 <- grad_log_prob(f0, u, adjust_transform = FALSE); g1 <- grad_log_prob(f1, u1, adjust_transform = FALSE)
  # the unconstrained vectors agree except that f0's five log_rho_or are f1's ten lr_main, z_lr, tau_lr, at the same place
  P <- which(abs(u1[seq_along(u)] - u) > 1e-9)[1]; j0 <- P:(P + 4); j1 <- P:(P + 9)
  stopifnot(max(abs(u1[-j1] - u[-j0])) < 1e-9)
  c(lp = log_prob(f1, u1, adjust_transform = FALSE) - log_prob(f0, u, adjust_transform = FALSE) - pri,
    grad = max(abs(g1[-j1] - g0[-j0]) / (1 + abs(g0[-j0]))), lp0 = log_prob(f0, u, adjust_transform = FALSE))
}))
print(signif(res, 3)); cat("max |lp diff|", max(abs(res[, "lp"])), "; max |grad diff|", max(res[, "grad"]), "\n")
