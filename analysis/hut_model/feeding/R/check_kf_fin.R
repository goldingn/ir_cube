# Linear-form resistance scaling (#75, 6 Dec 2026): (1) joint_cond.stan vs the feedfin code (feeding/stan/
# joint_cond_feedfin.stan) on kf_lin_v7 data (reg_res 0): identical log density and gradient; (2) kf_lin_fin (reg_res
# 3) with lr_main = 0 vs the same data with reg_res 0: log density minus the four N(0 | 0, 0.5) priors of lr_main, and
# the gradient over the shared parameters. 20 points each.   Rscript check_kf_fin.R
suppressMessages(library(rstan))
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R")); source(file.path(HUT, "feeding/R/beh_defaults.R"))
rstan_options(auto_write = TRUE)
m1 <- stan_model(file.path(HUT, "share_v1/joint_cond.stan")); m0 <- stan_model(file.path(HUT, "feeding/stan/joint_cond_feedfin.stan"))
fx <- function(m, d) sampling(m, data = d, chains = 1, iter = 1, algorithm = "Fixed_param", refresh = 0, seed = 1)
dv <- beh_defaults(readRDS(file.path(SV_OUT, "runpod/data/kf_lin_v7.rds")))
a1 <- fx(m1, dv); a0 <- fx(m0, dv); set.seed(13)
r1 <- t(sapply(1:20, function(r) { u <- rnorm(get_num_upars(a0), 0, 0.3)
  c(lp = log_prob(a1, u, FALSE) - log_prob(a0, u, FALSE), grad = max(abs(grad_log_prob(a1, u, FALSE) - grad_log_prob(a0, u, FALSE)) / (1 + abs(grad_log_prob(a0, u, FALSE))))) }))
cat("(1) new vs feedfin code, reg_res 0: max |lp diff|", max(abs(r1[, 1])), "; max rel |grad diff|", max(r1[, 2]), "\n")
d3 <- readRDS(file.path(SV_OUT, "runpod/data/kf_lin_fin.rds")); d0 <- d3; d0$reg_res <- 0L; d0$fun_t <- integer(0)
b3 <- fx(m1, d3); b0 <- fx(m1, d0)
r2 <- t(sapply(1:20, function(r) { u <- rnorm(get_num_upars(b0), 0, 0.3); p <- constrain_pars(b0, u)
  q <- p[names(p) %in% b3@model_pars]; q$lr_main <- rep(0, 4); u3 <- unconstrain_pars(b3, q)
  P <- which(abs(u3[seq_along(u)] - u) > 1e-9)[1]; j3 <- if (is.na(P)) length(u) + 1:4 else P:(P + 3); u3c <- u3[-j3]
  stopifnot(max(abs(u3c - u)) < 1e-9)
  c(lp = log_prob(b3, u3, FALSE) - log_prob(b0, u, FALSE) - 4 * dnorm(0, 0, 0.5, log = TRUE),
    grad = max(abs(grad_log_prob(b3, u3, FALSE)[-j3] - grad_log_prob(b0, u, FALSE)) / (1 + abs(grad_log_prob(b0, u, FALSE))))) }))
cat("(2) linear reg_res 3 at lr_main = 0 vs reg_res 0: max |lp diff|", max(abs(r2[, 1])), "; max rel |grad diff|", max(r2[, 2]), "\n")
