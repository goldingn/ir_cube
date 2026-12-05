# feedpw3r identity: (1) reg_res 0 on feedpw3 data, new code vs the feedpw3 code (stan/joint_cond_feed_pw3.stan): log
# density and gradient at 20 points; (2) reg_res 1 with log_rhoE = 0 vs reg_res 0, minus its prior N(0 | 0, 0.5):
# log density (no Jacobian) and the gradient over every other parameter.   Rscript check_pw3r.R <new.stan>
suppressMessages(library(rstan))
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
SV <- file.path(HUT, "share_v1"); FD <- file.path(HUT, "feeding")
source(file.path(FD, "R/beh_defaults.R"))
d0 <- beh_defaults(readRDS(file.path(SV_OUT, "runpod/data/f3a_splPDENL_v7_feedpw3.rds"))); d1 <- d0; d1$reg_res <- 1L
old <- stan_model(file.path(FD, "stan/joint_cond_feed_pw3.stan")); new <- stan_model(commandArgs(TRUE)[1])
fx <- function(m, d) sampling(m, data = d, chains = 1, iter = 1, algorithm = "Fixed_param", refresh = 0, seed = 1)
f_old <- fx(old, d0); f0 <- fx(new, d0); f1 <- fx(new, d1)
np <- get_num_upars(f_old); set.seed(13)
pri <- dnorm(0, 0, 0.5, log = TRUE)
res <- t(sapply(1:20, function(r) {
  u <- rnorm(np, 0, if (r <= 10) 0.3 else 0.6)
  p <- constrain_pars(f0, u); q <- p[names(p) %in% f1@model_pars]; q$log_rhoE <- array(0, 1)
  u1 <- unconstrain_pars(f1, q); q2 <- q; q2$log_rhoE <- array(0.5, 1); jz <- which(unconstrain_pars(f1, q2) != u1)
  stopifnot(length(jz) == 1, length(u1) == np + 1)
  g1 <- grad_log_prob(f1, u1, adjust_transform = FALSE); g0 <- grad_log_prob(f0, u, adjust_transform = FALSE)
  c(off_lp = log_prob(f0, u) - log_prob(f_old, u), off_grad = max(abs(grad_log_prob(f0, u) - grad_log_prob(f_old, u))),
    on_lp = log_prob(f1, u1, adjust_transform = FALSE) - log_prob(f0, u, adjust_transform = FALSE) - pri,
    on_grad = max(abs(as.vector(g1)[-jz] - as.vector(g0))), lp = log_prob(f0, u, adjust_transform = FALSE))
}))
print(signif(res, 4))
cat("reg_res 0 vs feedpw3 code: max |lp diff|", max(abs(res[, 1])), "max |grad diff|", max(res[, 2]),
    "; reg_res 1, log_rhoE = 0 vs reg_res 0 (prior removed): max |lp diff|", max(abs(res[, 3])), "max |grad diff|", max(res[, 4]), "\n")
