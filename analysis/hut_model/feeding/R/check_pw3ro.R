# feedpw3ro identity (Nick, 5 Dec 2026): (0) reg_res 0 on feedpw3 data, new code vs the feedpw3 code; (a) reg_res 2 with
# all five log rho_or = 0 vs reg_res 0, minus their priors N(0 | 0, 0.5): log density (no Jacobian) and the gradient over
# every other parameter; (b) reg_res 2 with log rho_or = (x, 0, x, 0, x) (feeding and entering equal to killing in each
# region) vs the feedpw3r code (stan/joint_cond_feed_pw3r.stan, reg_res 1, log_rhoE = x): L72, and Hf, Hd against Hn;
# log density minus each model's own priors. 20 points.   Rscript check_pw3ro.R <new.stan>
suppressMessages(library(rstan))
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
SV <- file.path(HUT, "share_v1"); FD <- file.path(HUT, "feeding")
source(file.path(FD, "R/beh_defaults.R"))
d0 <- beh_defaults(readRDS(file.path(SV_OUT, "runpod/data/f3a_splPDENL_v7_feedpw3.rds")))
d1 <- d0; d1$reg_res <- 1L; d2 <- d0; d2$reg_res <- 2L
old <- stan_model(file.path(FD, "stan/joint_cond_feed_pw3.stan")); m_r <- stan_model(file.path(FD, "stan/joint_cond_feed_pw3r.stan"))
new <- stan_model(commandArgs(TRUE)[1])
fx <- function(m, d) sampling(m, data = d, chains = 1, iter = 1, algorithm = "Fixed_param", refresh = 0, seed = 1)
f_old <- fx(old, d0); f0 <- fx(new, d0); f_r <- fx(m_r, d1); f2 <- fx(new, d2)
np <- get_num_upars(f_old); set.seed(13)
res <- t(sapply(1:20, function(r) {
  u <- rnorm(np, 0, if (r <= 10) 0.3 else 0.6)
  p <- constrain_pars(f0, u); pp <- p[names(p) %in% f2@model_pars]
  # (a)
  qa <- pp; qa$log_rho_or <- rep(0, 5); ua <- unconstrain_pars(f2, qa)
  qz <- qa; qz$log_rho_or <- rep(0.3, 5); jz <- which(unconstrain_pars(f2, qz) != ua); stopifnot(length(jz) == 5)
  a_lp <- log_prob(f2, ua, adjust_transform = FALSE) - log_prob(f0, u, adjust_transform = FALSE) - 5 * dnorm(0, 0, 0.5, log = TRUE)
  a_gr <- max(abs(grad_log_prob(f2, ua, adjust_transform = FALSE)[-jz] - grad_log_prob(f0, u, adjust_transform = FALSE)))
  # (b)
  x <- rnorm(1, 0, 0.5)
  q1 <- p[names(p) %in% f_r@model_pars]; q1$log_rhoE <- array(x, 1); u1 <- unconstrain_pars(f_r, q1)
  qb <- pp; qb$log_rho_or <- c(x, 0, x, 0, x); ub <- unconstrain_pars(f2, qb)
  c1 <- constrain_pars(f_r, u1); c2 <- constrain_pars(f2, ub)
  b_lp <- (log_prob(f2, ub, adjust_transform = FALSE) - sum(dnorm(c(x, 0, x, 0, x), 0, 0.5, log = TRUE))) -
          (log_prob(f_r, u1, adjust_transform = FALSE) - dnorm(x, 0, 0.5, log = TRUE))
  rel <- function(a, b) max(abs(a - b) / pmax(abs(b), 1e-300))
  c(off_lp = log_prob(f0, u) - log_prob(f_old, u), off_grad = max(abs(grad_log_prob(f0, u) - grad_log_prob(f_old, u))),
    a_lp = a_lp, a_grad = a_gr, b_lp = b_lp, b_L72 = rel(c2$L72, c1$L72), b_Hf = rel(c2$Hf, c1$Hn), b_Hd = rel(c2$Hd, c1$Hn),
    b_Hn = rel(c2$Hn, c1$Hn), lp = log_prob(f0, u, adjust_transform = FALSE))
}))
print(signif(res, 4))
cat("(0) reg_res 0 vs feedpw3 code: max |lp diff|", max(abs(res[, "off_lp"])), "max |grad diff|", max(res[, "off_grad"]), "\n")
cat("(a) all log rho 0 vs reg_res 0: max |lp diff|", max(abs(res[, "a_lp"])), "max |grad diff|", max(res[, "a_grad"]), "\n")
cat("(b) rho_feed = rho_enter = rho_kill vs feedpw3r: max |lp diff|", max(abs(res[, "b_lp"])), "; max relative diff L72",
    max(res[, "b_L72"]), "Hf", max(res[, "b_Hf"]), "Hd", max(res[, "b_Hd"]), "Hn", max(res[, "b_Hn"]), "\n")
