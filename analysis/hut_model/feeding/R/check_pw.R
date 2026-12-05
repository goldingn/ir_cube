# feedpw identity: the feedpw model (fed_pow 1, fed_rho_hut 1) at gam_fed = 1 and equal rho_fed[h] reproduces the feedhz
# model (feedhz2-version code, stan/joint_cond_feed_hz2.stan, on feedhz data) at the same point, up to exactly the
# extra prior terms: lognormal(1 | 0, 0.5) for gam_fed and two extra logit-normal rho priors (log_prob without Jacobians).
#   Rscript check_pw.R <new.stan>
suppressMessages(library(rstan))
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
SV <- file.path(HUT, "share_v1")
FD <- file.path(HUT, "feeding")
source(file.path(FD, "R/beh_defaults.R"))
new_file <- commandArgs(TRUE)[1]
d_hz <- beh_defaults(readRDS(file.path(SV_OUT, "runpod/data/f3a_splPDENL_v7_feedhz.rds")))
d_pw <- beh_defaults(readRDS(file.path(SV_OUT, "runpod/data/f3a_splPDENL_v7_feedpw.rds")))
old <- stan_model(file.path(FD, "stan/joint_cond_feed_hz2.stan")); new <- stan_model(new_file)
f_old <- sampling(old, data = d_hz, chains = 1, iter = 1, algorithm = "Fixed_param", refresh = 0, seed = 1)
f_new <- sampling(new, data = d_pw, chains = 1, iter = 1, algorithm = "Fixed_param", refresh = 0, seed = 1)
f_off <- sampling(new, data = d_hz, chains = 1, iter = 1, algorithm = "Fixed_param", refresh = 0, seed = 1)
np <- get_num_upars(f_old)
set.seed(7)
res <- t(sapply(1:20, function(r) {
  u <- rnorm(np, 0, if (r <= 10) 0.5 else 1)
  p <- constrain_pars(f_old, u)
  p <- p[names(p) %in% f_old@model_pars]
  rho <- p$rho_fed[1]
  p_new <- p; p_new$rho_fed <- rep(rho, 3); p_new$gam_fed <- array(1, 1)
  u_new <- unconstrain_pars(f_new, p_new)
  u_old2 <- unconstrain_pars(f_old, p)   # the same round trip for both models, so shared parameters are identical
  extra <- dlnorm(1, 0, 0.5, log = TRUE) + 2 * (dnorm(qlogis(rho), qlogis(0.15), 1, log = TRUE) - log(rho) - log1p(-rho))
  c(off = log_prob(f_off, u) - log_prob(f_old, u),
    pw = log_prob(f_new, u_new, adjust_transform = FALSE) - log_prob(f_old, u_old2, adjust_transform = FALSE) - extra)
}))
print(signif(res, 4))
cat("switches off vs feedhz model: max |diff|", max(abs(res[, "off"])), "; gam_fed = 1, common rho vs feedhz (extra priors removed): max |diff|", max(abs(res[, "pw"])), "\n")
