# feedfin code identity (#75, 6 Dec 2026): joint_cond.stan with the final-model options at their defaults (lr_int 1,
# phi_dev 0, T_half_sd 1, sg_sd 1) vs the feedsp code (feeding/stan/joint_cond_feedsp.stan) on the feedsp data: log
# density and gradient at 20 points (the parameter vectors are the same; phi_E is now phi_E_p).   Rscript check_fin.R
suppressMessages(library(rstan))
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R")); source(file.path(HUT, "feeding/R/beh_defaults.R"))
rstan_options(auto_write = TRUE)
m1 <- stan_model(file.path(HUT, "share_v1/joint_cond.stan")); m0 <- stan_model(file.path(HUT, "feeding/stan/joint_cond_feedsp.stan"))
d <- beh_defaults(readRDS(file.path(SV_OUT, "runpod/data/f3a_splPDENL_v7_feedsp.rds")))
fx <- function(m) sampling(m, data = d, chains = 1, iter = 1, algorithm = "Fixed_param", refresh = 0, seed = 1)
f1 <- fx(m1); f0 <- fx(m0); stopifnot(get_num_upars(f1) == get_num_upars(f0)); set.seed(13)
res <- t(sapply(1:20, function(r) { u <- rnorm(get_num_upars(f0), 0, 0.3)
  c(lp = log_prob(f1, u, adjust_transform = FALSE) - log_prob(f0, u, adjust_transform = FALSE),
    grad = max(abs(grad_log_prob(f1, u, adjust_transform = FALSE) - grad_log_prob(f0, u, adjust_transform = FALSE)) / (1 + abs(grad_log_prob(f0, u, adjust_transform = FALSE))))) }))
print(signif(res, 3)); cat("max |lp diff|", max(abs(res[, "lp"])), "; max rel |grad diff|", max(res[, "grad"]), "\n")
