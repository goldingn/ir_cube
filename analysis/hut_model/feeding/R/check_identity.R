# Log density identity of two versions of joint_cond.stan on one data set at 20 random unconstrained points.
#   Rscript check_identity.R <old.stan> <new.stan> <data name in share_v1/runpod/data>
suppressMessages(library(rstan))
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
SV <- file.path(HUT, "share_v1")
FD <- file.path(HUT, "feeding")
source(file.path(FD, "R/beh_defaults.R"))
a <- commandArgs(TRUE)
d <- readRDS(file.path(SV_OUT, "runpod/data", paste0(a[3], ".rds")))
old <- stan_model(a[1]); new <- stan_model(a[2])
d_old <- beh_defaults(d)   # extra data fields are ignored by a model that does not declare them
f_old <- sampling(old, data = d_old, chains = 1, iter = 1, algorithm = "Fixed_param", refresh = 0, seed = 1)
f_new <- sampling(new, data = beh_defaults(d), chains = 1, iter = 1, algorithm = "Fixed_param", refresh = 0, seed = 1)
np <- get_num_upars(f_old); stopifnot(np == get_num_upars(f_new))
set.seed(5)
res <- t(sapply(1:20, function(r) {
  u <- rnorm(np, 0, if (r <= 10) 0.5 else 1)
  c(old = log_prob(f_old, u), new = log_prob(f_new, u), g = max(abs(grad_log_prob(f_old, u) - grad_log_prob(f_new, u))))
}))
cat(a[3], ": upars", np, "; max |log density diff|", max(abs(res[, "new"] - res[, "old"])), "; max |grad diff|", max(res[, "g"]), "\n")
