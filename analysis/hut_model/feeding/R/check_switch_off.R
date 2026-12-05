# Switch-off identity: log density of joint_cond.stan with feed = deter = exitl = 0 equals that of the model before
# the edit (share_v1/logs/joint_cond_before_feed.stan) at the same unconstrained parameter points, on the main fit's data.
#   Rscript check_switch_off.R [new.stan]   (default: share_v1/joint_cond.stan)
suppressMessages(library(rstan))
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
SV <- file.path(HUT, "share_v1")
FD <- file.path(HUT, "feeding")
source(file.path(FD, "R/beh_defaults.R"))
new_file <- c(commandArgs(TRUE)[1], file.path(SV, "joint_cond.stan"))[1]; if (is.na(new_file)) new_file <- file.path(SV, "joint_cond.stan")
d <- readRDS(file.path(SV_OUT, "runpod/data/f3a_splPDENL_v7.rds"))
old <- stan_model(file.path(SV_OUT, "logs/joint_cond_before_feed.stan"))
new <- stan_model(new_file)
f_old <- sampling(old, data = d, chains = 1, iter = 1, algorithm = "Fixed_param", refresh = 0, seed = 1)
f_new <- sampling(new, data = beh_defaults(d), chains = 1, iter = 1, algorithm = "Fixed_param", refresh = 0, seed = 1)
np <- get_num_upars(f_old); stopifnot(np == get_num_upars(f_new))
set.seed(5)
res <- t(sapply(1:20, function(r) {
  u <- rnorm(np, 0, if (r <= 10) 0.5 else 1)
  c(old = log_prob(f_old, u), new = log_prob(f_new, u),
    g = max(abs(grad_log_prob(f_old, u) - grad_log_prob(f_new, u))))
}))
res <- cbind(res, diff = res[, "new"] - res[, "old"])
print(signif(res, 10))
cat("upars", np, "; max |log density diff|", max(abs(res[, "diff"])), "; max |grad diff|", max(res[, "g"]), "\n")
