# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# Stepping-stone estimate of the conditional marginal likelihood p(y2 | y1, rest, model) (Xie et al. 2011):
# the dual-AI arms' likelihood is raised to powers 0 = pw_0 < ... < pw_T = 1 (pw_t = (t / T)^3); from draws
# at pw_(t-1), the ratio of normalising constants to pw_t is the mean of exp((pw_t - pw_(t-1)) ll2), and
# log p(y2 | y1, rest) is the sum of their logs. Replaces bridge sampling for these models, which at this
# dimension disagreed with Savage-Dickey checks by several log units. Arguments: model (joint | churcher),
# form, scenario, T, iterations per power (half warmup), results file, data variant (default base)
suppressMessages({library(rstan); library(tidyverse)})
args <- commandArgs(TRUE)
model_name <- args[1]; form <- args[2]; scenario <- args[3]
Tn <- as.integer(args[4]); iter <- as.integer(args[5])
results_file <- if (length(args) > 5) args[6] else "ss_v2.csv"
data_variant <- if (length(args) > 6) args[7] else "base"
seed0 <- if (length(args) > 7) as.integer(args[8]) else 2026L   # seed of the first power (replicates use another, and another results file)
V <- "/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/joint_v2"
rstan_options(auto_write = TRUE)
options(mc.cores = 4)
d <- readRDS(file.path(V, paste0("data_", data_variant, ".rds")))
if (model_name == "joint") {
  flags <- switch(scenario,
    F = list(theta_free = 1, lambda_free = 1, lambda_fixed = 0),
    B = list(theta_free = 0, lambda_free = 0, lambda_fixed = 1),
    C = list(theta_free = 0, lambda_free = 1, lambda_fixed = 0),
    D = list(theta_free = 1, lambda_free = 0, lambda_fixed = 1),
    E = list(theta_free = 1, lambda_free = 0, lambda_fixed = 0))
  data <- c(d[setdiff(names(d), c("d1", "d2"))], flags,
            list(form = as.integer(form == "logistic"), use_y1 = 1L, ab_scale = 1, theta_sd = 3))
  model <- stan_model(file.path(V, "joint_v2_ss.stan"))
} else {
  data <- list(J = d$J, n1 = d$n1, y1 = d$d1, K = d$K, trial_k = d$trial_k, n2 = d$n2, y2 = d$d2, beta_sd = 10)
  model <- stan_model(file.path(V, "churcher_ind_v2_ss.stan"))
  form <- "-"; scenario <- "Churcher"
}
pws <- (0:Tn / Tn)^3
t0 <- Sys.time()
steps <- map_dfr(seq_len(Tn), function(t) {
  fit <- sampling(model, data = c(data, list(pw = pws[t])), chains = 4, iter = iter, warmup = iter %/% 2,
                  seed = seed0 + t, control = list(adapt_delta = 0.95, max_treedepth = 12), refresh = 0, pars = "ll2")
  ll <- rstan::extract(fit, "ll2", permuted = FALSE)[, , 1]          # iterations x chains
  x <- (pws[t + 1] - pws[t]) * ll
  m <- max(x); w <- exp(x - m)
  ess <- rstan::ess_bulk(w)
  tibble(step = t, pw_from = pws[t], pw_to = pws[t + 1], log_r = m + log(mean(w)),
         se = sqrt(var(as.vector(w)) / ess) / mean(w), ess = ess, rhat_ll2 = rstan::Rhat(ll),
         divergent = sum(get_divergent_iterations(fit)))
})
row <- tibble(model = model_name, form = form, scenario = scenario, data = data_variant, T = Tn, iter = iter,
              cond = sum(steps$log_r), cond_se = sqrt(sum(steps$se^2)), divergent = sum(steps$divergent),
              max_rhat_ll2 = max(steps$rhat_ll2), min_ess_w = min(steps$ess),
              minutes = as.numeric(difftime(Sys.time(), t0, units = "mins")), finished = format(Sys.time(), "%Y-%m-%d %H:%M %Z"))
out <- file.path(V, "ml", results_file)
write_csv(row, out, append = file.exists(out))
write_csv(steps %>% mutate(model = model_name, form = form, scenario = scenario, data = data_variant, .before = 1),
          file.path(V, "ml", sub("\\.csv$", "_steps.csv", results_file)), append = file.exists(file.path(V, "ml", sub("\\.csv$", "_steps.csv", results_file))))
print(row); print(steps %>% mutate(across(where(is.double), ~ signif(.x, 3))), n = 50)
