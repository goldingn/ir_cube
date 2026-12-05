# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# Stepping-stone estimate of log p(new data | Churcher's 51 rows, form) (joint_v2_form_ss.stan): the new
# data's likelihood (13 pyrethroid-only rows, the dual-AI trials' bioassays and pyrethroid-only arms) raised to
# powers pw_t = (t / T)^5 (the prior-predictive log likelihood of thousands of mosquitoes is large, so the
# first steps are tiny). Added to the earlier run's bridge-sampled log p(Churcher's 51 | form) (joint/ml/
# ml_forms.csv, use_y1 0: low-dimensional, repetition SDs 0.04-0.05), this gives the denominator
# log p(y1, rest | form) without bridge sampling the full model. Arguments: form, T, iterations per power, seed
suppressMessages({library(rstan); library(tidyverse)})
args <- commandArgs(TRUE)
form <- args[1]; Tn <- as.integer(args[2]); iter <- as.integer(args[3])
seed0 <- if (length(args) > 3) as.integer(args[4]) else 2026L
V <- "/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/joint_v2"
rstan_options(auto_write = TRUE)
options(mc.cores = 4)
d <- readRDS(file.path(V, "data_base.rds"))
data <- c(d[setdiff(names(d), c("d1", "d2"))],
          list(S0 = 51L, theta_free = 0L, lambda_free = 0L, lambda_fixed = 0, form = as.integer(form == "logistic"),
               ab_scale = 1, theta_sd = 3))
data$K <- 0L; data$trial_k <- integer(0); data$n2 <- integer(0); data$y2 <- integer(0)
model <- stan_model(file.path(V, "joint_v2_form_ss.stan"))
pws <- (0:Tn / Tn)^5
t0 <- Sys.time()
steps <- map_dfr(seq_len(Tn), function(t) {
  fit <- sampling(model, data = c(data, list(pw = pws[t])), chains = 4, iter = iter, warmup = iter %/% 2,
                  seed = seed0 + t, control = list(adapt_delta = 0.95, max_treedepth = 12), refresh = 0, pars = "ll_new")
  ll <- rstan::extract(fit, "ll_new", permuted = FALSE)[, , 1]
  x <- (pws[t + 1] - pws[t]) * ll
  m <- max(x); w <- exp(x - m)
  ess <- rstan::ess_bulk(w)
  tibble(step = t, pw_from = pws[t], pw_to = pws[t + 1], log_r = m + log(mean(w)),
         se = sqrt(var(as.vector(w)) / ess) / mean(w), ess = ess, rhat_ll = rstan::Rhat(ll),
         divergent = sum(get_divergent_iterations(fit)))
})
old <- read_csv(file.path(V, "../joint/ml/ml_forms.csv"), show_col_types = FALSE) %>%
  filter(use_y1 == 0, ab_scale == 1, form == !!form)
row <- tibble(form = form, T = Tn, iter = iter, seed = seed0, log_new = sum(steps$log_r), log_new_se = sqrt(sum(steps$se^2)),
              log_churcher51 = old$logml, log_churcher51_sd = old$logml_sd,
              log_den = log_new + log_churcher51, log_den_se = sqrt(log_new_se^2 + log_churcher51_sd^2),
              divergent = sum(steps$divergent), max_rhat_ll = max(steps$rhat_ll), min_ess_w = min(steps$ess),
              minutes = as.numeric(difftime(Sys.time(), t0, units = "mins")), finished = format(Sys.time(), "%Y-%m-%d %H:%M %Z"))
out <- file.path(V, "ml", "den_ss_v2.csv")
write_csv(row, out, append = file.exists(out))
so <- file.path(V, "ml", "den_ss_v2_steps.csv")
write_csv(steps %>% mutate(form = form, seed = seed0, .before = 1), so, append = file.exists(so))
print(row); print(steps %>% mutate(across(where(is.double), ~ signif(.x, 3))), n = 50)
