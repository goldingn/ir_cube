# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# Results of the joint_v2 runs: conditional marginal likelihoods p(y2 | y1, rest) by stepping stone
# (ml/ss_v2.csv; the bridge-sampling values of ml/ml_v2.csv beside them as a check), Bayes factors against
# Churcher's independent model, Savage-Dickey checks from the F draws, model-average weights across both
# forms (B-E; full marginal likelihood = bridge-sampled p(y1, rest | form) + stepping-stone p(y2 | y1, rest),
# equal prior odds), and theta_0 and lambda under F; each beside the earlier run (joint/).
# Writes ml/bayes_factors_vs_churcher_v2.csv, ml/weights_v2.csv, ml/posteriors_F_v2.csv, ml/savage_dickey_v2.csv
suppressMessages({library(tidyverse); library(rstan)})
V <- "/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/joint_v2"
J <- "/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/joint"
options(width = 200)
# stepping-stone estimates: the first pass (ss_v2.csv) and, where run, a replicate with another seed
# (ss_v2_rep.csv); pooled as their mean, SE the larger of the propagated SE and half their difference
ss_all <- bind_rows(read_csv(file.path(V, "ml/ss_v2.csv"), show_col_types = FALSE) %>% mutate(pass = 1),
                    if (file.exists(file.path(V, "ml/ss_v2_rep.csv"))) read_csv(file.path(V, "ml/ss_v2_rep.csv"), show_col_types = FALSE) %>% mutate(pass = 2)) %>%
  filter(data == "base")
write_csv(ss_all, file.path(V, "ml/ss_v2_all_passes.csv"))
ss <- ss_all %>% group_by(model, form, scenario) %>%
  summarise(n_pass = n(), cond_pass1 = cond[pass == 1][1], cond_pass2 = cond[pass == 2][1],
            cond_se = max(sqrt(sum(cond_se^2)) / n(), if (n() > 1) diff(range(cond)) / 2 else 0), cond = mean(cond),
            divergent = sum(divergent), max_rhat_ll2 = max(max_rhat_ll2), min_ess_w = min(min_ess_w), .groups = "drop")
br <- read_csv(file.path(V, "ml/ml_v2.csv"), show_col_types = FALSE) %>% filter(prior == "base") %>%
  group_by(model, form, scenario, use_dual) %>% slice_tail(n = 1) %>% ungroup()
# denominators p(y1, rest | form): bridge sampling without the prior-only dual-AI parameters
# (ml/ml_v2_den.csv: normal and warp3 bridges, different seeds); the full-model bridge (ml_v2.csv) beside them
den_n <- br %>% filter(model == "joint", use_dual == 0) %>% select(form, den_full_model = logml, den_full_model_sd = logml_sd)
den <- read_csv(file.path(V, "ml/ml_v2_den.csv"), show_col_types = FALSE) %>% group_by(form) %>%
  summarise(den_bridge_estimates = paste(sprintf("%.2f (SD %.2f)", logml, logml_sd), collapse = "; "),
            den_bridge = mean(logml),
            # SD: the larger of the repetition SDs and half the range of the estimates
            den_bridge_sd = max(c(logml_sd, diff(range(logml)) / 2)), .groups = "drop") %>%
  left_join(den_n, by = "form")
# preferred: log p(Churcher's 51 | form) (earlier run's bridge, low-dimensional) + stepping-stone
# log p(new data | Churcher's 51, form) (form_ss_run.R); replicates pooled as for the conditionals
dsf <- file.path(V, "ml/den_ss_v2.csv")
if (file.exists(dsf)) {
  dss <- read_csv(dsf, show_col_types = FALSE) %>% group_by(form) %>%
    summarise(den_ss_passes = n(), den_ss = mean(log_den),
              den_ss_se = max(sqrt(sum(log_new_se^2)) / n(), if (n() > 1) diff(range(log_den)) / 2 else 0, log_churcher51_sd[1]),
              .groups = "drop")
  den <- den %>% left_join(dss, by = "form") %>% mutate(log_den = coalesce(den_ss, den_bridge), log_den_sd = coalesce(den_ss_se, den_bridge_sd))
} else den <- den %>% mutate(log_den = den_bridge, log_den_sd = den_bridge_sd)
cat("Denominators log p(y1, rest | form):\n"); print(den, width = 200)
ch <- ss %>% filter(model == "churcher")
br_ch <- br %>% filter(model == "churcher")
br_ch_cond <- br_ch$logml[br_ch$use_dual == 1] - br_ch$logml[br_ch$use_dual == 0]
br_cond <- br %>% filter(model == "joint", use_dual == 1) %>% left_join(den_n, by = "form") %>%
  transmute(form, scenario, bridge_cond = logml - den_full_model, bridge_cond_sd = sqrt(logml_sd^2 + den_full_model_sd^2), divergent_post = divergent,
            max_rhat_post = max_rhat, min_ess_post = min_ess)
bf <- ss %>% filter(model == "joint") %>% select(form, scenario, cond, cond_se, divergent_ss = divergent, max_rhat_ll2, min_ess_w) %>%
  mutate(log_bf = cond - ch$cond, log_bf_se = sqrt(cond_se^2 + ch$cond_se^2)) %>%
  bind_rows(tibble(form = "independent", scenario = "Churcher", cond = ch$cond, cond_se = ch$cond_se, log_bf = 0, log_bf_se = 0), .) %>%
  left_join(br_cond, by = c("form", "scenario")) %>%
  mutate(bridge_log_bf = if_else(form == "independent", 0, bridge_cond - br_ch_cond), bf = exp(log_bf))
old <- read_csv(file.path(J, "ml/bayes_factors_vs_churcher.csv"), show_col_types = FALSE) %>% filter(prior == "base") %>%
  select(form, scenario, old_log_bf = log_bf, old_sd = sd)
bf <- bf %>% left_join(old, by = c("form", "scenario"))
write_csv(bf, file.path(V, "ml/bayes_factors_vs_churcher_v2.csv"))
cat("\nBayes factors against Churcher's independent model (log BF = log p(y2 | y1, rest, model) - log p(y2 | y1, Churcher)):\n")
print(bf %>% transmute(form, scenario, cond = round(cond, 2), cond_se = round(cond_se, 2), log_bf = round(log_bf, 2), log_bf_se = round(log_bf_se, 2),
                       bf = signif(bf, 3), bridge_log_bf = round(bridge_log_bf, 2), old_log_bf = round(old_log_bf, 2), old_sd = round(old_sd, 2),
                       divergent_ss, min_ess_w = round(min_ess_w)))

# Savage-Dickey checks from the F posterior: lambda at 1 (D) and 0 (E) against F (boundary-reflected kernel density)
dens_at <- function(x, at, lo, hi) { bw <- bw.SJ(x); mean(dnorm(at, c(x, 2 * lo - x, 2 * hi - x), bw)) * 3 }
sd_chk <- map_dfr(c("loglogistic", "logistic"), function(f) {
  l <- as.vector(readRDS(file.path(V, "fits", paste0("draws_", f, "_F_base.rds")))$lambda)
  s <- bf %>% filter(form == f)
  tibble(form = f, comparison = c("D vs F", "E vs F"), savage_dickey = log(c(dens_at(l, 1, 0, 1), dens_at(l, 0, 0, 1))),
         stepping_stone = c(s$cond[s$scenario == "D"], s$cond[s$scenario == "E"]) - s$cond[s$scenario == "F"],
         bridge = c(s$bridge_cond[s$scenario == "D"], s$bridge_cond[s$scenario == "E"]) - s$bridge_cond[s$scenario == "F"])
})
write_csv(sd_chk, file.path(V, "ml/savage_dickey_v2.csv"))
cat("\nSavage-Dickey check (log BF):\n"); print(sd_chk %>% mutate(across(where(is.double), ~ round(.x, 2))))

# model-average weights, B-E in both forms, equal prior odds; intervals from the estimates' SEs (4000 normal draws)
weights <- function(lm, sd) {
  w <- exp(lm - max(lm)); w <- w / sum(w)
  set.seed(1); sim <- replicate(4000, { l <- rnorm(length(lm), lm, sd); e <- exp(l - max(l)); e / sum(e) })
  tibble(weight = w, w_lo = apply(sim, 1, quantile, 0.025), w_hi = apply(sim, 1, quantile, 0.975))
}
cand <- bf %>% filter(form != "independent", scenario %in% c("B", "C", "D", "E")) %>% left_join(den %>% select(form, log_den, log_den_sd), by = "form") %>%
  mutate(log_full = log_den + cond, log_full_sd = sqrt(log_den_sd^2 + cond_se^2))
# the denominator is shared within a form: simulate it once per form
wsim <- function(cand) {
  w <- exp(cand$log_full - max(cand$log_full)); w <- w / sum(w)
  set.seed(1)
  sim <- replicate(4000, {
    dd <- rnorm(2, c(cand$log_den[cand$form == "loglogistic"][1], cand$log_den[cand$form == "logistic"][1]),
                c(cand$log_den_sd[cand$form == "loglogistic"][1], cand$log_den_sd[cand$form == "logistic"][1]))
    l <- ifelse(cand$form == "loglogistic", dd[1], dd[2]) + rnorm(nrow(cand), cand$cond, cand$cond_se)
    e <- exp(l - max(l)); e / sum(e) })
  tibble(weight = w, w_lo = apply(sim, 1, quantile, 0.025), w_hi = apply(sim, 1, quantile, 0.975))
}
wt <- bind_cols(cand %>% select(form, scenario, log_full, log_full_sd), wsim(cand))
within <- cand %>% group_by(form) %>% mutate(within_form = exp(cond - max(cond)) / sum(exp(cond - max(cond)))) %>% ungroup() %>%
  select(form, scenario, within_form)
old_ml <- read_csv(file.path(J, "ml/ml_forms.csv"), show_col_types = FALSE) %>% filter(use_y1 == 1, ab_scale == 1) %>%
  select(form, log_den = logml, sd_den = logml_sd) %>%
  right_join(read_csv(file.path(J, "ml/bayes_factors_vs_churcher.csv"), show_col_types = FALSE) %>%
               filter(prior == "base", scenario %in% c("B", "C", "D", "E")), by = "form") %>%
  mutate(log_full = log_den + cond, sd_full = sqrt(sd_den^2 + sd^2))
wt_old <- bind_cols(old_ml %>% select(form, scenario), weights(old_ml$log_full, old_ml$sd_full)) %>%
  rename(old_weight = weight, old_w_lo = w_lo, old_w_hi = w_hi)
wt <- wt %>% left_join(within, by = c("form", "scenario")) %>% left_join(wt_old, by = c("form", "scenario"))
write_csv(wt, file.path(V, "ml/weights_v2.csv"))
cat("\nModel-average weights (B-E, both forms):\n"); print(wt %>% mutate(across(where(is.double), ~ round(.x, 3))))
cat("form totals: new", paste(sprintf("%s %.3f", c("logistic", "loglogistic"), tapply(wt$weight, wt$form, sum)[c("logistic", "loglogistic")]), collapse = ", "),
    "; old", paste(sprintf("%s %.3f", c("logistic", "loglogistic"), tapply(wt$old_weight, wt$form, sum)[c("logistic", "loglogistic")]), collapse = ", "), "\n")

# theta_0 and lambda under F, new (and the no-24 h sensitivity) and old
q <- function(v) c(median = median(v), lo = unname(quantile(v, 0.025)), hi = unname(quantile(v, 0.975)), sd = sd(v))
post <- map_dfr(c("loglogistic", "logistic"), function(f) {
  one <- function(s, run) tibble(run = run, form = f, par = c("theta_0", "lambda"), as_tibble(rbind(q(s$theta_0), q(s$lambda))),
                                 p_gt_half = c(mean(s$theta_0 > 0.5), mean(s$lambda > 0.5)), cor = cor(s$theta_0, s$lambda))
  s <- readRDS(file.path(V, "fits", paste0("draws_", f, "_F_base.rds")))
  o <- rstan::extract(readRDS(file.path(J, paste0("fit_", if (f == "logistic") "logistic_" else "", "F.rds"))), pars = c("theta_0", "lambda"))
  sens <- file.path(V, "fits", paste0("draws_", f, "_F_base_no24h.rds"))
  bind_rows(one(s, "new"), if (file.exists(sens)) one(readRDS(sens), "new, without 24 h comparators"), one(o, "old"))
})
write_csv(post, file.path(V, "ml/posteriors_F_v2.csv"))
cat("\nScenario F posteriors (prior: theta_0 half-normal(0, 3), median 2.02, SD 1.81; lambda uniform(0, 1), SD 0.29):\n")
print(post %>% mutate(across(where(is.double), ~ round(.x, 2))))
