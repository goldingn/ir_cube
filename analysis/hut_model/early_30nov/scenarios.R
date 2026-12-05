# Fit the six nested scenarios at three levels of the no-resistance
# pyrethroid-only hut mortality (their curve's mean 0.548 and 95% CrI ends),
# compare by leave-one-out (PSIS-LOO)
suppressMessages({library(rstan); library(loo); library(tidyverse)})
D <- Sys.getenv("D")
rstan_options(auto_write = FALSE)
data <- read_csv(file.path(D, "churcher2024_dual_ai_data_both_arms.csv"), show_col_types = FALSE)
model <- stan_model(file.path(D, "scenarios.stan"))
scenarios <- tribble(
  ~scenario, ~label, ~rho_free, ~rho_fixed, ~gamma_free, ~gamma_fixed,
  "A", "Same effect", 0, 1, 0, 1,
  "B", "Full reversion", 0, 1, 0, 0,
  "C", "Partial reversion", 0, 1, 1, NA,
  "D", "Superior, unaffected", 1, NA, 0, 0,
  "E", "Superior, same proportional loss", 1, NA, 0, 1,
  "F", "General", 1, NA, 1, NA)
m_star <- c(0.41, 0.548, 0.72)
fits <- list(); results <- list()
for (m in m_star) for (i in seq_len(nrow(scenarios))) {
  sc <- scenarios[i, ]
  fit <- sampling(model, data = list(N = nrow(data), n = data$n, d = data$d, x = data$x,
    s1_star = 1 - m, rho_free = sc$rho_free, rho_fixed = coalesce(sc$rho_fixed, 1),
    gamma_free = sc$gamma_free, gamma_fixed = coalesce(sc$gamma_fixed, 0)),
    chains = 4, iter = 3000, warmup = 1000, seed = 2026, refresh = 0)
  key <- sprintf("%s_%.3f", sc$scenario, m)
  fits[[key]] <- fit
  s <- rstan::extract(fit)
  ll <- extract_log_lik(fit, merge_chains = FALSE)
  l <- loo(ll, r_eff = relative_eff(exp(ll)))
  results[[key]] <- tibble(m_star = m, scenario = sc$scenario, label = sc$label,
    rho = sprintf("%.2f (%.2f-%.2f)", median(s$rho), quantile(s$rho, .025), quantile(s$rho, .975)),
    gamma = sprintf("%.2f (%.2f-%.2f)", median(s$gamma), quantile(s$gamma, .025), quantile(s$gamma, .975)),
    k = median(s$k), elpd = l$estimates["elpd_loo", "Estimate"],
    se = l$estimates["elpd_loo", "SE"], pareto_k_bad = sum(l$diagnostics$pareto_k > 0.7),
    divergent = sum(get_divergent_iterations(fit)), loo = list(l))
}
saveRDS(fits, file.path(D, "fits/scenarios.rds"))
res <- bind_rows(results)
# differences from the best within each m_star, with SE of the difference
out <- res %>% group_by(m_star) %>% group_modify(function(g, key) {
  cmp <- loo_compare(setNames(g$loo, g$scenario))
  g %>% mutate(elpd_diff = cmp[scenario, "elpd_diff"], se_diff = cmp[scenario, "se_diff"],
               weight = as.vector(loo_model_weights(setNames(g$loo, g$scenario), method = "stacking")[scenario]))
}) %>% ungroup() %>% select(-loo)
saveRDS(out, file.path(D, "scenarios_results.rds"))
options(width = 200)
print(out %>% mutate(across(c(k, elpd, se, elpd_diff, se_diff, weight), ~ round(.x, 2))), n = 30)
