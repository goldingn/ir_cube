# The nested scenarios, by exact computation on a grid (no MCMC):
# s2 = min(s1, rho s1* (s1 / s1*)^gamma), dual-AI counts beta-binomial with
# overdispersion k; priors rho, gamma ~ U(0, 1) where free, log k ~ N(1, 1.5)
# (as theirs). For each scenario and no-resistance level: the posterior of
# its free parameters, its marginal likelihood (for posterior model
# probabilities at equal prior odds) and exact leave-one-out predictive
# densities (elpd)
suppressMessages(library(tidyverse))
D <- Sys.getenv("D")
data <- read_csv(file.path(D, "churcher2024_dual_ai_data_both_arms.csv"), show_col_types = FALSE)
s1 <- 1 - data$x
log_k <- seq(log(0.2), log(100), length.out = 90)
w_k <- dnorm(log_k, 1, 1.5); w_k <- w_k / sum(w_k)
rho_grid <- seq(0.005, 1, by = 0.005)
gamma_grid <- seq(0, 1, by = 0.01)
bb <- function(d, n, mu, k) {
  a <- k * mu; b <- k * (1 - mu)
  lchoose(n, d) + lbeta(d + a, n - d + b) - lbeta(a, b)
}
logsumexp <- function(v) { m <- max(v); m + log(sum(exp(v - m))) }
scenarios <- tribble(
  ~scenario, ~label, ~rho, ~gamma,
  "A", "Same effect", list(1), list(1),
  "B", "Full reversion", list(1), list(0),
  "C", "Partial reversion", list(1), list(gamma_grid),
  "D", "Superior, unaffected", list(rho_grid), list(0),
  "E", "Superior, same proportional loss", list(rho_grid), list(1),
  "F", "General", list(rho_grid), list(gamma_grid))
run <- function(m_star) {
  s1_star <- 1 - m_star
  map_dfr(seq_len(nrow(scenarios)), function(j) {
    sc <- scenarios[j, ]
    rho_vals <- unlist(sc$rho); gamma_vals <- unlist(sc$gamma)
    grid <- expand_grid(rho = rho_vals, gamma = gamma_vals, lk = seq_along(log_k))
    k <- exp(log_k[grid$lk])
    # per-observation log likelihoods, grid x observations
    ll <- sapply(seq_along(s1), function(i) {
      s2 <- pmin(s1[i], grid$rho * s1_star * (s1[i] / s1_star)^grid$gamma)
      mu <- pmin(pmax(1 - s2, 1e-9), 1 - 1e-9)
      bb(data$d[i], data$n[i], mu, k)
    })
    # prior weights: uniform over the free grids, N(1, 1.5) on log k
    log_w <- log(w_k[grid$lk]) - log(length(rho_vals) * length(gamma_vals))
    total <- rowSums(ll)
    log_ml <- logsumexp(log_w + total)
    post <- exp(log_w + total - log_ml)
    # exact LOO: p(y_i | y_-i) = sum w p(y) / sum w p(y) / p(y_i)
    elpd_i <- log_ml - apply(log_w + total - ll, 2, logsumexp)
    q <- function(v, p) { o <- order(v); v[o][which(cumsum(post[o]) >= p)[1]] }
    tibble(m_star = m_star, scenario = sc$scenario, label = sc$label,
           rho = sprintf("%.2f (%.2f-%.2f)", q(grid$rho, .5), q(grid$rho, .025), q(grid$rho, .975)),
           gamma = sprintf("%.2f (%.2f-%.2f)", q(grid$gamma, .5), q(grid$gamma, .025), q(grid$gamma, .975)),
           k = q(k, .5), log_ml = log_ml, elpd = sum(elpd_i), elpd_i = list(elpd_i),
           draws = list(grid[sample(nrow(grid), 2000, TRUE, prob = post), ] %>% mutate(k = exp(log_k[lk]))))
  })
}
set.seed(2026)
res <- map_dfr(c(0.41, 0.548, 0.72), run) %>%
  group_by(m_star) %>%
  mutate(prob = exp(log_ml - max(log_ml)) / sum(exp(log_ml - max(log_ml))),
         elpd_diff = elpd - max(elpd),
         se_diff = map_dbl(elpd_i, function(e) {
           best <- elpd_i[[which.max(elpd)]]; sqrt(length(e) * var(e - best))
         })) %>%
  ungroup()
saveRDS(res, file.path(D, "scenarios_grid.rds"))
options(width = 200)
print(res %>% transmute(m_star, scenario, label, rho, gamma, k = round(k, 1),
                        `P(model)` = round(prob, 3), elpd = round(elpd, 1),
                        elpd_diff = round(elpd_diff, 1), se_diff = round(se_diff, 1)), n = 30)
