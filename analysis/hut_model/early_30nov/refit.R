suppressMessages({library(rstan); library(tidyverse)})
D <- Sys.getenv("D")
rstan_options(auto_write = FALSE)
data <- read_csv(file.path(D, "churcher2024_dual_ai_data.csv"), show_col_types = FALSE)
model <- stan_model(file.path(D, "dual_ai.stan"))
fit_one <- function(logit_x, double_count, name) {
  fit <- sampling(model, data = list(N = nrow(data), n = data$n, d = data$d, x = data$x,
                                     logit_x = logit_x, double_count = double_count),
                  chains = 4, iter = 3000, warmup = 1000, seed = 2026, refresh = 0)
  saveRDS(fit, file.path(D, "fits", paste0(name, ".rds")))
  s <- rstan::extract(fit)
  cat(sprintf("%-28s alpha_1 %s  alpha_2 %s  k %s  divergent %d  max Rhat %.3f\n", name,
              paste(sprintf("%.2f", quantile(s$alpha_1, c(.5, .05, .95))), collapse = "/"),
              paste(sprintf("%.2f", quantile(s$alpha_2, c(.5, .05, .95))), collapse = "/"),
              paste(sprintf("%.2f", quantile(s$k, c(.5, .05, .95))), collapse = "/"),
              sum(get_divergent_iterations(fit)), max(summary(fit)$summary[, "Rhat"], na.rm = TRUE)))
}
cat("posterior median / 5% / 95% (Table S2 gives 90% CrIs)\n")
fit_one(0, 1, "replicate_double_count")
fit_one(0, 0, "beta_binomial")
fit_one(1, 0, "beta_binomial_logit_x")
