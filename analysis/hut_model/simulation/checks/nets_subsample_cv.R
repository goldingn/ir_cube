# Held-out error of the current emulator (te(log_eir, s, q, log_g), k 6,5,4,4) on the Stan-era simulations when each
# burn-in keeps only its first n nets (Sobol order), n = 12, 16, 24: is the emulator data-limited at 24?
suppressMessages({library(dplyr); library(mgcv); library(parallel)})
sim <- path.expand("~/ir_cube_checks/hut_model_final/sim")
design <- read.csv(file.path(sim, "design.csv"))
runs <- do.call(rbind, lapply(file.path(sim, "runs", paste0(design$run, ".rds")), function(f) readRDS(f)[, c(names(design), "cases")]))
fl <- 1 / (100000 * 3)
nets <- runs %>% group_by(burn_in) %>% mutate(cases_none = cases[branch == 0]) %>% ungroup() %>%
  filter(branch > 0) %>% mutate(y = log(pmax(cases, fl) / cases_none), log_g = log(gamman_days))
fit <- function(d) gam(y ~ te(log_eir, s_n0, q_kill, log_g, bs = "cr", k = c(6, 5, 4, 4)), data = d, method = "REML")
grid <- expand.grid(n = c(12, 16, 24), stratum = 1:8, fold = 0:4)
res <- mclapply(seq_len(nrow(grid)), function(i) {
  g <- grid[i, ]
  d <- filter(nets, stratum == g$stratum)
  train <- filter(d, burn_in_index %% 5 != g$fold, branch <= g$n)
  test <- filter(d, burn_in_index %% 5 == g$fold)          # all 24 nets of the held-out burn-ins
  data.frame(n = g$n, stratum = g$stratum, y = test$y, y_hat = as.vector(predict(fit(train), test)))
}, mc.cores = 4)
res <- bind_rows(res) %>% mutate(a = 1 - exp(y), a_hat = 1 - exp(y_hat))
print(res %>% group_by(n) %>% summarise(y_rmse = sqrt(mean((y_hat - y)^2)), a_rmse = sqrt(mean((a_hat - a)^2)),
                                        a_q95 = quantile(abs(a_hat - a), 0.95), a_max = max(abs(a_hat - a))), digits = 3)
