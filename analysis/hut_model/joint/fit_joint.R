# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
suppressMessages({library(rstan); library(tidyverse)})
D <- "/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai"
N <- "/home/nick/ir_cube_checks/2026-11-30_epi_impact/nash_replicate"
rstan_options(auto_write = TRUE)
options(mc.cores = 4)
owd <- setwd(file.path(N, "churcher2024_run"))
ex <- parse("R code/Part 1 log logistic fit.R"); for (i in 4:9) eval(ex[[i]])
setwd(owd)
stopifnot(nrow(mt) == 51)
site_names <- unique(data.frame(Site = mt$Site, idx = data_list_MT$site)) %>% arrange(idx)
dual <- read_csv(file.path(D, "churcher2024_dual_ai_data_both_arms.csv"), show_col_types = FALSE) %>%
  arrange(row)
# sites of the located dual-AI trials (public files); the rest new sites
known_site <- c(`2` = "Cove_Benin", `3` = "Cove_Benin", `4` = "Muheza_Tanzania",
                `5` = "LowerMoshi_Tanzania", `6` = "Muheza_Tanzania")
nsite_c <- data_list_MT$nsite
site_j <- integer(nrow(dual)); new <- 0
for (j in seq_len(nrow(dual))) {
  s <- known_site[as.character(dual$row[j])]
  if (!is.na(s)) site_j[j] <- site_names$idx[site_names$Site == s]
  else { new <- new + 1; site_j[j] <- nsite_c + new }
}
base <- with(data_list_MT, list(S = S, N_b = N_b, N_h = N_h, X_b = X_b, X_h = X_h,
  nsite = nsite_c + new, nsite_churcher = nsite_c, site = site,
  J = nrow(dual), n1 = dual$n_pyr, y1 = dual$n_pyr - dual$d_pyr,
  n2 = dual$n, y2 = dual$n - dual$d, site_j = site_j))
scenario <- commandArgs(TRUE)[1]
form <- if (length(commandArgs(TRUE)) > 1) commandArgs(TRUE)[2] else "loglogistic"
stopifnot(form %in% c("loglogistic", "logistic"))
base$form <- as.integer(form == "logistic")
flags <- switch(scenario,
  F = list(theta_free = 1, lambda_free = 1, lambda_fixed = 0),
  B = list(theta_free = 0, lambda_free = 0, lambda_fixed = 1),
  C = list(theta_free = 0, lambda_free = 1, lambda_fixed = 0),
  D = list(theta_free = 1, lambda_free = 0, lambda_fixed = 1),
  E = list(theta_free = 1, lambda_free = 0, lambda_fixed = 0))
model <- stan_model(file.path(D, "joint/joint.stan"))
fit <- sampling(model, data = c(base, flags), chains = 4, iter = 3000, warmup = 1500,
                seed = 2026, control = list(adapt_delta = 0.95, max_treedepth = 12), refresh = 0)
saveRDS(fit, file.path(D, "joint", paste0("fit_", if (form == "logistic") "logistic_" else "", scenario, ".rds")))
s <- rstan::extract(fit)
q <- function(v) sprintf("%.2f (%.2f-%.2f)", median(v), quantile(v, .025), quantile(v, .975))
cat(form, scenario, ": divergent", sum(get_divergent_iterations(fit)),
    " max Rhat", round(max(summary(fit)$summary[, "Rhat"], na.rm = TRUE), 3),
    " min n_eff", round(min(summary(fit)$summary[, "n_eff"], na.rm = TRUE)), "\n")
for (p in c("theta_0", "lambda", "tau", "a", "b", "sigma", "sigma_h", "mu_v", "sigma_v", "delta"))
  cat(sprintf("  %-8s %s\n", p, q(s[[p]])))
cat("  dual-AI and pyrethroid-only hut mortality at bioassay mortality k (population-mean site):\n")
for (g in 1:6) cat(sprintf("   k %.2f: pyrethroid-only %s, dual-AI %s\n",
  c(0.01, 0.2, 0.4, 0.6, 0.8, 1)[g], q(s$m1_grid[, g]), q(s$m2_grid[, g])))
