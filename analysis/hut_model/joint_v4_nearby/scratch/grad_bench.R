# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
source("/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/joint_v4_nearby/common.R")
rstan_options(auto_write = TRUE)
model <- stan_model(file.path(NB, "joint_v4_nearby.stan"))
bench <- function(opts) {
  d <- stan_data(opts = opts)
  f <- sampling(model, data = d, chains = 1, iter = 1, refresh = 0, seed = 1)
  up <- get_num_upars(f)
  x <- rnorm(up, 0, 0.1)
  t <- system.time(for (i in 1:200) g <- grad_log_prob(f, x))["elapsed"] / 200
  cat(option_label(opts), "NN", d$NN, "upars", up, "ms per gradient", round(1000 * t, 2), "\n")
}
bench(modifyList(default_opts, list(drop_pbo = 1)))
bench(modifyList(default_opts, list(drop_pbo = 1, nearby_km = 100, nearby_window = 1)))
bench(modifyList(default_opts, list(drop_pbo = 1, nearby_km = 100, nearby_window = 0, loc_slope = 1)))
bench(modifyList(default_opts, list(drop_pbo = 1, nearby_km = 200, nearby_window = 0, loc_slope = 1)))
