# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# Fits nearby_smooth.stan to each named data file (data/<name>.rds), one after another, 4 chains in parallel,
# 1000 warmup + 1000 draws, adapt_delta 0.95, max treedepth 12, init 0.5 (as nearby_v2). A fit with any divergence,
# Rhat > 1.01 or bulk/tail ESS < 400 is refitted once with 2000 + 2000 and adapt_delta 0.99 (nearby_v2's refit rule).
# Saves fits/<name>.rds: draws (U, the site trajectories at every year, and d, the cell effects, in all-data fits only)
# and diagnostics of the final fit.    Rscript fit.R <name> ...
suppressMessages(library(rstan))
rstan_options(auto_write = TRUE)
OUT <- "/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/nearby_smooth"
mod <- stan_model(file.path(OUT, "nearby_smooth.stan"))
base_pars <- c("mu", "lambda", "m", "lev", "c", "u_p", "sigma_a", "sigma_w", "sigma_e", "sigma_c", "sigma_d", "w", "e",
               "z_d")
run <- function(d, name, warm, draws, adapt, full) {
  pars <- c(base_pars, if (full) "U")
  t0 <- Sys.time(); seed <- 1 + sum(utf8ToInt(name))
  f <- sampling(mod, data = d, chains = 4, cores = 4, warmup = warm, iter = warm + draws, seed = seed, init = 0.5,
                control = list(adapt_delta = adapt, max_treedepth = 12), refresh = 0, pars = pars)
  sp <- get_sampler_params(f, inc_warmup = FALSE)
  # diagnostics on the parameters (not U, u_p, which are functions of them); Ethiopia's fixed lev deviation and
  # unused e rows have NA or trivial Rhat and are kept (e is sampled from its prior there)
  mon <- monitor(as.array(f, pars = setdiff(pars, c("U", "u_p"))), warmup = 0, print = FALSE)
  diag <- data.frame(name = name, warmup = warm, draws = draws, adapt_delta = adapt,
                     secs = as.numeric(difftime(Sys.time(), t0, units = "secs")), seed = seed,
                     divergences = sum(sapply(sp, function(x) sum(x[, "divergent__"]))),
                     treedepth_hits = sum(sapply(sp, function(x) sum(x[, "treedepth__"] >= 12))),
                     max_rhat = max(mon[, "Rhat"], na.rm = TRUE), min_bulk_ess = min(mon[, "Bulk_ESS"], na.rm = TRUE),
                     min_tail_ess = min(mon[, "Tail_ESS"], na.rm = TRUE),
                     worst_rhat_par = rownames(mon)[which.max(mon[, "Rhat"])])
  dr <- rstan::extract(f, pars = setdiff(pars, c("w", "e", "z_d")))
  if (full) dr$d <- rstan::extract(f, pars = "z_d")$z_d * as.vector(dr$sigma_d)
  list(draws = dr, diag = diag)
}
for (name in commandArgs(TRUE)) {
  d <- readRDS(file.path(OUT, "data", paste0(name, ".rds"))); years <- d$years; d$years <- NULL
  full <- grepl("__full$", name)
  r <- run(d, name, 1000, 1000, 0.95, full)
  bad <- with(r$diag, divergences > 0 || max_rhat > 1.01 || min_bulk_ess < 400 || min_tail_ess < 400)
  cat(format(Sys.time()), name, paste(names(r$diag)[-1], unlist(r$diag[-1]), collapse = " "), "\n")
  if (bad) {
    first <- r$diag
    r <- run(d, name, 2000, 2000, 0.99, full); r$first_pass <- first
    cat(format(Sys.time()), name, "REFIT", paste(names(r$diag)[-1], unlist(r$diag[-1]), collapse = " "), "\n")
  }
  r$years <- years
  saveRDS(r, file.path(OUT, "fits", paste0(name, ".rds")))
}
