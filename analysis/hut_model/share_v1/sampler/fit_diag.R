# Sampler test driver (copy of runpod/pod_fit_cond.R's sampling call: 4 chains, 1000 warmup + 2000 draws, seed 2026,
# adapt_delta 0.95 (env ADAPT), max treedepth 12 (env TREEDEPTH)); saves the whole stanfit for diagnostics.
#   Rscript fit_diag.R <name> <tag>     (run in a job folder with joint_cond.stan, data/<name>.rds, fits/)
suppressMessages(library(rstan))
rstan_options(auto_write = TRUE)
args <- commandArgs(TRUE); name <- args[1]; tag <- args[2]
mod <- stan_model("joint_cond.stan")
ADAPT <- as.numeric(Sys.getenv("ADAPT", "0.95")); TD <- as.integer(Sys.getenv("TREEDEPTH", "12"))
d <- readRDS(file.path("data", paste0(name, ".rds")))
t0 <- Sys.time()
fit <- sampling(mod, data = d, chains = 4, cores = 4, warmup = 1000, iter = 3000, seed = 2026,
                control = list(adapt_delta = ADAPT, max_treedepth = TD), refresh = 0,
                pars = c("L72", "lf", "u_lat", "lev_s", "slope_s"), include = FALSE)
minutes <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
saveRDS(list(fit = fit, minutes = minutes, adapt = ADAPT, treedepth = TD), file.path("fits", paste0(name, "_", tag, ".rds")))
sp <- get_sampler_params(fit, inc_warmup = FALSE)
cat(sprintf("%s %s: %.1f min, divergent %d, treedepth hits %d, mean leapfrog %.0f\n", name, tag, minutes,
            sum(sapply(sp, function(x) sum(x[, "divergent__"]))), sum(sapply(sp, function(x) sum(x[, "treedepth__"] >= TD))),
            mean(sapply(sp, function(x) mean(x[, "n_leapfrog__"])))))
print(get_elapsed_time(fit))
