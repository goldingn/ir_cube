# One greta fit of joint_v4 (model.R), 4 chains, greta's hmc(). Run from a job directory holding frozen copies of
# model.R, fit.R, greta_setup.R and chain_checks.R (from the ir_cube repository's R/), and data/stan_data_main.rds
# (launch_job.sh makes one; on RunPod, pod_run.sh runs it).
#   Rscript fit.R <warmup> <samples> <Lmin> <Lmax> <seed> <threads> [centre]
# centre: comma-separated reparameterisations of build_joint_v4() (model.R), or none
# The warmup runs with mcmc() and the first 10 draws, then the remaining draws with extra_samples(), so that the
# sampling time is timed apart from the warmup. The number of leapfrog steps is drawn from Lmin:Lmax afresh for each
# burst of 10 iterations (pb_update), as the ir_cube dynamical model. Writes fit.rds: the traced draws and the free
# state of each chain, the tuned sampler (epsilon, diag_sd, L), numerical rejections, the seconds of warmup and of
# sampling, the free-state layout, the chains' log density and check_chains().
args <- commandArgs(TRUE)
warmup <- as.integer(args[1]); samples <- as.integer(args[2]); Lmin <- as.integer(args[3])
Lmax <- as.integer(args[4]); seed <- as.integer(args[5]); threads <- as.integer(args[6])
centre <- if (length(args) > 6 && args[7] != "none") strsplit(args[7], ",")[[1]] else character(0)
pb_update <- 10L
source("greta_setup.R")
start_greta(threads = threads)
source("chain_checks.R")
source("model.R")
# the variables check_chains() flags on, with their units (here, the model's hyperparameters)
compared_variables <- c(mu_bar = "logit", m = "logit", beta_year = "logit per decade", sigma_c = "sd, logit",
                        sigma_b = "sd, logit", alpha = "log hazard", delta0 = "factor", sigma_0 = "sd, log",
                        sigma_eps0 = "sd, log", sigma_x = "sd, log", sigma_epsx = "sd, log", sigma_xi = "sd, log",
                        psi0 = "hazard", psi1 = "hazard", kappa = "hazard", theta = "hazard", lambda = "share",
                        tau = "years", rho_h = "correlation")
d <- readRDS("data/stan_data_main.rds")
built <- build_joint_v4(d, centre = centre)
cat(sprintf("start %s UTC: warmup %d, samples %d, L %d-%d, seed %d, threads %d, centre: %s\n",
            format(Sys.time(), tz = "UTC"), warmup, samples, Lmin, Lmax, seed, threads,
            if (length(centre)) paste(centre, collapse = ",") else "none"))
set.seed(seed)
t0 <- Sys.time()
draws <- mcmc(built$model, sampler = hmc(Lmin = Lmin, Lmax = Lmax), chains = 4, warmup = warmup,
              n_samples = pb_update, pb_update = pb_update)
t1 <- Sys.time()
draws <- extra_samples(draws, n_samples = samples - pb_update, pb_update = pb_update)
t2 <- Sys.time()
warmup_seconds <- as.numeric(difftime(t1, t0, units = "secs"))
# the first pb_update draws were timed with the warmup: sampling seconds scaled to all the draws
sampling_seconds <- as.numeric(difftime(t2, t1, units = "secs")) * samples / (samples - pb_update)
sampler <- attr(draws, "model_info")$samplers[[1]]
free_blocks <- built$model$dag$example_parameters(free = TRUE)
layout <- data.frame(block = names(free_blocks), size = vapply(free_blocks, length, 1L))
layout$variable <- names(built$variables)[match(layout$block, vapply(built$variables, function(v) {
  built$model$dag$tf_name(greta:::get_node(v))
}, ""))]
lp <- chain_log_density(built$model, draws, n = 200)
check <- check_chains(draws, lp, labels = list())
fit <- list(draws = lapply(draws, as.matrix), free = lapply(attr(draws, "model_info")$raw_draws, as.matrix),
            sampler = sampler$parameters[c("epsilon", "diag_sd", "Lmin", "Lmax")],
            numerical_rejections = sampler$numerical_rejections, warmup_seconds = warmup_seconds,
            sampling_seconds = sampling_seconds, layout = layout, lp = lp, check = check,
            settings = list(warmup = warmup, samples = samples, Lmin = Lmin, Lmax = Lmax, seed = seed,
                            threads = threads, pb_update = pb_update, centre = centre))
saveRDS(fit, "fit.rds")
cat(sprintf("end %s UTC: warmup %.0f s, sampling %.0f s, numerical rejections in sampling %d\n",
            format(Sys.time(), tz = "UTC"), warmup_seconds, sampling_seconds, sampler$numerical_rejections))
cat(chain_check_lines(check), sep = "\n")
