# One greta fit of a hut model (model.R), 4 chains, greta's hmc(). Run from a job directory holding frozen copies of
# model.R, fit.R, greta_setup.R and chain_checks.R (from the ir_cube repository's R/), and data/<fit>.rds
# (launch_job.sh makes one).
#   Rscript fit.R <fit> <k_form> <warmup> <samples> <Lmin> <Lmax> <seed> <threads>
# As joint_v4_greta/fit.R: the warmup runs with mcmc() and the first 10 draws, then the remaining draws with
# extra_samples(), so that sampling is timed apart from warmup; the number of leapfrog steps is drawn from Lmin:Lmax
# afresh for each burst of 10 iterations (pb_update). Initial values: greta's default. Writes fit.rds: the traced
# draws (the sampled variables and Stan's derived parameters) and the free state of each chain, the tuned sampler
# (epsilon, diag_sd, L), numerical rejections, the seconds of warmup and of sampling, the free-state layout, the
# chains' log density and check_chains().
args <- commandArgs(TRUE)
fit_name <- args[1]; k_form <- args[2]
warmup <- as.integer(args[3]); samples <- as.integer(args[4]); Lmin <- as.integer(args[5])
Lmax <- as.integer(args[6]); seed <- as.integer(args[7]); threads <- as.integer(args[8])
pb_update <- 10L
source("greta_setup.R")
start_greta(threads = threads)
source("chain_checks.R")
source("model.R")
# the variables check_chains() flags on: the model's hyperparameters
compared_variables <- c(mu = "", beta = "", m_free = "", sigma_a = "", sigma_g = "", sigma_d = "", sigma_c = "",
                        alpha = "", sigma_0 = "", sigma_eps0 = "", sigma_x = "", sigma_epsx = "", mu_x = "", mu_f = "",
                        T_half = "", eta_chl = "", sigma_nu = "", lr_east = "", lr_funestus = "", tau_s = "",
                        c_spl = "", eta0 = "", eta1 = "", chf_a = "", chf_b = "", chf_al1 = "", chf_al2 = "",
                        phi = "", phi_E = "", ell_B = "", beta_f = "", gamma_f = "", sigma_f = "", rho_h = "",
                        lr_feed = "", lr_enter = "", alpha_f = "", sigma_0f = "", sigma_eps0f = "", lam_fed = "",
                        lam_fed_c = "", zeta_fc = "", rho_fed = "", mu_c0 = "", sigma_c0 = "", sigma_cs = "",
                        sigma_ct = "", lam_det = "", lam_det_c = "", zeta_dc = "", isp_det = "")
d <- readRDS(file.path("data", paste0(fit_name, ".rds")))
built <- build_hut_model(d, k_form)
cat(sprintf("start %s: %s (%s), warmup %d, samples %d, L %d-%d, seed %d, threads %d\n",
            format(Sys.time(), tz = "Australia/Perth", usetz = TRUE), fit_name, k_form, warmup, samples, Lmin, Lmax,
            seed, threads))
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
            settings = list(fit = fit_name, k_form = k_form, warmup = warmup, samples = samples, Lmin = Lmin,
                            Lmax = Lmax, seed = seed, threads = threads, pb_update = pb_update))
saveRDS(fit, "fit.rds")
cat(sprintf("end %s: warmup %.0f s, sampling %.0f s, numerical rejections in sampling %d\n",
            format(Sys.time(), tz = "Australia/Perth", usetz = TRUE), warmup_seconds, sampling_seconds,
            sampler$numerical_rejections))
cat(chain_check_lines(check), sep = "\n")
