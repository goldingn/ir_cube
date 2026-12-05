# Where do the divergences of the logistic beta-binomial fit sit?
#   Rscript diagnose_funnel.R <fit name> <adapt_delta> <max_treedepth>
source("fit_models.R")
args <- commandArgs(trailingOnly = TRUE)
spec <- filter(fit_specs(), name == args[1])
ds <- data_sets()
sm <- readRDS("fits/stan_model.rds")
data <- c(ds[[spec$data_set]]$data,
          list(form = if (spec$form == "logistic") 1L else 2L,
               bioassay_model = if (spec$bioassay_model == "binomial") 1L else 2L,
               latent_prior = if (spec$latent_prior == "uniform") 1L else 2L,
               latent_prior_mu = spec$latent_prior_mu,
               latent_prior_sd = spec$latent_prior_sd))
start <- Sys.time()
fit <- sampling(sm, data = data, chains = 4, cores = 4, iter = 4000,
                warmup = 2000, seed = 20261130, refresh = 0,
                control = list(adapt_delta = as.numeric(args[2]),
                               max_treedepth = as.integer(args[3])))
cat("seconds", as.numeric(difftime(Sys.time(), start, units = "secs")), "\n")
cat("divergent", get_num_divergent(fit), " treedepth hits", get_num_max_treedepth(fit),
    " bfmi", round(get_bfmi(fit), 2), "\n")
sp <- get_sampler_params(fit, inc_warmup = FALSE)
div <- unlist(lapply(sp, function(x) x[, "divergent__"]))
td <- unlist(lapply(sp, function(x) x[, "treedepth__"]))
e <- rstan::extract(fit, pars = c("sigma", "a", "b", "sigma_b", "sigma_h"), permuted = FALSE)
sig <- as.vector(e[, , "sigma"])
cat("sigma quantiles, all:\n"); print(round(quantile(sig, c(0.01, 0.05, 0.25, 0.5, 0.75)), 3))
if (any(div == 1)) {
  cat("sigma at divergent iterations:\n"); print(round(quantile(sig[div == 1], c(0, 0.25, 0.5, 0.75, 1)), 3))
}
cat("median treedepth by sigma quartile:\n")
print(tapply(td, cut(sig, quantile(sig, 0:4 / 4), include.lowest = TRUE), median))
s <- summarise_draws(as_draws_array(fit), "rhat", "ess_bulk", "ess_tail")
print(s %>% filter(variable %in% c("a", "b", "sigma", "sigma_b", "sigma_h", "lp__")))
