# Fit Nash et al. 2021's bioassay vs EHT models (logistic and log-logistic),
# each with a binomial (Nash) and a beta-binomial bioassay measurement model,
# on the Churcher 2024 fit subset (main), Nash's 77 rows (check) and the
# cleaned Churcher subset (data-handling check).
#
#   cd <this folder>; Rscript fit_models.R [fit names...]
#
# With no arguments it fits every fit in fit_specs() that has no saved result
# in fits/. One fit at a time, 4 chains on 4 cores; Nash's sampler settings
# (4 chains of 4000 iterations, 2000 warm-up). adapt_delta starts at Stan's
# default 0.8 and is raised to 0.95, then 0.99, only if there are divergences.

source("prepare_data.R")
library(rstan)
library(posterior)

fit_specs <- function() {
  main <- expand_grid(
    data_set = c("churcher51", "nash77", "churcher51_clean"),
    form = c("logistic", "loglogistic"),
    bioassay_model = c("binomial", "betabinomial")
  ) %>%
    mutate(latent_prior = "uniform", latent_prior_mu = 0, latent_prior_sd = 1,
           bioassay_location = TRUE)
  # sensitivity checks on the main data set: a wider prior on logit latent
  # bioassay survival, N(0, 3) in place of U(0, 1) (logistic(0, 1), SD 1.81),
  # and no location effect on bioassay survival
  churcher <- main %>% filter(data_set == "churcher51")
  sensitivity <- bind_rows(
    churcher %>% mutate(latent_prior = "normal_logit", latent_prior_sd = 3),
    churcher %>% mutate(bioassay_location = FALSE)
  )
  bind_rows(main, sensitivity) %>%
    mutate(name = paste(data_set, form, bioassay_model, latent_prior,
                        if_else(bioassay_location, "loc", "noloc"), sep = "__"))
}

fit_one <- function(spec, ds, sm) {
  data <- c(
    ds[[spec$data_set]]$data,
    list(
      form = if (spec$form == "logistic") 1L else 2L,
      bioassay_model = if (spec$bioassay_model == "binomial") 1L else 2L,
      latent_prior = if (spec$latent_prior == "uniform") 1L else 2L,
      latent_prior_mu = spec$latent_prior_mu,
      latent_prior_sd = spec$latent_prior_sd,
      bioassay_location = as.integer(spec$bioassay_location)
    )
  )
  for (adapt_delta in c(0.8, 0.95, 0.99)) {
    start <- Sys.time()
    fit <- sampling(sm, data = data, chains = 4, cores = 4, iter = 4000,
                    warmup = 2000, seed = 20261130, refresh = 0,
                    control = list(adapt_delta = adapt_delta))
    seconds <- as.numeric(difftime(Sys.time(), start, units = "secs"))
    divergent <- get_num_divergent(fit)
    if (divergent == 0) break
  }
  draws <- as_draws_array(fit)
  conv <- summarise_draws(draws, "rhat", "ess_bulk", "ess_tail")
  diagnostics <- tibble(
    name = spec$name,
    adapt_delta = adapt_delta,
    seconds = seconds,
    divergent = divergent,
    max_treedepth_hits = get_num_max_treedepth(fit),
    min_bfmi = min(get_bfmi(fit)),
    max_rhat = max(conv$rhat, na.rm = TRUE),
    worst_rhat_variable = conv$variable[which.max(conv$rhat)],
    min_ess_bulk = min(conv$ess_bulk, na.rm = TRUE),
    min_ess_tail = min(conv$ess_tail, na.rm = TRUE)
  )
  keep <- c("a", "b", "sigma", "sigma_b[1]", "sigma_h", "lp__",
            paste0("mort_latent[", seq_len(data$P), "]"))
  draws <- subset_draws(draws, variable = intersect(keep, variables(draws)))
  if ("sigma_b[1]" %in% variables(draws)) {
    draws <- rename_variables(draws, sigma_b = `sigma_b[1]`)
  }
  list(spec = spec, diagnostics = diagnostics, draws = draws,
       convergence = conv)
}

if (sys.nframe() == 0) {
  specs <- fit_specs()
  args <- commandArgs(trailingOnly = TRUE)
  todo <- if (length(args)) {
    filter(specs, name %in% args)
  } else {
    filter(specs, !file.exists(file.path("fits", paste0(name, ".rds"))))
  }
  ds <- data_sets()
  sm <- readRDS("fits/stan_model.rds")
  for (i in seq_len(nrow(todo))) {
    spec <- todo[i, ]
    cat(format(Sys.time(), tz = "Australia/Perth", usetz = TRUE), "fitting", spec$name, "\n")
    result <- fit_one(spec, ds, sm)
    saveRDS(result, file.path("fits", paste0(spec$name, ".rds")))
    print(as.data.frame(result$diagnostics))
  }
}
