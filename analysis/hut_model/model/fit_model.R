# Sampling the hut model (hut_model.R) with greta's hmc(): 4 chains, 1000 warm-up iterations, the number of leapfrog
# steps drawn from 30-60 afresh for each batch of 10 iterations, greta's default initial values. Used by fit.R and
# stepping_stones.R, after start_greta() (the repository's R/greta_setup.R).
#   draws <- sample_hut_model(m, n_samples, seed)   m from hut_model(); greta draws of m's parameters
#   q <- draws_of(chains_of(m, arrays, draws), names(arrays))   named greta arrays at every draw: draws first,
#                                                                 scalars as vectors
#   fit <- fit_hut_model(d, name)                   2000 draws, seed 2026: the saved fit, below
# The saved fit: draws (hut_model()'s m$draws: the parameters, the bioassay mortality k and site trajectories, the
# random effects, the 72 h hazard L72 and logit 24 h share lf of every arm and the net hazards Hn, Hc, Hf, Hd; and the
# log-likelihoods of R/loglik.R: mortality summed by net type, ll_untr, ll_pyr, ll_pbo, ll_dual, and, with feeding and
# entry, ll_fed_i, ll_det_i pointwise), minutes, rejections (numerical rejections while sampling), max_rhat, min_ess,
# diag (one row of these) and summary (mean, sd, 2.5% and 97.5% quantiles, bulk ESS and R-hat of each parameter
# element, rows "name" or "name[i]").
source(file.path(HUT, "model/hut_model.R")); source(file.path(HUT, "R/loglik.R"))

sample_hut_model <- function(m, n_samples, seed) {
  set.seed(seed)
  mcmc(m$model, sampler = hmc(Lmin = 30, Lmax = 60), chains = 4, warmup = 1000, n_samples = n_samples,
       pb_update = 10, verbose = FALSE)
}

# proposals rejected while sampling for a non-finite log density or gradient
numerical_rejections <- function(draws) attr(draws, "model_info")$samplers[[1]]$numerical_rejections

# named greta arrays (vectors) of hut model m at every draw: per chain a matrix, iterations x elements, columns "name"
# or "name[i]". One calculate() for all of them, with m's parameters, so that the calculation's free state is the
# model's (a parameter the arrays do not depend on would otherwise be missing from it); greta names its results by the
# expressions in its call, so it is called with one name per array
chains_of <- function(m, arrays, draws) {
  arrays <- c(arrays, m$parameters[setdiff(names(m$parameters), names(arrays))])
  call <- as.call(c(quote(greta::calculate), lapply(names(arrays), as.name), list(values = quote(.draws))))
  lapply(eval(call, c(arrays, list(.draws = draws))), function(x) {
    x <- as.matrix(x)
    colnames(x) <- sub(",1\\]$", "]", colnames(x))
    x
  })
}

# each named array's columns of `chains`, chains stacked: draws first, scalars as vectors
draws_of <- function(chains, names) {
  x <- do.call(rbind, chains)
  variable <- sub("\\[.*$", "", colnames(x))
  sapply(names, function(name) {
    v <- unname(x[, variable == name, drop = FALSE])
    if (ncol(v) == 1) as.vector(v) else v
  }, simplify = FALSE)
}

fit_hut_model <- function(d, name) {
  t0 <- Sys.time()
  m <- hut_model(d)
  draws <- sample_hut_model(m, n_samples = 2000, seed = 2026)
  minutes <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  chains <- chains_of(m, c(m$draws, m$likelihood[setdiff(names(m$likelihood), names(m$draws))]), draws)
  # the parameters: what is saved but the arrays by population, arm, product and random effect, and constants (m of
  # the reference pyrethroid), as iterations x chains x elements
  per_unit <- c("k", "lev_s", "slope_s", "L72", "lf", "Hn", "Hc", "Hf", "Hd", grep("^z_", names(m$draws), value = TRUE))
  main <- setdiff(names(m$draws), per_unit)
  columns <- colnames(chains[[1]])[sub("\\[.*$", "", colnames(chains[[1]])) %in% main]
  parameters <- aperm(simplify2array(lapply(chains, function(x) x[, columns, drop = FALSE])), c(1, 3, 2))
  parameters <- parameters[, , apply(parameters, 3, sd) > 0, drop = FALSE]
  summ <- posterior::summarise_draws(posterior::as_draws_array(parameters), mean, sd, ~quantile(.x, c(0.025, 0.975)),
                                     posterior::ess_bulk, posterior::rhat)
  summary <- `dimnames<-`(as.matrix(summ[, -1]), list(summ$variable, c("mean", "sd", "2.5%", "97.5%", "ess_bulk", "rhat")))
  diag <- data.frame(name = name, minutes = minutes, rejections = numerical_rejections(draws),
                     max_rhat = max(summary[, "rhat"]), min_ess = min(summary[, "ess_bulk"]),
                     worst = rownames(summary)[which.min(summary[, "ess_bulk"])])
  q <- draws_of(chains, c(names(m$draws), names(m$likelihood)))
  ll <- mort_ll(q, d)
  by_type <- function(t) rowSums(ll[, d$type_a == t, drop = FALSE])
  q <- c(q[names(m$draws)], list(ll_untr = by_type(0), ll_pyr = by_type(1), ll_pbo = by_type(2), ll_dual = by_type(3)),
         if (d$NF > 0) list(ll_fed_i = fed_ll(q, d), ll_det_i = entry_ll(q, d)))
  print(diag)
  print(round(summary[, c("mean", "2.5%", "97.5%", "ess_bulk", "rhat")], 3))
  list(draws = q, minutes = minutes, rejections = diag$rejections, max_rhat = diag$max_rhat, min_ess = diag$min_ess,
       diag = diag, summary = summary)
}
