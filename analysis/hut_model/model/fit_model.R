# Sampling the hut model (hut_model.R) with greta's hmc(): 4 chains, 1000 warm-up iterations, the number of leapfrog
# steps drawn from 30-60 afresh for each batch of 10 iterations, greta's default initial values. Used by fit.R and
# stepping_stones.R, after start_greta() (the repository's R/greta_setup.R).
#   draws <- sample_hut_model(m, n_samples, seed)   m from hut_model(); greta draws of m's parameters
#   q <- draws_of(arrays, draws)                    named greta arrays at every draw: draws first, scalars as vectors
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

draws_of <- function(arrays, draws) {
  lapply(arrays, function(a) {
    x <- unname(as.matrix(calculate(a, values = draws)))
    if (ncol(x) == 1) as.vector(x) else x
  })
}

# a 3-d array of the elements of named greta arrays at every draw: iterations x chains x elements ("name", "name[i]")
chains_of <- function(arrays, draws) {
  per_array <- lapply(names(arrays), function(name) {
    x <- simplify2array(lapply(calculate(arrays[[name]], values = draws), as.matrix))   # iterations x elements x chains
    dimnames(x)[[2]] <- if (dim(x)[2] == 1) name else sprintf("%s[%d]", name, seq_len(dim(x)[2]))
    aperm(x, c(1, 3, 2))
  })
  abind <- function(a, b) array(c(a, b), dim(a) + c(0, 0, dim(b)[3]),
                                list(NULL, NULL, c(dimnames(a)[[3]], dimnames(b)[[3]])))
  Reduce(abind, per_array)
}

fit_hut_model <- function(d, name) {
  t0 <- Sys.time()
  m <- hut_model(d)
  draws <- sample_hut_model(m, n_samples = 2000, seed = 2026)
  minutes <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  # the parameters: what is saved but the arrays by population, arm, product and random effect
  per_unit <- c("k", "lev_s", "slope_s", "L72", "lf", "Hn", "Hc", "Hf", "Hd", grep("^z_", names(m$draws), value = TRUE))
  chains <- chains_of(m$draws[setdiff(names(m$draws), per_unit)], draws)
  chains <- chains[, , apply(chains, 3, sd) > 0, drop = FALSE]   # constants: m of the reference pyrethroid
  summ <- posterior::summarise_draws(posterior::as_draws_array(chains), mean, sd, ~quantile(.x, c(0.025, 0.975)),
                                     posterior::ess_bulk, posterior::rhat)
  summary <- `dimnames<-`(as.matrix(summ[, -1]), list(summ$variable, c("mean", "sd", "2.5%", "97.5%", "ess_bulk", "rhat")))
  diag <- data.frame(name = name, minutes = minutes, rejections = numerical_rejections(draws),
                     max_rhat = max(summary[, "rhat"]), min_ess = min(summary[, "ess_bulk"]),
                     worst = rownames(summary)[which.min(summary[, "ess_bulk"])])
  q <- draws_of(c(m$draws, m$likelihood[setdiff(names(m$likelihood), names(m$draws))]), draws)
  ll <- mort_ll(q, d)
  by_type <- function(t) rowSums(ll[, d$type_a == t, drop = FALSE])
  q <- c(q[names(m$draws)], list(ll_untr = by_type(0), ll_pyr = by_type(1), ll_pbo = by_type(2), ll_dual = by_type(3)),
         if (d$NF > 0) list(ll_fed_i = fed_ll(q, d), ll_det_i = entry_ll(q, d)))
  print(diag)
  print(round(summary[, c("mean", "2.5%", "97.5%", "ess_bulk", "rhat")], 3))
  list(draws = q, minutes = minutes, rejections = diag$rejections, max_rhat = diag$max_rhat, min_ess = diag$min_ess,
       diag = diag, summary = summary)
}
