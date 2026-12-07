# Sampling the hut model (hut_model.R) with greta's hmc(): 4 chains, 1000 warm-up iterations, the number of leapfrog
# steps drawn from 30-60 afresh for each batch of 10 iterations, a few variables started near the posterior
# (starting_values). Used by fit.R and stepping_stones.R, after start_greta() (the repository's R/greta_setup.R).
#   draws <- sample_hut_model(m, arrays, start, n_samples, seed)   m from hut_model(); greta draws of the named greta
#                                                                   arrays `arrays` (the model's targets)
#   q <- draws_of(chains_of(draws), names)   named arrays at every draw: draws first, scalars as vectors
#   fit <- fit_hut_model(d, name)            2000 draws, seed 2026: the saved fit, below
# The saved fit: draws (hut_model()'s m$draws: the parameters, the bioassay mortality k and site trajectories, the
# random effects, the 72 h hazard L72 and logit 24 h share lf of every arm and the net hazards Hn, Hc, Hf, Hd; and the
# log-likelihoods of R/loglik.R: mortality summed by net type, ll_untr, ll_pyr, ll_pbo, ll_dual, and, with feeding and
# entry, ll_fed_i, ll_det_i pointwise), minutes, rejections (numerical rejections while sampling), max_rhat, min_ess,
# diag (one row of these) and summary (mean, sd, 2.5% and 97.5% quantiles, bulk ESS and R-hat of each parameter
# element, rows "name" or "name[i]").
source(file.path(HUT, "model/hut_model.R")); source(file.path(HUT, "R/loglik.R"))

# Starting values near the posterior, by fit, of the variables of hut_model()'s m$start: warm-up starts there rather
# than at greta's default (the free state near 0). They do not change the model.
starting_values <- list(
  final = list(alpha = -2.36, logit_rho_h = -3.66, tau_s = 0.35, logit_rho_fed = c(-3.36, -4.19), isp_det = 0.28,
               zeta_dc = c(0.43, 0.73)),
  kform_spline = list(alpha = -2.42, logit_rho_h = -3.55, tau_s = 0.39),
  kform_linear = list(alpha = -2.44, logit_rho_h = -3.55),
  kform_churcher_fixed = list(alpha = -2.33, logit_rho_h = -3.24),
  kform_churcher_refit = list(alpha = -2.39, logit_rho_h = -3.40),
  kform_nash_logistic = list(alpha = -2.39, logit_rho_h = -3.40))

# greta's model() names its target arrays by the expressions in its call, so it is called with one name per array
model_of <- function(arrays) eval(as.call(c(quote(greta::model), lapply(names(arrays), as.name))), arrays)

# The starting values of each chain: `values` of the variables `vars` (hut_model()'s m$start), with the jitter greta
# gives the other variables' starting values, N(0, 0.1^2) on the free scale, which each variable's constraint sets:
# log(v - lower) for a variable bounded below, v for an unbounded one
chain_initials <- function(values, vars, chains) {
  lower <- lapply(names(values), function(name) {
    node <- attr(vars[[name]], "node")
    stopifnot(all(node$upper == Inf), all(node$lower == -Inf) || all(is.finite(node$lower)))
    as.vector(node$lower)
  })
  lapply(seq_len(chains), function(chain) {
    do.call(initials, Map(function(v, lo) {
      e <- rnorm(length(v), 0, 0.1)
      if (all(lo == -Inf)) v + e else lo + (v - lo) * exp(e)
    }, values, lower))
  })
}

sample_hut_model <- function(m, arrays, start, n_samples, seed) {
  set.seed(seed)
  model <- model_of(arrays)
  inits <- chain_initials(start, m$start, chains = 4)
  # greta finds the variables named in initials() where mcmc() is called: among m$start
  with(m$start, mcmc(model, sampler = hmc(Lmin = 30, Lmax = 60), chains = 4, warmup = 1000, n_samples = n_samples,
                     initial_values = inits, pb_update = 10, verbose = FALSE))
}

# proposals rejected while sampling for a non-finite log density or gradient
numerical_rejections <- function(draws) attr(draws, "model_info")$samplers[[1]]$numerical_rejections

# greta draws per chain as a matrix, iterations x elements, columns "name" or "name[i]"
chains_of <- function(draws) {
  lapply(draws, function(x) {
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
  arrays <- c(m$draws, m$likelihood[setdiff(names(m$likelihood), names(m$draws))])
  draws <- sample_hut_model(m, arrays, starting_values[[name]], n_samples = 2000, seed = 2026)
  minutes <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  chains <- chains_of(draws)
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
  q <- draws_of(chains, names(arrays))
  ll <- mort_ll(q, d)
  by_type <- function(t) rowSums(ll[, d$type_a == t, drop = FALSE])
  q <- c(q[names(m$draws)], list(ll_untr = by_type(0), ll_pyr = by_type(1), ll_pbo = by_type(2), ll_dual = by_type(3)),
         if (!is.null(d$y_f)) list(ll_fed_i = fed_ll(q, d), ll_det_i = entry_ll(q, d)))
  print(diag)
  print(round(summary[, c("mean", "2.5%", "97.5%", "ess_bulk", "rhat")], 3))
  list(draws = q, minutes = minutes, rejections = diag$rejections, max_rhat = diag$max_rhat, min_ess = diag$min_ess,
       diag = diag, summary = summary)
}
