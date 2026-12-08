# Fit the hut model (R/hut_model.R): model data HUT_OUT/model_data/<fit>.rds, fit HUT_OUT/fits/<fit>.rds. From the
# repository root, in a memory-capped scope (on a pod: docker/README.md), e.g.
#   systemd-run --user --scope -p MemoryMax=6G Rscript R/fit_hut_model.R final
# TensorFlow runs on 2 threads (greta's 4 chains in one process use about 2.4 cores).
# fit_hut_model(d, name) samples 2000 draws per chain, seed 2026, and returns the saved fit.
# The saved fit: draws (hut_model()'s m$draws: the parameters, the bioassay mortality k and site trajectories, the
# random effects, the 72 h hazard L72 and logit 24 h share lf of every arm and the net hazards Hn, Hc, Hf, Hd; and the
# log-likelihoods of R/hut_model_functions.R: mortality summed by net type, ll_untr, ll_pyr, ll_pbo, ll_dual, and, with
# feeding and entry, ll_fed_i, ll_det_i pointwise), diag (one row: name, minutes, rejections (numerical rejections while
# sampling), max_rhat, min_ess and the parameter of min_ess, worst) and summary (mean, sd, 2.5% and 97.5% quantiles,
# bulk ESS and R-hat of each parameter element, rows "name" or "name[i]").
source("R/hut_model_functions.R")
source("R/greta_setup.R")
start_greta(threads = 2)
source("R/hut_model.R")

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
  list(draws = q, diag = diag, summary = summary)
}

for (name in commandArgs(TRUE)) {
  d <- readRDS(file.path(HUT_OUT, "model_data", paste0(name, ".rds")))
  saveRDS(fit_hut_model(d, name), file.path(out_dir("fits"), paste0(name, ".rds")))
}
