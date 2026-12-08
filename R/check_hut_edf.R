# Effective degrees of freedom of the hut-model fits, split by block of parameters (Hodges & Sargent 2001; partitioned
# as in Cui, Hodges, Kong & Carlin 2010), from the saved draws:
#   Rscript R/check_hut_edf.R [root]   root holding fits/ and model_data/ (default HUT_TMP); writes edf_blocks.csv,
#                                      edf_parameters.csv and edf_loo.csv there
# Each parameter is put on an unconstrained scale where the parameters are independent a priori: the model's
# non-centred form (standard normal raw site, trial, block, product and population effects; the site and trial effects
# of sites with one trial un-rotated, R/hut_model.R site_trial_effects()), positive parameters on the log scale, (0, 1)
# parameters on the logit scale, site and trial SDs as log total variance and logit fraction, spline coefficients as
# c_1, log tau and log increments. With a diagonal prior covariance, tr(I - Sigma_post Sigma_prior^-1) is the sum over
# parameters of their posterior contraction 1 - var_post / var_prior, so the blocks add up to the total. Prior variances
# by simulation. Not saved, so left out: the nearby-bioassay grid-cell effects z_d (one per grid cell, NLOC).
# Alongside: PSIS-LOO's effective number of parameters p_loo of the hut data, by data type (Vehtari et al. 2017).
source("R/hut_model_functions.R")
root <- commandArgs(TRUE)[1]
if (is.na(root)) root <- HUT_TMP
set.seed(1)
N <- 1e6
prior_var <- list(
  normal = function(sd) sd^2,
  log_half_normal = var(log(abs(rnorm(N)))),
  log_half_cauchy = var(log(abs(rcauchy(N)))),
  log_exponential = var(log(rexp(N))),
  logit_beta_half = var(qlogis(rbeta(N, 0.5, 0.5))),
  logit_uniform = var(qlogis(runif(N))))

# one row per parameter element: block, parameter, posterior and prior variance on the free scale
rows <- function(block, name, x, pv) {
  x <- as.matrix(x)
  data.frame(block = block, parameter = if (ncol(x) == 1) name else sprintf("%s[%d]", name, seq_len(ncol(x))),
             var_post = apply(x, 2, var), var_prior = pv)
}

# site and trial effects: log V, logit s and the raw effects
site_trial <- function(block, q, d, sigma_site, sigma_trial, z_site, z_trial) {
  ss <- q[[sigma_site]]; st <- q[[sigma_trial]]
  V <- ss^2 + st^2; s <- ss^2 / V
  zs <- q[[z_site]]; zt <- q[[z_trial]]
  raw_site <- zs; raw_trial <- zt
  single <- which(tabulate(d$site_t, d$S) == 1)
  first <- match(single, d$site_t)
  raw_site[, single] <- sqrt(s) * zs[, single] + sqrt(1 - s) * zt[, first]
  raw_trial[, first] <- sqrt(1 - s) * zs[, single] - sqrt(s) * zt[, first]
  rbind(rows(block, paste0("logV_", sigma_site), log(V), prior_var$log_exponential),
        rows(block, paste0("logit_s_", sigma_site), qlogis(s), prior_var$logit_beta_half),
        rows(block, paste0("raw_", z_site), raw_site, 1),
        rows(block, paste0("raw_", z_trial), raw_trial, 1))
}

free_parameters <- function(q, d) {
  hn <- prior_var$log_half_normal
  out <- list()
  add <- function(...) out[[length(out) + 1]] <<- rows(...)
  # bioassays: the raw site level and slope effects where they enter the model (free_a, free_b)
  B <- "bioassays (k)"
  add(B, "mu", q$mu, 4); add(B, "beta", q$beta, 4); add(B, "m", q$m[, -d$ref_i, drop = FALSE], 1)
  for (p in c("sigma_a", "sigma_g", "sigma_d", "sigma_c")) add(B, p, log(q[[p]]), hn)
  base_lev <- q$mu %*% t(d$region_s); base_slope <- q$beta %*% t(d$region_s)
  fa <- which(d$free_a == 1); fb <- which(d$free_b == 1)
  add(B, "z_a", (q$lev_s[, fa] - base_lev[, fa]) / q$sigma_a, 1)
  add(B, "z_b", (q$slope_s[, fb] - base_slope[, fb]) / q$sigma_g, 1)
  add(B, "z_c", q$z_c, 1)
  # the pyrethroid-only k curve
  C <- "k curve (pyrethroid-only)"
  if (!is.null(q$c_spl)) {
    add(C, "c1_s", q$c1_s, 1.5^2); add(C, "log_tau_s", log(q$tau_s), hn)
    add(C, "log_dz_s", log(t(apply(q$c_spl, 1, diff)) / q$tau_s), hn)
  }
  if (!is.null(q$eta0)) { add(C, "log_eta0", log(q$eta0), hn); add(C, "log_eta1", log(q$eta1), hn) }
  if (!is.null(q$chf_a)) { add(C, "log_chf_a", log(q$chf_a), hn); add(C, "log_chf_b", log(q$chf_b), prior_var$log_half_cauchy) }
  if (!is.null(q$nash_beta)) {
    add(C, "log_nash_beta", log(q$nash_beta), prior_var$log_half_cauchy); add(C, "nash_alpha", q$nash_alpha, 4)
  }
  # other net effects: decay, PBO, dual AI, resistance scaling, feeding and entry insecticide terms
  E <- "other net effects"
  add(E, "log_T_half", log(q$T_half), 1.5^2); add(E, "logit_phi", qlogis(q$phi), prior_var$logit_uniform)
  add(E, "delta_E", q$delta_E, 0.25); add(E, "log_ell_B", log(q$ell_B), 0.25)
  if (!is.null(q$chf_al1)) { add(E, "chf_al1", q$chf_al1, 100); add(E, "chf_al2", q$chf_al2, 100) }
  if (!is.null(q$lr_main)) { add(E, "lr_main", q$lr_main, 0.25); add(E, "log_eta_chl", log(q$eta_chl), hn) }
  if (!is.null(q$lam_fed)) {
    for (p in c("lam_fed", "lam_fed_c", "lam_det", "lam_det_c")) add(E, paste0("log_", p), log(q[[p]]), 1)
    add(E, "log_zeta_fc", log(q$zeta_fc), 0.25); add(E, "log_zeta_dc", log(q$zeta_dc), 0.25)
  }
  if (!is.null(q$z_nu)) {
    P <- "product effects"
    add(P, "log_sigma_nu", log(q$sigma_nu), hn); add(P, "z_nu", q$z_nu, 1)
  }
  # observation model of the hut data
  O1 <- "obs: background mortality"
  add(O1, "alpha", q$alpha, 1.5^2)
  out[[length(out) + 1]] <- site_trial(O1, q, d, "sigma_0", "sigma_eps0", "z_r0", "z_eps0")
  O2 <- "obs: exposure"
  add(O2, "mu_x", q$mu_x, 1)
  out[[length(out) + 1]] <- site_trial(O2, q, d, "sigma_x", "sigma_epsx", "z_rx", "z_epsx")
  O3 <- "obs: 24 h fraction of deaths"
  add(O3, "beta_f", q$beta_f, 1); add(O3, "gamma_f", q$gamma_f, 1); add(O3, "log_sigma_f", log(q$sigma_f), hn)
  add(O3, "mu_f", q$mu_f, 1); add(O3, "z_f", q$z_f, 1)
  O4 <- "obs: overdispersion"
  add(O4, "logit_rho_h", qlogis(q$rho_h), 1)
  if (!is.null(q$lam_fed)) {
    add(O4, "logit_rho_fed", qlogis(q$rho_fed), 1); add(O4, "log_isp_det", log(q$isp_det), hn)
    O5 <- "obs: feeding baseline"
    add(O5, "alpha_f", q$alpha_f, 1)
    out[[length(out) + 1]] <- site_trial(O5, q, d, "sigma_0f", "sigma_eps0f", "z_r0f", "z_eps0f")
    O6 <- "obs: entry baseline"
    add(O6, "mu_c0", q$mu_c0, 4); add(O6, "log_sigma_c0", log(q$sigma_c0), hn); add(O6, "z_c0", q$z_c0, 1)
    out[[length(out) + 1]] <- site_trial(O6, q, d, "sigma_cs", "sigma_ct", "z_cs", "z_ct")
  }
  p <- do.call(rbind, out)
  p$contraction <- 1 - p$var_post / p$var_prior
  p
}

# PSIS-LOO p_loo of the hut data: mortality by arm (arms in the likelihood), feeding and entry by observation
loo_by_type <- function(q, d) {
  in_lik <- which((d$type_a != 2 | d$pbo_likelihood == 1) & (d$has72 == 1 | d$has24 == 1))
  ll <- list(mortality = mort_ll(q, d)[, in_lik, drop = FALSE])
  if (!is.null(q$ll_fed_i)) ll <- c(ll, list(feeding = q$ll_fed_i, entry = q$ll_det_i))
  chain <- rep(seq_len(4), each = nrow(ll[[1]]) / 4)
  do.call(rbind, lapply(names(ll), function(type) {
    x <- ll[[type]]
    l <- suppressWarnings(loo::loo(x, r_eff = loo::relative_eff(exp(x), chain)))
    data.frame(data = type, n = ncol(x), p_loo = l$estimates["p_loo", "Estimate"],
               p_loo_se = l$estimates["p_loo", "SE"], k_over_0.7 = sum(l$diagnostics$pareto_k > 0.7))
  }))
}

fits <- c(FIT, unname(KFORM_FITS))
blocks <- list(); loos <- list(); params <- list()
for (fit in fits) {
  q <- readRDS(file.path(root, "fits", paste0(fit, ".rds")))$draws
  d <- readRDS(file.path(root, "model_data", paste0(fit, ".rds")))
  p <- free_parameters(q, d)
  b <- aggregate(cbind(parameters = 1, edf = contraction) ~ block, p, sum)
  blocks[[fit]] <- cbind(fit = fit, b)
  params[[fit]] <- cbind(fit = fit, p)
  loos[[fit]] <- cbind(fit = fit, loo_by_type(q, d))
  message(fit, ": ", nrow(p), " free parameters, edf ", round(sum(p$contraction), 1))
  rm(q); gc()
}
blocks <- do.call(rbind, blocks); loos <- do.call(rbind, loos)
write.csv(blocks, file.path(root, "edf_blocks.csv"), row.names = FALSE)
write.csv(do.call(rbind, params), file.path(root, "edf_parameters.csv"), row.names = FALSE)
write.csv(loos, file.path(root, "edf_loo.csv"), row.names = FALSE)
print(blocks, digits = 3); print(loos, digits = 3)
