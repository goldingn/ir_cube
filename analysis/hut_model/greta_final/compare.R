# greta against Stan, per model: the posteriors (each compared parameter element's mean, 2.5% and 97.5% quantiles;
# greta minus Stan over the combined Monte Carlo SE, posterior::mcse_mean and mcse_quantile, from each sampler's
# chains), and efficiency (bulk ESS of the compared elements per second of the whole run, warmup included). Stan:
# stan_reference.R's rerun (the saved fit, chains kept). Plain R.
#   Rscript analysis/hut_model/greta_final/compare.R <fit>=<greta job> ...   (from the repository root)
# Writes outputs/compare_<fit>.csv (per element), outputs/compare_summary.csv and outputs/efficiency.csv (one row
# per fit and sampler; rows of earlier runs for other fits kept).
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
GF <- file.path(HUT_OUT, "greta_final")
pairs <- do.call(rbind, strsplit(commandArgs(TRUE), "="))

# greta's traced names -> Stan's element names
stan_name <- function(x) {
  x <- sub("^m_free\\[(\\d+)\\]$", "m_free[\\1]", x)
  x <- sub("^lr_feed$", "lr_main[1]", x); x <- sub("^lr_enter$", "lr_main[2]", x)
  x <- sub("^lr_east$", "lr_main[3]", x); x <- sub("^lr_funestus$", "lr_main[4]", x)
  x <- sub("^(mu_x|mu_f|sigma_f|sigma_nu|tau_s|delta_E|lam_fed|lam_fed_c|sigma_0f|sigma_eps0f|lam_det|lam_det_c|mu_c0|sigma_c0|sigma_cs|sigma_ct|isp_det|chf_a|chf_b|chf_al1|chf_al2|phi_E)$",
           "\\1[1]", x)
  x
}
# greta array element names "x[i,1]" -> "x[i]"
clean <- function(x) sub(",1\\]$", "]", x)

summ <- function(chains, sampler) {
  # chains: iterations x chains x elements
  do.call(rbind, lapply(dimnames(chains)[[3]], function(e) {
    x <- chains[, , e]
    data.frame(element = e, sampler = sampler, mean = mean(x), sd = sd(x),
               q025 = quantile(x, 0.025, names = FALSE), q975 = quantile(x, 0.975, names = FALSE),
               mcse_mean = posterior::mcse_mean(x), mcse_q025 = posterior::mcse_quantile(x, 0.025),
               mcse_q975 = posterior::mcse_quantile(x, 0.975), ess_bulk = posterior::ess_bulk(x),
               rhat = posterior::rhat(x))
  }))
}

summary_rows <- list(); efficiency_rows <- list()
for (i in seq_len(nrow(pairs))) {
  fit_name <- pairs[i, 1]; job <- pairs[i, 2]
  g <- readRDS(file.path(GF, "jobs", job, "fit.rds"))
  s <- readRDS(file.path(GF, "outputs", paste0("stan_reference_", fit_name, ".rds")))
  # greta: iterations x chains x elements, Stan's names
  gd <- simplify2array(g$draws)                       # iterations x elements x chains
  gd <- aperm(gd, c(1, 3, 2))
  dimnames(gd)[[3]] <- stan_name(clean(dimnames(gd)[[3]]))
  # Stan's m_free elements: m without the reference pyrethroid
  sd_ <- s$draws
  d <- readRDS(file.path(GF, "data", paste0("stan_", fit_name, ".rds")))
  m_cols <- paste0("m[", setdiff(seq_len(d$I), d$ref_i), "]")
  dimnames(sd_)[[3]][match(m_cols, dimnames(sd_)[[3]])] <- paste0("m_free[", seq_along(m_cols), "]")
  common <- intersect(dimnames(gd)[[3]], dimnames(sd_)[[3]])
  common <- common[!grepl("^k\\[", common)]
  a <- summ(gd[, , common, drop = FALSE], "greta")
  b <- summ(sd_[, , common, drop = FALSE], "stan")
  z <- data.frame(fit = fit_name, element = common,
                  stan_mean = b$mean, greta_mean = a$mean, stan_sd = b$sd, greta_sd = a$sd,
                  z_mean = (a$mean - b$mean) / sqrt(a$mcse_mean^2 + b$mcse_mean^2),
                  z_q025 = (a$q025 - b$q025) / sqrt(a$mcse_q025^2 + b$mcse_q025^2),
                  z_q975 = (a$q975 - b$q975) / sqrt(a$mcse_q975^2 + b$mcse_q975^2),
                  stan_ess = b$ess_bulk, greta_ess = a$ess_bulk, stan_rhat = b$rhat, greta_rhat = a$rhat)
  write.csv(z, file.path(GF, "outputs", paste0("compare_", fit_name, ".csv")), row.names = FALSE)
  zs <- unlist(z[, c("z_mean", "z_q025", "z_q975")])
  summary_rows[[i]] <- data.frame(fit = fit_name, greta_job = job, elements = length(common), z_scores = length(zs),
                                  beyond_2 = sum(abs(zs) > 2), beyond_3 = sum(abs(zs) > 3), max_abs_z = max(abs(zs)),
                                  worst = z$element[which.max(apply(abs(z[, c("z_mean", "z_q025", "z_q975")]), 1, max))])
  # efficiency over the elements the data inform: in the mortality-only models (no PBO arms) the PBO elements of
  # the per-type vectors are prior-only
  informed <- if (any(d$type_a == 2 & d$temper_pbo > 0)) TRUE else !common %in% c("beta_f[3]", "gamma_f[2]", "T_half[2]")
  a <- a[informed, ]; b <- b[informed, ]
  greta_seconds <- g$warmup_seconds + g$sampling_seconds
  efficiency_rows[[i]] <- rbind(
    data.frame(fit = fit_name, sampler = paste("greta", job), seconds = greta_seconds, draws = dim(gd)[1] * dim(gd)[2],
               min_ess = min(a$ess_bulk), min_ess_element = a$element[which.min(a$ess_bulk)],
               median_ess = median(a$ess_bulk), min_ess_per_s = min(a$ess_bulk) / greta_seconds,
               median_ess_per_s = median(a$ess_bulk) / greta_seconds, max_rhat = max(a$rhat)),
    data.frame(fit = fit_name, sampler = "stan (4 cores)", seconds = s$wall_seconds,
               draws = dim(sd_)[1] * dim(sd_)[2], min_ess = min(b$ess_bulk),
               min_ess_element = b$element[which.min(b$ess_bulk)], median_ess = median(b$ess_bulk),
               min_ess_per_s = min(b$ess_bulk) / s$wall_seconds, median_ess_per_s = median(b$ess_bulk) / s$wall_seconds,
               max_rhat = max(b$rhat)))
  cat("\n==", fit_name, "against greta", job, "\n")
  print(summary_rows[[i]])
  big <- z[apply(abs(z[, c("z_mean", "z_q025", "z_q975")]), 1, max) > 2, ]
  if (nrow(big)) print(big[, c("element", "stan_mean", "greta_mean", "stan_sd", "greta_sd", "z_mean", "z_q025", "z_q975",
                               "stan_ess", "greta_ess")], digits = 3, row.names = FALSE)
  print(efficiency_rows[[i]], digits = 4, row.names = FALSE)
}
update <- function(rows, file, key) {
  old <- if (file.exists(file)) read.csv(file) else NULL
  if (!is.null(old)) old <- old[!(old$fit %in% rows$fit), , drop = FALSE]
  write.csv(rbind(old, rows), file, row.names = FALSE)
}
update(do.call(rbind, summary_rows), file.path(GF, "outputs", "compare_summary.csv"))
update(do.call(rbind, efficiency_rows), file.path(GF, "outputs", "efficiency.csv"))
