# Effective degrees of freedom of Churcher et al.'s (2024) distributed fits of hut against bioassay survival
# (Mosq-Net-Efficacy, "stan model outputs/log_logistic_fit.RDS" and "logistic_fit.rds", 51 rows at 13 sites), by block,
# as R/check_hut_edf.R does for the hut model: the sum over parameters of 1 - var_post / var_prior on an unconstrained
# scale where the parameters are independent a priori.
#   Rscript R/check_churcher_edf.R <folder of the two fits> <output folder>   prints the blocks, writes churcher_edf.csv
# Their model, per row i at site s: latent bioassay survival theta_b ~ U(0, 1), binomial bioassay with logit
# theta_b + r_b[s]; hut logit survival theta_h ~ N(logit curve(theta_b), sigma^2), binomial hut with theta_h + r_h[s];
# r_b ~ N(0, sigma_b^2), r_h ~ N(0, sigma_h^2). Free scale: the row errors (theta_h - logit curve) / sigma and the site
# effects r / sigma standard normal, theta_b logit, SDs and positive curve parameters log.
dir <- commandArgs(TRUE)[1]; out <- commandArgs(TRUE)[2]
set.seed(1)
N <- 1e6
log_half_normal <- var(log(abs(rnorm(N))))
log_half_cauchy <- var(log(abs(rcauchy(N))))
logit_uniform <- var(qlogis(runif(N)))

rows <- function(block, name, x, pv) {
  x <- as.matrix(x)
  data.frame(block = block, parameter = if (ncol(x) == 1) name else sprintf("%s[%d]", name, seq_len(ncol(x))),
             var_post = apply(x, 2, var), var_prior = pv)
}

edf_of <- function(file, form) {
  q <- lapply(rstan::extract(readRDS(file.path(dir, file)), permuted = TRUE), function(x) if (length(dim(x)) == 1) as.vector(x) else x)
  curve <- if (form == "log-logistic") {
    rbind(rows("curve", "log_a", log(q$a), log_half_normal), rows("curve", "log_b", log(q$b), log_half_cauchy))
  } else {
    rbind(rows("curve", "log_a", log(q$a), log_half_cauchy), rows("curve", "c", q$c, 4))
  }
  p <- rbind(curve,
             rows("hut observation", "row_error", (q$theta_h_logit - q$theta_h_bar_logit) / q$sigma, 1),
             rows("hut observation", "log_sigma", log(q$sigma), log_half_normal),
             rows("hut observation", "z_h", q$r_h / q$sigma_h, 1),
             rows("hut observation", "log_sigma_h", log(q$sigma_h), log_half_normal),
             rows("bioassay", "logit_theta_b", qlogis(q$theta_b), logit_uniform),
             rows("bioassay", "z_b", q$r_b / q$sigma_b, 1),
             rows("bioassay", "log_sigma_b", log(q$sigma_b), log_half_normal))
  p$contraction <- 1 - p$var_post / p$var_prior
  cbind(fit = form, aggregate(cbind(parameters = 1, edf = contraction) ~ block, p, sum),
        rows = ncol(q$theta_b))
}

res <- rbind(edf_of("log_logistic_fit.RDS", "log-logistic"), edf_of("logistic_fit.rds", "logistic"))
res$edf_per_row <- res$edf / res$rows
write.csv(res, file.path(out, "churcher_edf.csv"), row.names = FALSE)
print(res, digits = 3)
