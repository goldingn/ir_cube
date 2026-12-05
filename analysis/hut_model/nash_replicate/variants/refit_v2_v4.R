# v2 and v4 (beta-binomial bioassay) still had divergences at adapt_delta 0.99 in fit_variants.R
# (v2: 2, v4: 11). Step 1: the same model at adapt_delta 0.999. Step 2, only if divergences remain:
# the hut residual written non-centred (model_change_noncentred.diff; same model, different
# parameterisation), at adapt_delta 0.8, then 0.95, 0.99 until there are none.
# Data, rho, seed and other settings exactly as fit_variants.R (its setup lines are evaluated here).
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
N <- file.path(HUT_CHECKS, "nash_replicate")   # outputs and third-party inputs (Mosq-Net-Efficacy clone, supplements); code: HUT/nash_replicate
V <- file.path(N, "variants")
fv_ex <- parse(file.path(HUT, "nash_replicate/variants/fit_variants.R"))
stop_at <- which(sapply(fv_ex, function(e) grepl("^variants <-", deparse(e)[1]))) - 1
for (fv_i in seq_len(stop_at)) eval(fv_ex[[fv_i]])
seed <- 20241130
history <- read.csv(text = "variant,stan_file,adapt_delta,divergences,treedepth_hits")

run <- function(id, file, ad) {
  cat(format(Sys.time(), tz = "Australia/Perth", usetz = TRUE), id, file, "adapt_delta", ad, "\n")
  dl <- data_list_MT; dl$rho_b <- rho_b
  fit <- rstan::stan(file = file.path(HUT, "nash_replicate/variants/stan", file), data = dl, warmup = 1000,
                     control = list(adapt_delta = ad, max_treedepth = 20),
                     iter = 2000, chains = 4, seed = seed, refresh = 0)
  nd <- get_num_divergent(fit)
  cat("  divergences", nd, "treedepth hits", get_num_max_treedepth(fit), "\n")
  history[nrow(history) + 1, ] <<- list(id, file, ad, nd, get_num_max_treedepth(fit))
  fit
}
spec <- list(v2 = list(form = "loglogistic", centred = "v2_loglogistic_betabinomial.stan",
                       noncentred = "v2nc_loglogistic_betabinomial_noncentred.stan"),
             v4 = list(form = "logistic", centred = "v4_logistic_betabinomial.stan",
                       noncentred = "v4nc_logistic_betabinomial_noncentred.stan"))
for (id in names(spec)) {
  s <- spec[[id]]
  file <- s$centred; ad <- 0.999
  fit <- run(id, file, ad)
  if (get_num_divergent(fit) > 0) {
    file <- s$noncentred
    for (ad in c(0.8, 0.95, 0.99)) {
      fit <- run(id, file, ad)
      if (get_num_divergent(fit) == 0) break
    }
  }
  v <- data.frame(id = id, form = s$form, bioassay = "betabinomial", file = file)
  saveRDS(list(fit = fit, variant = v, adapt_delta = ad, seed = seed, mt = mt, rho_b = rho_b),
          file.path(V, "fits", paste0(id, ".rds")))
  print(summary(fit, pars = c("a", "b", "sigma", "sigma_b", "sigma_h"))$summary[, c("50%", "2.5%", "97.5%", "n_eff", "Rhat")])
}
write.csv(history, file.path(V, "refit_v2_v4_history.csv"), row.names = FALSE)
cat("done", format(Sys.time(), tz = "Australia/Perth", usetz = TRUE), "\n")
