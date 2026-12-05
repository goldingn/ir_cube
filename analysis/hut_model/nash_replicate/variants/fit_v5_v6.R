# v5 and v6: v2 and v4 (beta-binomial bioassay at our rho, hut residual
# non-centred) with the hut counts also beta-binomial, at a fixed intra-class
# correlation rho_h, half the row's bioassay rho (model_change_v5_vs_v2.diff). Data, bioassay rho,
# seed and settings as fit_variants.R / refit_v2_v4.R; adapt_delta 0.95, then
# 0.99 if there are divergences.
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
N <- file.path(HUT_CHECKS, "nash_replicate")   # outputs and third-party inputs (Mosq-Net-Efficacy clone, supplements); code: HUT/nash_replicate
V <- file.path(N, "variants")
fv_ex <- parse(file.path(HUT, "nash_replicate/variants/fit_variants.R"))
stop_at <- which(sapply(fv_ex, function(e) grepl("^variants <-", deparse(e)[1]))) - 1
for (fv_i in seq_len(stop_at)) eval(fv_ex[[fv_i]])
seed <- 20241130
rho_h <- rho_b / 2
spec <- list(v5 = list(form = "loglogistic", file = "v5_loglogistic_betabinomial_both.stan"),
             v6 = list(form = "logistic", file = "v6_logistic_betabinomial_both.stan"))
for (id in names(spec)) {
  s <- spec[[id]]
  for (ad in c(0.95, 0.99)) {
    cat(format(Sys.time(), tz = "Australia/Perth", usetz = TRUE), id, "adapt_delta", ad, "\n")
    dl <- data_list_MT; dl$rho_b <- rho_b; dl$rho_h <- rho_h
    fit <- rstan::stan(file = file.path(HUT, "nash_replicate/variants/stan", s$file), data = dl, warmup = 1000,
                       control = list(adapt_delta = ad, max_treedepth = 20),
                       iter = 2000, chains = 4, seed = seed, refresh = 0)
    cat("  divergences", get_num_divergent(fit), "treedepth hits", get_num_max_treedepth(fit), "\n")
    if (get_num_divergent(fit) == 0) break
  }
  v <- data.frame(id = id, form = s$form, bioassay = "betabinomial", hut = "betabinomial", file = s$file)
  saveRDS(list(fit = fit, variant = v, adapt_delta = ad, seed = seed, mt = mt, rho_b = rho_b, rho_h = rho_h),
          file.path(V, "fits", paste0(id, ".rds")))
  print(summary(fit, pars = c("a", "b", "sigma", "sigma_b", "sigma_h"))$summary[, c("50%", "2.5%", "97.5%", "n_eff", "Rhat")])
}
cat("done", format(Sys.time(), tz = "Australia/Perth", usetz = TRUE), "\n")
