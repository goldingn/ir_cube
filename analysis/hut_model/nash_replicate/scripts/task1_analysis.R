# Task 1: compare the rerun of Mosq-Net-Efficacy "R code/Part 1 log logistic fit.R" with the
# published Churcher et al. 2024 estimates and with the fit object distributed in the repo
# ("stan model outputs/log_logistic_fit.RDS", saved 8 May 2022), and redraw Fig S1A with the
# repo's own plotting lines (script lines 50-77) for both fits.
suppressMessages({library(rstan); library(posterior); library(png); library(dplyr)})
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
N <- file.path(HUT_CHECKS, "nash_replicate")   # outputs and third-party inputs (Mosq-Net-Efficacy clone, supplements); code: HUT/nash_replicate
run <- file.path(N, "churcher2024_run")
fit_rerun <- readRDS(file.path(run, "fit_rerun.rds"))
fit_saved <- readRDS(file.path(N, "Mosq-Net-Efficacy/stan model outputs/log_logistic_fit.RDS"))

summ <- function(fit, label) {
  d <- as_draws_df(as.array(fit, pars = c("a", "b", "sigma", "sigma_b", "sigma_h")))
  s <- summarise_draws(d, median,
                       ~quantile(.x, c(0.025, 0.975, 0.05, 0.95)), rhat, ess_bulk, ess_tail)
  names(s) <- c("parameter", "median", "lower95", "upper95", "lower90", "upper90",
                "rhat", "ess_bulk", "ess_tail")
  s$source <- label
  s
}
pub <- tibble(parameter = c("a", "b"), median = c(0.27, 0.86), lower95 = c(0.15, 0.33),
              upper95 = c(0.40, 2.33), source = "published (Churcher 2024 appendix 1 / Table S2)")
tab <- bind_rows(pub, summ(fit_rerun, "rerun of distributed code (this check)"),
                 summ(fit_saved, "fit object distributed in repo (8 May 2022)")) |>
  mutate(name = recode(parameter, a = "shape (a; alpha2^2)", b = "scale (b; alpha1^2)",
                       sigma = "sigma (residual SD, logit hut survival)",
                       sigma_b = "sigma_b (site SD, logit bioassay survival)",
                       sigma_h = "sigma_h (site SD, logit hut survival)")) |>
  select(source, parameter, name, everything()) |>
  mutate(across(where(is.numeric), ~signif(.x, 3)))
write.csv(tab, file.path(N, "churcher2024_shape_scale.csv"), row.names = FALSE)
print(as.data.frame(tab))

diag_fit <- function(fit, label) {
  s <- summarise_draws(as_draws_array(as.array(fit)), rhat, ess_bulk, ess_tail)
  s <- s[s$variable != "lp__", ]
  data.frame(source = label, n_draws = nrow(as.matrix(fit)),
             n_quantities = nrow(s), max_rhat = max(s$rhat, na.rm = TRUE),
             min_ess_bulk = min(s$ess_bulk, na.rm = TRUE), min_ess_tail = min(s$ess_tail, na.rm = TRUE),
             divergences = get_num_divergent(fit), max_treedepth_hits = get_num_max_treedepth(fit),
             min_bfmi = min(get_bfmi(fit)),
             seed = fit@stan_args[[1]]$seed)
}
dg <- rbind(diag_fit(fit_rerun, "rerun"), diag_fit(fit_saved, "distributed fit object"))
write.csv(dg, file.path(N, "churcher2024_convergence.csv"), row.names = FALSE)
print(dg)

# Data as the script builds it
mt <- read.csv(file.path(run, "data/mortality_data_from_Nash2021.csv"))
mt <- subset(mt, mt$Hut != "Ifakara")
selectiona <- c("Olyset Net", "Interceptor", "PermaNet 2.0", "PermaNet", "MiraNet", "DuraNet",
                "Duranet", "Yahe", "MAGNet", "DawaPlus 2.0", "Yorkool", "Panda Net 2.0",
                "PandaNet 2.0", "Royal Sentry")
mt <- mt %>% filter(Net %in% selectiona)
cat("rows", nrow(mt), "sites", length(unique(mt$Site)), "; saved fit theta_b dim",
    fit_saved@par_dims$theta_b, "r_b dim", fit_saved@par_dims$r_b, "\n")

# Latent bioassay survival: posterior 95% interval width of theta_b (the latent "true" value)
# versus the exact binomial 95% CI width of the observed proportion surviving.
lat <- function(fit) {
  tb <- rstan::extract(fit, "theta_b")$theta_b
  data.frame(lat_med = apply(tb, 2, median), lat_lo = apply(tb, 2, quantile, 0.025),
             lat_hi = apply(tb, 2, quantile, 0.975))
}
L <- lat(fit_rerun)
obs <- (mt$Bioassay_N_tested - mt$Bioassay_N_dead) / mt$Bioassay_N_tested
ci <- t(mapply(function(x, n) binom.test(x, n)$conf.int, mt$Bioassay_N_tested - mt$Bioassay_N_dead,
               mt$Bioassay_N_tested))
latent_tab <- data.frame(Trial_code = mt$Trial_code, Site = mt$Site, Net = mt$Net,
                         N_tested = mt$Bioassay_N_tested, obs_survival = obs,
                         binom_lo = ci[, 1], binom_hi = ci[, 2], L)
latent_tab$binom_width <- latent_tab$binom_hi - latent_tab$binom_lo
latent_tab$latent_width <- latent_tab$lat_hi - latent_tab$lat_lo
write.csv(mutate(latent_tab, across(where(is.double), ~round(.x, 3))),
          file.path(N, "churcher2024_latent_bioassay_intervals.csv"), row.names = FALSE)
cat("Churcher 2024 rerun: median width latent 95% CrI =", median(latent_tab$latent_width),
    "; median width exact binomial 95% CI =", median(latent_tab$binom_width), "\n")

# Figure: published panel, rerun, distributed fit, each drawn with the script's own lines 50-77
lines_plot <- readLines(file.path(run, "R code/Part 1 log logistic fit.R"))[50:77]
draw_repo <- function(fit, main) {
  env <- new.env()
  env$base <- rstan::extract(fit)   # same call as the script (permuted draws)
  env$mt <- mt
  eval(parse(text = lines_plot), envir = env)
  title(main = main, cex.main = 0.95)
}
img <- readPNG(file.path(N, "../churcher_check/papers/img/ch24_p6img-000.png"))
imgA <- img[, 1:450, ]
png(file.path(N, "churcher2024_figS1A_comparison.png"), width = 15, height = 5.2, units = "in", res = 150)
par(mfrow = c(1, 3), mar = c(4.5, 4.5, 3, 1))
plot.new(); plot.window(c(0, 450), c(0, nrow(imgA)), asp = 1)
rasterImage(imgA, 0, 0, 450, nrow(imgA))
title(main = "Published: Churcher et al. 2024 appendix 1, Fig S1A", cex.main = 0.95)
draw_repo(fit_rerun, sprintf("Rerun of distributed code (seed %d)\nshape %.2f, scale %.2f (medians)",
                             fit_rerun@stan_args[[1]]$seed, median(rstan::extract(fit_rerun)$a),
                             median(rstan::extract(fit_rerun)$b)))
draw_repo(fit_saved, sprintf("Fit object distributed in repo (saved 8 May 2022)\nshape %.2f, scale %.2f (medians)",
                             median(rstan::extract(fit_saved)$a), median(rstan::extract(fit_saved)$b)))
dev.off()
