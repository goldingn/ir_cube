# Task 2a: tables of published vs reproduced, convergence, latent bioassay intervals, and a
# Fig 3A comparison for the Nash 2021 Stan fits run by task2a_fit.R.
suppressMessages({library(rstan); library(posterior); library(png); library(dplyr)})
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
N <- file.path(HUT_CHECKS, "nash_replicate")   # outputs and third-party inputs (Mosq-Net-Efficacy clone, supplements); code: HUT/nash_replicate
fd <- file.path(N, "nash_fits")

# Published: Sherrard-Smith 2022 Nat Commun Supp Table 2 (medians, intervals as printed, level not
# stated) and Nash 2021 Supp Table S8 (means, no intervals). Stan names: logistic b = slope
# (beta1a; Nash beta), a = location (beta2a; Nash alpha); log-logistic b = scale (beta1b; Nash
# beta), a = shape (beta2b; Nash alpha).
pub <- tribble(
  ~hut, ~model, ~parameter, ~ss_median, ~ss_lo, ~ss_hi, ~nash_mean,
  "All", "logistic", "b", 3.57, 3.09, 4.04, 3.57,
  "All", "logistic", "a", 0.70, 0.60, 0.82, 0.70,
  "All", "loglogistic", "b", 0.77, 0.33, 1.84, 0.89,
  "All", "loglogistic", "a", 0.47, 0.40, 0.55, 0.47,
  "West", "logistic", "b", 3.78, 3.16, 4.39, 3.78,
  "West", "logistic", "a", 0.73, 0.62, 0.84, 0.73,
  "West", "loglogistic", "b", 0.69, 0.37, 1.21, 0.72,
  "West", "loglogistic", "a", 0.87, 0.71, 1.06, 0.88,
  "East", "logistic", "b", 3.28, 2.52, 4.05, 3.29,
  "East", "logistic", "a", 0.65, 0.39, 0.94, 0.66,
  "East", "loglogistic", "b", 0.64, 0.12, 3.10, 1.05,
  "East", "loglogistic", "a", 0.35, 0.28, 0.43, 0.36)

rows <- list(); dg <- list(); fits <- list()
for (ds in c("D77", "D80")) for (hut in c("All", "West", "East")) for (m in c("logistic", "loglogistic")) {
  f <- readRDS(file.path(fd, sprintf("%s_%s_%s.rds", ds, hut, m)))
  fits[[paste(ds, hut, m)]] <- f
  d <- as_draws_df(as.array(f$fit, pars = c("a", "b")))
  s <- summarise_draws(d, median, mean, ~quantile(.x, c(0.025, 0.975)))
  names(s) <- c("parameter", "median", "mean", "lo95", "hi95")
  rows[[length(rows) + 1]] <- mutate(s, data = ds, hut = hut, model = m, n_rows = nrow(f$data),
                                     n_sites = length(unique(f$data$Site)))
  a <- summarise_draws(as_draws_array(as.array(f$fit)), rhat, ess_bulk, ess_tail)
  a <- a[a$variable != "lp__", ]
  dg[[length(dg) + 1]] <- data.frame(data = ds, hut = hut, model = m, max_rhat = max(a$rhat, na.rm = TRUE),
                                     min_ess_bulk = min(a$ess_bulk, na.rm = TRUE),
                                     min_ess_tail = min(a$ess_tail, na.rm = TRUE),
                                     divergences = get_num_divergent(f$fit),
                                     treedepth_hits = get_num_max_treedepth(f$fit),
                                     min_bfmi = min(get_bfmi(f$fit)))
}
rep <- bind_rows(rows)
tab <- left_join(pub, rep, by = c("hut", "model", "parameter")) |>
  mutate(label = case_when(model == "logistic" & parameter == "b" ~ "beta1a (slope)",
                           model == "logistic" & parameter == "a" ~ "beta2a (location)",
                           model == "loglogistic" & parameter == "b" ~ "beta1b (scale)",
                           model == "loglogistic" & parameter == "a" ~ "beta2b (shape)")) |>
  select(data, n_rows, n_sites, hut, model, parameter, label, ss_median, ss_lo, ss_hi, nash_mean,
         median, lo95, hi95, mean) |>
  mutate(across(c(median, lo95, hi95, mean), ~round(.x, 2))) |>
  arrange(data, factor(hut, c("All", "West", "East")), model, label)
write.csv(tab, file.path(N, "nash_ss2022_published_vs_reproduced.csv"), row.names = FALSE)
print(as.data.frame(tab), row.names = FALSE)
dg <- bind_rows(dg) |> mutate(across(where(is.double), ~signif(.x, 4)))
write.csv(dg, file.path(N, "nash_convergence.csv"), row.names = FALSE)
print(dg, row.names = FALSE)

# Latent bioassay survival vs exact binomial CI, all-hut fits on D77
lat_tab <- list()
for (m in c("logistic", "loglogistic")) {
  f <- fits[[paste("D77 All", m)]]; mt <- f$data
  tb <- rstan::extract(f$fit, "theta_b")$theta_b
  ci <- t(mapply(function(x, n) binom.test(x, n)$conf.int,
                 mt$Bioassay_N_tested - mt$Bioassay_N_dead, mt$Bioassay_N_tested))
  lat_tab[[m]] <- data.frame(model = m, Trial_code = mt$Trial_code, Site = mt$Site, Hut = mt$Hut,
                             N_tested = mt$Bioassay_N_tested, N_known = mt$Bioassay_N_known,
                             obs_survival = (mt$Bioassay_N_tested - mt$Bioassay_N_dead) / mt$Bioassay_N_tested,
                             binom_lo = ci[, 1], binom_hi = ci[, 2],
                             lat_med = apply(tb, 2, median), lat_lo = apply(tb, 2, quantile, 0.025),
                             lat_hi = apply(tb, 2, quantile, 0.975))
}
lat_tab <- bind_rows(lat_tab) |> mutate(binom_width = binom_hi - binom_lo, latent_width = lat_hi - lat_lo)
write.csv(mutate(lat_tab, across(where(is.double), ~round(.x, 3))),
          file.path(N, "nash_latent_bioassay_intervals.csv"), row.names = FALSE)
print(lat_tab |> group_by(model) |> summarise(median_binom_width = median(binom_width),
                                              median_latent_width = median(latent_width),
                                              frac_latent_wider_2x = mean(latent_width > 2 * binom_width)))

# Figure: published Fig 3A | reproduced curves + latent 95% CrI horizontal bars | same, binomial CI bars
img <- readPNG(file.path(N, "../churcher_check/papers/img/nash_fig3A_hi.png"))
png(file.path(N, "nash_fig3A_comparison.png"), width = 16, height = 5.6, units = "in", res = 150)
par(mfrow = c(1, 3), mar = c(4.5, 4.5, 3.5, 1))
plot.new(); plot.window(c(0, ncol(img)), c(0, nrow(img)), asp = 1)
rasterImage(img, 0, 0, ncol(img), nrow(img))
title(main = "Published: Nash et al. 2021 Fig 3A\n(bars: \"95% confidence interval estimates for each data point\")", cex.main = 0.95)
panel <- function(bars) {
  mt <- fits[["D77 All loglogistic"]]$data
  x_obs <- (mt$Bioassay_N_tested - mt$Bioassay_N_dead) / mt$Bioassay_N_tested
  hut_ci <- t(mapply(function(x, n) binom.test(x, n)$conf.int, mt$N_total - mt$N_dead, mt$N_total))
  y_obs <- (mt$N_total - mt$N_dead) / mt$N_total
  plot(NA, xlim = c(0, 100), ylim = c(0, 100), xlab = "Bioassay survival (%)",
       ylab = "Experimental hut survival (%)", las = 1)
  cols <- c(logistic = "#2CA25F", loglogistic = "#D4B000")
  for (m in c("logistic", "loglogistic")) {
    th <- rstan::extract(fits[[paste("D77 All", m)]]$fit, "theta_h_test")$theta_h_test
    q <- apply(th, 2, quantile, c(0.025, 0.5, 0.975)) * 100
    xx <- seq(0, 100, length = 101)
    polygon(c(xx, rev(xx)), c(q[1, ], rev(q[3, ])), col = adjustcolor(cols[m], 0.25), border = NA)
    lines(xx, q[2, ], col = cols[m], lwd = 2)
  }
  if (bars == "latent") {
    lt <- lat_tab[lat_tab$model == "loglogistic", ]
    segments(lt$lat_lo * 100, y_obs * 100, lt$lat_hi * 100, y_obs * 100, col = "grey50")
  } else {
    lt <- lat_tab[lat_tab$model == "loglogistic", ]
    segments(lt$binom_lo * 100, y_obs * 100, lt$binom_hi * 100, y_obs * 100, col = "grey50")
  }
  segments(x_obs * 100, hut_ci[, 1] * 100, x_obs * 100, hut_ci[, 2] * 100, col = "grey70")
  points(x_obs * 100, y_obs * 100, pch = 19,
         col = adjustcolor(ifelse(mt$Hut == "East", "#E41A1C", "#377EB8"), 0.6))
  legend("bottomright", c("Log logistic", "Logistic"), col = cols[c("loglogistic", "logistic")],
         lwd = 2, bty = "n")
}
panel("latent")
title(main = "Reproduced (77 public rows): horizontal bars = 95% CrI of\nlatent bioassay survival (log-logistic fit); vertical = binomial 95% CI", cex.main = 0.95)
panel("binom")
title(main = "Reproduced (77 public rows): horizontal bars = exact binomial\n95% CI of observed bioassay survival; vertical = binomial 95% CI", cex.main = 0.95)
dev.off()
