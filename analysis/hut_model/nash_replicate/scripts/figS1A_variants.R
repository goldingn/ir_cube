# The variants on Churcher et al. 2024's 51 rows (variants/fits: log-logistic
# or logistic; binomial counts, beta-binomial bioassay at our rho, or
# beta-binomial bioassay and hut counts, the hut at half the bioassay's rho), drawn in the
# style of their Fig S1A: survival axes; the posterior median curve; a band
# like their published one, its edges the pointwise means of the 10 curves
# nearest the 0.5% and 99.5% of hut survival at 0% bioassay survival; the
# pointwise 95% quantiles of the curves dashed; each row's observed bioassay
# and hut survival (orange, sized by hut catch) linked to its fitted (latent)
# values, the posterior means of theta_b and inverse-logit theta_h_logit, both
# without the site effects, drawn as half-SD ellipses of their joint posterior
# (grey; about 12% of a bivariate normal). The log-logistic with binomial
# bioassay is Churcher et al.'s own saved fit (their repository), not our
# rerun.
suppressMessages({library(rstan); library(dplyr)})
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
N <- file.path(HUT_CHECKS, "nash_replicate")   # outputs and third-party inputs (Mosq-Net-Efficacy clone, supplements); code: HUT/nash_replicate
source_lines <- readLines(file.path(HUT, "nash_replicate/scripts/task1_analysis.R"))
run <- file.path(N, "churcher2024_run")
eval(parse(text = source_lines[grep("^mt <- read.csv", source_lines):grep("^mt <- mt %>% filter", source_lines)]))
x <- seq(0, 1, length = 201)   # bioassay survival
survival_curve <- list(
  loglogistic = function(x, a, b) 1 - (1 / (1 + ((1 - x) / b)^(-a))),
  logistic = function(x, a, b) 1 - (1 / (1 + exp(-((1 - x) - a) * b)))
)
bands <- function(fit, form, low = 0.005, high = 0.995, n_set = 10) {
  base <- rstan::extract(fit, c("a", "b"))
  surv <- sapply(seq_along(base$a), function(i) survival_curve[[form]](x, base$a[i], base$b[i]))
  n <- ncol(surv)
  o <- order(surv[1, ])                      # by hut survival at 0% bioassay survival
  around <- function(q) o[round(q * n) + seq_len(n_set) - ceiling(n_set / 2)]
  edge_low <- rowMeans(surv[, around(low), drop = FALSE])
  edge_high <- rowMeans(surv[, around(high), drop = FALSE])
  list(median = apply(surv, 1, median),
       lower = pmin(edge_low, edge_high), upper = pmax(edge_low, edge_high),
       pw_lower = apply(surv, 1, quantile, 0.025),
       pw_upper = apply(surv, 1, quantile, 0.975))
}
draw_panel <- function(fit, form, main) {
  band <- bands(fit, form)
  plot(band$median ~ x, type = "n",
       xlab = "Survival at discriminatory dose bioassay (%)",
       ylab = "Survival in experimental hut trial (%)",
       xaxt = "n", yaxt = "n", ylim = c(0, 1), xlim = c(0, 1))
  axis(1, at = seq(0, 1, by = 0.2), labels = seq(0, 100, by = 20))
  axis(2, las = 2, at = seq(0, 1, by = 0.2), labels = seq(0, 100, by = 20))
  polygon(c(x, rev(x)), c(band$lower, rev(band$upper)),
          col = grDevices::adjustcolor("yellow", alpha.f = 0.4), border = NA)
  lines(band$median ~ x)
  lines(band$pw_lower ~ x, lty = 2)
  lines(band$pw_upper ~ x, lty = 2)
  post <- rstan::extract(fit, c("theta_b", "theta_h_logit"))
  fitted_b <- colMeans(post$theta_b)
  hut_draws <- plogis(post$theta_h_logit)
  fitted_h <- colMeans(hut_draws)
  stopifnot(length(fitted_b) == nrow(mt), length(fitted_h) == nrow(mt))
  observed_b <- (mt$Bioassay_N_tested - mt$Bioassay_N_dead) / mt$Bioassay_N_tested
  observed_h <- (mt$N_total - mt$N_dead) / mt$N_total
  segments(observed_b, observed_h, fitted_b, fitted_h,
           col = grDevices::adjustcolor(grey(0.4), alpha.f = 0.5), lwd = 0.7)
  points(observed_b, observed_h, col = grDevices::adjustcolor("orange", alpha.f = 0.7),
         pch = 19, cex = log(50 * (mt$N_total / max(mt$N_total)) + 1))
  # one-SD ellipse of each row's (bioassay, hut) posterior: centre + the
  # Cholesky factor of the covariance applied to the unit circle
  angle <- seq(0, 2 * pi, length.out = 60)
  circle <- rbind(cos(angle), sin(angle))
  for (i in seq_along(fitted_b)) {
    draws_i <- cbind(post$theta_b[, i], hut_draws[, i])
    ring <- 0.5 * t(chol(cov(draws_i))) %*% circle + c(fitted_b[i], fitted_h[i])
    polygon(ring[1, ], ring[2, ],
            col = grDevices::adjustcolor(grey(0.5), alpha.f = 0.04),
            border = grDevices::adjustcolor(grey(0.3), alpha.f = 0.35), lwd = 0.5)
  }
  title(main = main, cex.main = 1)
  at <- c(1, 101, 181)
  cat(sprintf("%s: band at bioassay survival 0, 50, 90%%: %s; pointwise %s\n", gsub("\n", " ", main),
              paste(sprintf("%.0f-%.0f", 100 * band$lower[at], 100 * band$upper[at]), collapse = "  "),
              paste(sprintf("%.0f-%.0f", 100 * band$pw_lower[at], 100 * band$pw_upper[at]), collapse = "  ")))
}
fits <- lapply(setNames(paste0("v", 2:6), paste0("v", 2:6)),
               function(v) readRDS(file.path(N, "variants/fits", paste0(v, ".rds")))$fit)
png(file.path(N, "variants/fig_variants_figS1A_style.png"), width = 16, height = 11,
    units = "in", res = 150)
par(mfrow = c(2, 3), mar = c(4.5, 4.5, 3.5, 1), oma = c(2.5, 0, 0, 0))
fit_saved <- readRDS(file.path(N, "Mosq-Net-Efficacy/stan model outputs/log_logistic_fit.RDS"))
draw_panel(fit_saved, "loglogistic", "Log-logistic, binomial\n(Churcher et al. 2024's saved fit)")
draw_panel(fits$v2, "loglogistic", "Log-logistic, beta-binomial bioassay")
draw_panel(fits$v5, "loglogistic", "Log-logistic, beta-binomial bioassay\nand hut (hut rho half the bioassay's)")
draw_panel(fits$v3, "logistic", "Logistic, binomial")
draw_panel(fits$v4, "logistic", "Logistic, beta-binomial bioassay")
draw_panel(fits$v6, "logistic", "Logistic, beta-binomial bioassay\nand hut (hut rho half the bioassay's)")
mtext(paste("Band: edges the means of the 10 curves nearest the 0.5% and 99.5% of hut survival at 0% bioassay survival;",
            "dashed: pointwise 95%."), side = 1, outer = TRUE, line = 0.3, cex = 0.8)
mtext("Orange: observed; grey: half-SD ellipses of the fitted (latent) values, without the site effects.",
      side = 1, outer = TRUE, line = 1.3, cex = 0.8)
dev.off()
