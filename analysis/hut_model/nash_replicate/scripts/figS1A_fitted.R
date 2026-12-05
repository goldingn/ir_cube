# Churcher et al. 2024 Fig S1A: the published panel beside the rerun of their
# distributed code and their saved fit, each drawn in their style (yellow band,
# orange points sized by hut catch): their saved fit and our rerun of their
# code, each with the posterior median curve; a band like their published one
# (between whole curves near the extremes of the posterior's level), made
# robust to the choice of single draws: the draws ranked by hut survival at 0%
# bioassay survival, the 10 nearest the 0.5% and the 10 nearest the 99.5% of
# the ranking, and the band's edges the pointwise means of those two sets;
# each row's observed bioassay and hut survival (orange, sized by hut catch)
# linked by a horizontal line to the model's fitted (latent) bioassay survival,
# the posterior mean of theta_b, at the observed hut survival (grey dots);
# and the pointwise 95% quantiles of all the draws' curves as black dashed
# lines. (Their published band is between two chosen draws, near the 0.1% and
# 99.2% of this ranking.)
suppressMessages({library(rstan); library(png); library(dplyr)})
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
N <- file.path(HUT_CHECKS, "nash_replicate")   # outputs and third-party inputs (Mosq-Net-Efficacy clone, supplements); code: HUT/nash_replicate
run <- file.path(N, "churcher2024_run")
fit_rerun <- readRDS(file.path(run, "fit_rerun.rds"))
fit_saved <- readRDS(file.path(N, "Mosq-Net-Efficacy/stan model outputs/log_logistic_fit.RDS"))
source_lines <- readLines(file.path(HUT, "nash_replicate/scripts/task1_analysis.R"))
eval(parse(text = source_lines[grep("^mt <- read.csv", source_lines):grep("^mt <- mt %>% filter", source_lines)]))

x <- seq(0, 1, length = 201)   # bioassay survival
pointwise_band <- function(fit) {
  base <- rstan::extract(fit)
  surv <- sapply(seq_along(base$a), function(i) {
    1 - (1 / (1 + ((1 - x) / base$b[i])^(-base$a[i])))
  })                                                   # points x draws
  list(median = apply(surv, 1, median),
       lower = apply(surv, 1, quantile, 0.025),
       upper = apply(surv, 1, quantile, 0.975))
}
simultaneous_band <- function(fit, level = 0.95) {
  base <- rstan::extract(fit)
  surv <- sapply(seq_along(base$a), function(i) {
    1 - (1 / (1 + ((1 - x) / base$b[i])^(-base$a[i])))
  })
  ls <- qlogis(pmin(pmax(surv, 1e-12), 1 - 1e-12))
  mid <- apply(ls, 1, median)
  s <- apply(ls, 1, sd)
  varies <- s > 1e-8
  dev <- apply(abs((ls[varies, ] - mid[varies]) / s[varies]), 2, max)
  k <- quantile(dev, level)
  list(median = plogis(mid), lower = plogis(mid - k * s), upper = plogis(mid + k * s))
}
ranked_mean_band <- function(fit, low = 0.005, high = 0.995, n_set = 10) {
  base <- rstan::extract(fit)
  surv <- sapply(seq_along(base$a), function(i) {
    1 - (1 / (1 + ((1 - x) / base$b[i])^(-base$a[i])))
  })
  n <- ncol(surv)
  o <- order(surv[1, ])                      # by hut survival at 0% bioassay survival
  around <- function(q) o[round(q * n) + seq_len(n_set) - ceiling(n_set / 2)]
  edge_low <- rowMeans(surv[, around(low), drop = FALSE])
  edge_high <- rowMeans(surv[, around(high), drop = FALSE])
  list(median = apply(surv, 1, median),
       lower = pmin(edge_low, edge_high), upper = pmax(edge_low, edge_high),
       crosses = any(diff(sign(edge_high - edge_low)) != 0),
       pw_lower = apply(surv, 1, quantile, 0.025),
       pw_upper = apply(surv, 1, quantile, 0.975))
}
ranked_set_band <- function(fit, low = c(0.0025, 0.0075), high = c(0.9925, 0.9975)) {
  base <- rstan::extract(fit)
  surv <- sapply(seq_along(base$a), function(i) {
    1 - (1 / (1 + ((1 - x) / base$b[i])^(-base$a[i])))
  })
  n <- ncol(surv)
  rank0 <- rank(surv[1, ], ties.method = "first") / n   # by hut survival at 0% bioassay survival
  set <- (rank0 >= low[1] & rank0 <= low[2]) | (rank0 >= high[1] & rank0 <= high[2])
  list(median = apply(surv, 1, median),
       lower = apply(surv[, set, drop = FALSE], 1, min),
       upper = apply(surv[, set, drop = FALSE], 1, max),
       pw_lower = apply(surv, 1, quantile, 0.025),
       pw_upper = apply(surv, 1, quantile, 0.975),
       n_draws = sum(set))
}
ranked_band <- function(fit, lower_q, upper_q) {
  base <- rstan::extract(fit)
  surv <- sapply(seq_along(base$a), function(i) {
    1 - (1 / (1 + ((1 - x) / base$b[i])^(-base$a[i])))
  })
  o <- order(surv[1, ])                     # by hut survival at 0% bioassay survival
  n <- length(o)
  pick <- o[c(max(1, round(lower_q * n)), round(upper_q * n))]
  edges <- surv[, pick]
  list(median = apply(surv, 1, median),
       lower = pmin(edges[, 1], edges[, 2]), upper = pmax(edges[, 1], edges[, 2]),
       crosses = any(diff(sign(edges[, 2] - edges[, 1])) != 0), draws = pick)
}
draw_panel <- function(band, main, fit = NULL) {
  plot(band$median ~ x, type = "l",
       xlab = "Survival at discriminatory dose bioassay (%)",
       ylab = "Survival in experimental hut trial (%)",
       xaxt = "n", yaxt = "n", ylim = c(0, 1), xlim = c(0, 1))
  axis(1, at = seq(0, 1, by = 0.2), labels = seq(0, 100, by = 20))
  axis(2, las = 2, at = seq(0, 1, by = 0.2), labels = seq(0, 100, by = 20))
  polygon(c(x, rev(x)), c(band$lower, rev(band$upper)),
          col = grDevices::adjustcolor("yellow", alpha.f = 0.4), border = NA)
  lines(band$median ~ x)
  if (!is.null(band$pw_lower)) {
    lines(band$pw_lower ~ x, lty = 2)
    lines(band$pw_upper ~ x, lty = 2)
  }
  if (!is.null(fit)) {
    post <- rstan::extract(fit, "theta_b")
    stopifnot(ncol(post$theta_b) == nrow(mt))
    fitted_b <- colMeans(post$theta_b)
    observed_h <- (mt$N_total - mt$N_dead) / mt$N_total
    segments((mt$Bioassay_N_tested - mt$Bioassay_N_dead) / mt$Bioassay_N_tested,
             observed_h, fitted_b, observed_h,
             col = grDevices::adjustcolor(grey(0.4), alpha.f = 0.5), lwd = 0.7)
  }
  points((mt$Bioassay_N_tested - mt$Bioassay_N_dead) / mt$Bioassay_N_tested,
         (mt$N_total - mt$N_dead) / mt$N_total,
         col = grDevices::adjustcolor("orange", alpha.f = 0.7), pch = 19,
         cex = log(50 * (mt$N_total / max(mt$N_total)) + 1))
  if (!is.null(fit)) {
    points(fitted_b, observed_h, pch = 19, cex = 0.6,
           col = grDevices::adjustcolor(grey(0.3), alpha.f = 0.6))
  }
  title(main = main, cex.main = 0.95)
  at <- c(1, 101, 181)
  cat(sprintf("%s: hut survival at bioassay survival 0, 50, 90%%: %s\n", gsub("\n", " ", main),
              paste(sprintf("%.0f-%.0f", 100 * band$lower[at], 100 * band$upper[at]), collapse = "  ")))
}
img <- readPNG(file.path(N, "../churcher_check/papers/img/ch24_p6img-000.png"))
imgA <- img[, 1:450, ]
png(file.path(N, "churcher2024_figS1A_fitted.png"), width = 11, height = 5.8,
    units = "in", res = 150)
par(mfrow = c(1, 2), mar = c(4.5, 4.5, 6.5, 1))
b_saved <- ranked_mean_band(fit_saved)
b_rerun <- ranked_mean_band(fit_rerun)
main <- "\nband: mean of 10 curves at 0.5% and 99.5%\nof hut survival at 0% bioassay survival\ndashed: pointwise 95%; grey: fitted bioassay"
draw_panel(b_saved, paste0("Their saved fit", main), fit_saved)
draw_panel(b_rerun, paste0("Our rerun of their code", main), fit_rerun)
dev.off()
