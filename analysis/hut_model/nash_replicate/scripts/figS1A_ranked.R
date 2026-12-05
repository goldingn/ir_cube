# Churcher et al. 2024 Fig S1A: the published panel beside the rerun of their
# distributed code and their saved fit, each drawn in their style (yellow band,
# orange points sized by hut catch), their saved fit with: the posterior median
# curve and a pointwise 95% band; and bands between two whole draws' curves,
# the draws ranked by hut survival at 0% bioassay survival, taken at the 2.5%
# and 97.5% of that ranking, and at the 0.5% and 99.5% (their published band
# is between two chosen draws, near the 0.1% and 99.2% of this ranking).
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
draw_panel <- function(band, main) {
  plot(band$median ~ x, type = "l",
       xlab = "Survival at discriminatory dose bioassay (%)",
       ylab = "Survival in experimental hut trial (%)",
       xaxt = "n", yaxt = "n", ylim = c(0, 1), xlim = c(0, 1))
  axis(1, at = seq(0, 1, by = 0.2), labels = seq(0, 100, by = 20))
  axis(2, las = 2, at = seq(0, 1, by = 0.2), labels = seq(0, 100, by = 20))
  polygon(c(x, rev(x)), c(band$lower, rev(band$upper)),
          col = grDevices::adjustcolor("yellow", alpha.f = 0.4), border = NA)
  lines(band$median ~ x)
  points((mt$Bioassay_N_tested - mt$Bioassay_N_dead) / mt$Bioassay_N_tested,
         (mt$N_total - mt$N_dead) / mt$N_total,
         col = grDevices::adjustcolor("orange", alpha.f = 0.7), pch = 19,
         cex = log(50 * (mt$N_total / max(mt$N_total)) + 1))
  title(main = main, cex.main = 0.95)
  at <- c(1, 101, 181)
  cat(sprintf("%s: hut survival at bioassay survival 0, 50, 90%%: %s\n", gsub("\n", " ", main),
              paste(sprintf("%.0f-%.0f", 100 * band$lower[at], 100 * band$upper[at]), collapse = "  ")))
}
img <- readPNG(file.path(N, "../churcher_check/papers/img/ch24_p6img-000.png"))
imgA <- img[, 1:450, ]
png(file.path(N, "churcher2024_figS1A_ranked.png"), width = 20, height = 5.2,
    units = "in", res = 150)
par(mfrow = c(1, 4), mar = c(4.5, 4.5, 3.5, 1))
plot.new(); plot.window(c(0, 450), c(0, nrow(imgA)), asp = 1)
rasterImage(imgA, 0, 0, 450, nrow(imgA))
title(main = "Published: Churcher et al. 2024 appendix 1, Fig S1A", cex.main = 0.95)
draw_panel(pointwise_band(fit_saved), "Their saved fit\npointwise 95% band")
b1 <- ranked_band(fit_saved, 0.025, 0.975)
draw_panel(b1, "Their saved fit: draws at 2.5% and 97.5%\nof hut survival at 0% bioassay survival")
b2 <- ranked_band(fit_saved, 0.005, 0.995)
draw_panel(b2, "Their saved fit: draws at 0.5% and 99.5%\nof hut survival at 0% bioassay survival")
dev.off()
cat("edges cross: 2.5/97.5", b1$crosses, " 0.5/99.5", b2$crosses, "\n")
cat("their draws 2625, 3995 for reference\n")
