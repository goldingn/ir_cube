# Churcher et al. 2024 Fig S1A: the published panel beside the rerun of their
# distributed code and their saved fit, each drawn in their style (yellow band,
# orange points sized by hut catch) but with the posterior median curve and a
# simultaneous 95% band in place of the band between two chosen draws. The
# band: on the logit scale, each draw's largest distance from the pointwise
# median curve in pointwise SDs; median +- the 95th percentile of those
# distances x SD, so 95% of the draws' curves lie wholly inside it.
suppressMessages({library(rstan); library(png); library(dplyr)})
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
N <- file.path(HUT_CHECKS, "nash_replicate")   # outputs and third-party inputs (Mosq-Net-Efficacy clone, supplements); code: HUT/nash_replicate
run <- file.path(N, "churcher2024_run")
fit_rerun <- readRDS(file.path(run, "fit_rerun.rds"))
fit_saved <- readRDS(file.path(N, "Mosq-Net-Efficacy/stan model outputs/log_logistic_fit.RDS"))
source_lines <- readLines(file.path(HUT, "nash_replicate/scripts/task1_analysis.R"))
eval(parse(text = source_lines[grep("^mt <- read.csv", source_lines):grep("^mt <- mt %>% filter", source_lines)]))

x <- seq(0, 1, length = 201)   # bioassay survival
simultaneous_band <- function(fit, level = 0.95) {
  base <- rstan::extract(fit)
  surv <- sapply(seq_along(base$a), function(i) {
    1 - (1 / (1 + ((1 - x) / base$b[i])^(-base$a[i])))
  })                                                   # points x draws
  ls <- qlogis(pmin(pmax(surv, 1e-12), 1 - 1e-12))
  mid <- apply(ls, 1, median)
  s <- apply(ls, 1, sd)
  varies <- s > 1e-8
  dev <- apply(abs((ls[varies, ] - mid[varies]) / s[varies]), 2, max)
  k <- quantile(dev, level)
  list(median = plogis(mid), lower = plogis(mid - k * s), upper = plogis(mid + k * s),
       multiplier = k)
}
draw_panel <- function(fit, main) {
  band <- simultaneous_band(fit)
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
  title(main = sprintf("%s\nmedian curve, simultaneous 95%% band (multiplier %.2f)",
                       main, band$multiplier), cex.main = 0.95)
}
img <- readPNG(file.path(N, "../churcher_check/papers/img/ch24_p6img-000.png"))
imgA <- img[, 1:450, ]
png(file.path(N, "churcher2024_figS1A_simultaneous.png"), width = 15, height = 5.2,
    units = "in", res = 150)
par(mfrow = c(1, 3), mar = c(4.5, 4.5, 3.5, 1))
plot.new(); plot.window(c(0, 450), c(0, nrow(imgA)), asp = 1)
rasterImage(imgA, 0, 0, 450, nrow(imgA))
title(main = "Published: Churcher et al. 2024 appendix 1, Fig S1A", cex.main = 0.95)
draw_panel(fit_rerun, "Rerun of their distributed code")
draw_panel(fit_saved, "Their saved fit (repo, 8 May 2022)")
dev.off()
