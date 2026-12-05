# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# Arithmetic check of Sherrard-Smith et al. 2022 Nat Commun Supplementary Table 3,
# from their published Supplementary Data 1 sheet "S1.7 PREVALENCE" (no models run).
library(readxl)
f <- "/home/nick/ir_cube_checks/2026-11-30_epi_impact/churcher_check/papers/ss2022nc_supp/41467_2022_30700_MOESM3_ESM.xlsx"
d <- as.data.frame(suppressMessages(read_excel(f, sheet = "S1.7 PREVALENCE")))
d <- d[!is.na(d$prev_obs), ]
cat("rows:", nrow(d), "\n")
print(table(d$PI, d$Intervention))
y <- as.numeric(d$prev_obs)
for (k in 1:6) {
  x <- as.numeric(d[[paste0("prev_pred_", k)]])
  fit <- lm(y ~ 0 + x)
  s <- summary(fit)
  rss <- sum(resid(fit)^2)
  sse_identity <- sum((y - x)^2)
  centred_r2_identity <- 1 - sse_identity / sum((y - mean(y))^2)
  cat(sprintf("option %d: slope %.3f  adjR2(uncentred, lm no intercept) %.4f  RSS %.4f  SSE(y-x) %.4f  centred R2 of y vs x on identity %.3f  cor %.3f\n",
              k, coef(fit), s$adj.r.squared, rss, sse_identity, centred_r2_identity, cor(x, y)))
}
x1 <- as.numeric(d$prev_pred_1); x4 <- as.numeric(d$prev_pred_4)
cat("\nsurveys where |pred option 4 - pred option 1| > 0.01:", sum(abs(x4 - x1) > 0.01), "of", length(x1), "\n")
cat("summary of pred4 - pred1:\n"); print(summary(x4 - x1))
dd <- data.frame(PI = d$PI, arm = d$Intervention, t = d$time_months, obs = y,
                 p1 = round(x1, 3), p4 = round(x4, 3), diff = round(x4 - x1, 3),
                 sq_gain = round((y - x1)^2 - (y - x4)^2, 4))
dd <- dd[order(-abs(dd$diff)), ]
print(dd, row.names = FALSE)
cat("\nshare of the reduction in squared error (identity line) from the 10 largest contributors:\n")
g <- (y - x1)^2 - (y - x4)^2
cat(sum(sort(g, decreasing = TRUE)[1:10]) / sum(g), " total gain", sum(g), "\n")
by_pi <- tapply(g, d$PI, sum); print(round(sort(by_pi, decreasing = TRUE), 4))

## --- Protopopoff detail and leave-one-trial-out ---
pp <- d$PI == "Protopopoff"
cat("\nProtopopoff t=16 share of total squared-error gain:", sum(g[pp & d$time_months == 16]) / sum(g), "\n")
cat("PBO arms (PBO_ITN, PBO_ITN_IRS) share of total gain:", sum(g[d$Intervention %in% c("PBO_ITN", "PBO_ITN_IRS")]) / sum(g), "\n")
for (k in c(1, 4)) {
  x <- as.numeric(d[[paste0("prev_pred_", k)]])
  s <- summary(lm(y[!pp] ~ 0 + x[!pp]))
  cat(sprintf("without Protopopoff, option %d: slope %.3f adjR2 %.4f n %d\n", k, coef(s)[1], s$adj.r.squared, sum(!pp)))
}
cat("\nleave-one-trial-out adjR2 difference (option 4 minus option 1):\n")
for (p in unique(d$PI)) {
  keep <- d$PI != p
  a1 <- summary(lm(y[keep] ~ 0 + x1[keep]))$adj.r.squared
  a4 <- summary(lm(y[keep] ~ 0 + x4[keep]))$adj.r.squared
  cat(sprintf("  drop %-15s  opt1 %.4f  opt4 %.4f  diff %+.4f\n", p, a1, a4, a4 - a1))
}

## --- Efficacy (S1.8), Eqn S1.27 ---
e <- as.data.frame(suppressMessages(read_excel(f, sheet = "S1.8 REL EFFICACY AGNT PREV")))
e <- e[!is.na(e$Obs_mean_eff), ]
cat("\nefficacy rows:", nrow(e), "\n")
ye <- as.numeric(e$Obs_mean_eff)
for (k in 1:6) {
  x <- as.numeric(e[[paste0("Pred_", k, "_eff")]])
  s <- summary(lm(ye ~ 0 + x))
  cat(sprintf("eff option %d: slope %.3f adjR2 %.4f\n", k, coef(s)[1], s$adj.r.squared))
}
e1 <- as.numeric(e$Pred_1_eff); e4 <- as.numeric(e$Pred_4_eff)
ge <- (ye - e1)^2 - (ye - e4)^2
cat("efficacy gain by trial (option 1 minus option 4 squared error):\n")
print(round(sort(tapply(ge, e$PI, sum), decreasing = TRUE), 4))
cat("efficacy total gain", sum(ge), "\n")

## --- more splits ---
cat("\nProtopopoff gain by arm (prevalence):\n"); print(round(tapply(g[pp], d$Intervention[pp], sum), 4))
np <- e$PI != "Protopopoff"
for (k in c(1, 4)) {
  x <- as.numeric(e[[paste0("Pred_", k, "_eff")]])
  s <- summary(lm(ye[np] ~ 0 + x[np]))
  cat(sprintf("efficacy without Protopopoff, option %d: slope %.3f adjR2 %.4f n %d\n", k, coef(s)[1], s$adj.r.squared, sum(np)))
}

## --- centred R2 about the identity line, without Protopopoff ---
for (k in c(1, 4)) {
  x <- as.numeric(d[[paste0("prev_pred_", k)]])
  r2 <- 1 - sum((y[!pp] - x[!pp])^2) / sum((y[!pp] - mean(y[!pp]))^2)
  cat(sprintf("without Protopopoff, option %d: centred R2 about identity %.3f, SSE %.4f\n", k, r2, sum((y[!pp] - x[!pp])^2)))
}
cat("surveys with |pred4 - pred1| > 0.01 outside Protopopoff:", sum(abs(x4 - x1)[!pp] > 0.01), "\n")

## --- size of the option difference vs observed 95% CI half-width ---
lo <- as.numeric(d$prev_obs_min); hi <- as.numeric(d$prev_obs_max)
hw <- (hi - lo) / 2
has_ci <- hw > 0
cat("\nsurveys with a reported CI:", sum(has_ci), "of", nrow(d), "\n")
sel <- has_ci & abs(x4 - x1) > 0.01
print(data.frame(PI = d$PI[sel], arm = d$Intervention[sel], t = d$time_months[sel], obs = round(y[sel], 3),
                 ci_halfwidth = round(hw[sel], 3), pred1 = round(x1[sel], 3), pred4 = round(x4[sel], 3),
                 obs_in_ci_of_pred1 = abs(y[sel] - x1[sel]) <= hw[sel], obs_in_ci_of_pred4 = abs(y[sel] - x4[sel]) <= hw[sel]),
      row.names = FALSE)
