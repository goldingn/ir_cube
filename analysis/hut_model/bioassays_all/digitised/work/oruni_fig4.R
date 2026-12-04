# Oruni 2024 Fig. 4 (top row: 1x, 5x, 10x lines): read the 1x (red) points at the five time points.
# Read 1: centre of the red marker by mean-shift of red-pixel weights in a disc (radius 2.2 px) around the point.
# Read 2: midpoint of the error-bar caps (bars are symmetric: mean +- a multiple of the SEM).
source("digi_lib.R")
I <- suppressWarnings(load_img("oruni2024_Fig4_full.png"))
# y axis: tick centroids on the alpha-cypermethrin panel (col 672), checked against the other panels' ticks
yt <- c(`100` = 65.71, `75` = 166.10, `50` = 265.77, `25` = 366.16, `0` = 466.01)
fit <- lm(as.numeric(names(yt)) ~ yt); cat("y fit resid:", round(resid(fit), 3), " pp/px:", round(coef(fit)[2], 4), "\n")
v_of <- function(r) unname(coef(fit)[1] + coef(fit)[2] * r)
row_of <- function(v) (v - coef(fit)[1]) / coef(fit)[2]
xt <- list(permethrin = c(94.15, 176.13, 258.09, 340.02, 422.02), `alpha-cypermethrin` = c(723.23, 809.00, 894.77, 980.68, 1066.50),
           deltamethrin = c(1433.44, 1517.51, 1601.59, 1685.60, 1769.61))
tp <- c("Oct 2021", "Mar 2022", "Nov 2022", "May 2023", "Nov 2023")
red <- matrix(pmax(0, pmin(1, (I$R - pmax(I$G, I$B) - 150) / 60)), nrow = nrow(I$R))   # 1 = pure red (R - max(G,B) >= 210); 0 = orange (255,165,0), black, grey
res <- NULL
for (ins in names(xt)) for (k in 1:5) {
  xp <- xt[[ins]][k]
  # initial guess: red pixels in columns xp +- 1 between 0% and 45%
  rr <- round(row_of(45)):round(row_of(-3)); cc <- round(xp) + (-1:1)
  w <- rowSums(red[rr, cc, drop = FALSE]); if (sum(w) == 0) { res <- rbind(res, data.frame(insecticide = ins, time = tp[k], x = xp, marker_row = NA)); next }
  y0 <- sum(rr * w) / sum(w); x0 <- xp
  for (it in 1:30) {                                                # mean-shift in a disc of radius 2.2 px
    R0 <- 2.2; ys <- floor(y0 - 3):ceiling(y0 + 3); xs <- floor(x0 - 3):ceiling(x0 + 3)
    G <- expand.grid(y = ys, x = xs); G <- G[(G$y - y0)^2 + (G$x - x0)^2 <= R0^2, ]
    ww <- red[cbind(G$y, G$x)]; if (sum(ww) == 0) { cat("no red near", ins, k, round(y0,1), round(x0,1), "\n"); break }; y1 <- sum(G$y * ww) / sum(ww); x1 <- sum(G$x * ww) / sum(ww)
    if (abs(y1 - y0) < 1e-4 && abs(x1 - x0) < 1e-4) break; y0 <- y1; x0 <- x1
  }
  # error bar at column xp: dark (grey/black) vertical run through or near the marker; caps = horizontal dark runs
  cm <- round(xp); dark <- I$L < 140 & red < 0.2
  side <- c(cm - 3, cm - 2, cm + 2, cm + 3)                       # caps are 7 px wide, centred on the error-bar line
  caprows <- which(rowSums(dark[, side]) >= 3)
  caprows <- caprows[caprows > row_of(100) + 2 & caprows < 482]     # 482: above the panel's bottom border (row 485)
  grp <- split(caprows, cumsum(c(1, diff(caprows) > 1)))
  capc <- sapply(grp, function(g) centroid_rows(I, (min(g) - 2):(max(g) + 2), side))
  # the two caps that bracket the marker most tightly (other series' caps lie elsewhere on the same column)
  above <- capc[capc < y0 - 0.5]; below <- capc[capc > y0 + 0.5]
  hi <- if (length(above)) max(above) else NA; lo <- if (length(below)) min(below) else NA
  # accept the pair only if the vertical line joins them
  if (!is.na(hi) && !is.na(lo)) { seg <- round(hi):round(lo); if (mean(rowSums(dark[seg, (cm - 1):(cm + 1)] | red[seg, (cm - 1):(cm + 1)] > 0.3) > 0) < 0.9) { hi <- NA; lo <- NA } }
  res <- rbind(res, data.frame(insecticide = ins, time = tp[k], x = xp, marker_x = x0, marker_row = y0, value_marker = v_of(y0),
                               cap_hi = v_of(hi), cap_lo = v_of(lo), value_capmid = v_of((hi + lo) / 2)))
}
num <- sapply(res, is.numeric); res[num] <- lapply(res[num], round, 2)
print(res, row.names = FALSE)
saveRDS(list(fit = coef(fit), res = res), "oruni_fig4.rds")
# Read 3: the polyline. Fit a straight line to the red line's centroid row in each column between consecutive
# points (5 px clear of each marker), evaluate it at both end points; average the estimates for each point.
seg_est <- NULL
for (ins in names(xt)) {
  x <- xt[[ins]]
  for (k in 1:4) {
    cols <- ceiling(x[k] + 5):floor(x[k + 1] - 5)
    yy <- sapply(cols, function(c0) {
      guess <- res$marker_row[res$insecticide == ins][k] + (res$marker_row[res$insecticide == ins][k + 1] - res$marker_row[res$insecticide == ins][k]) * (c0 - x[k]) / (x[k + 1] - x[k])
      rr <- round(guess - 8):round(guess + 8); w <- red[rr, c0]; if (sum(w) == 0) NA else sum(rr * w) / sum(w) })
    ok <- !is.na(yy); f <- lm(yy[ok] ~ cols[ok])
    seg_est <- rbind(seg_est, data.frame(insecticide = ins, k = c(k, k + 1), est = v_of(coef(f)[1] + coef(f)[2] * x[c(k, k + 1)]),
                                         resid_sd = sd(resid(f))))
  }
}
agg <- aggregate(est ~ insecticide + k, seg_est, mean)
res$k <- rep(1:5, 3)
res <- merge(res, setNames(agg, c("insecticide", "k", "value_polyline")), by = c("insecticide", "k"), sort = FALSE)
res$value_polyline <- round(res$value_polyline, 2)
cat("\nsegment fit residual SD (px):", round(range(seg_est$resid_sd), 3), "\n")
print(res[order(res$insecticide, res$k), c("insecticide", "time", "value_marker", "value_polyline", "value_capmid", "cap_lo", "cap_hi")], row.names = FALSE)
cat("\nmeans over the five points (printed Results averages: permethrin 10.8, alpha-cypermethrin 6.6, deltamethrin 8.2):\n")
print(aggregate(cbind(value_marker, value_polyline) ~ insecticide, res, mean))
saveRDS(list(fit = coef(fit), res = res), "oruni_fig4.rds")
