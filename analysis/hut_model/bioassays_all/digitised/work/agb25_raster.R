# Agbevo 2025 Fig. 2, independent raster read from a 300 dpi render of page 6 (1 pt = 300/72 px)
source("digi_lib.R")
I <- load_img("agb25p6-06.png"); s <- 300 / 72
# x-axis ticks: short dark vertical marks just below the axis line (axis at y = 342.762 pt)
ay <- round(342.762 * s); rr <- (ay + 3):(ay + 11)
ct <- colSums(I$L[rr, ] < 150); xc <- which(ct >= 5 & seq_along(ct) > 800 & seq_along(ct) < 2250)
g <- split(xc, cumsum(c(1, diff(xc) > 2)))
tx <- sapply(g, function(x) { cc <- (min(x) - 2):(max(x) + 2); w <- colSums(I$dk[rr, cc]); w <- pmax(w - min(w), 0); sum(cc * w) / sum(w) })
cat("tick columns:", round(tx, 2), "\n")
f <- lm(seq(0, 100, 10) ~ tx); cat("resid:", round(resid(f), 3), "\n")
v_of <- function(x) unname(coef(f)[1] + coef(f)[2] * x)
# bar end = centre of the black outline at the bar's right end, along rows inside the bar (away from the error bar)
bar_end <- function(y0pt, y1pt, xguess_pt) {
  rows <- round(y0pt * s + 3):round(y1pt * s - 3)
  rows <- rows[abs(rows - (y0pt + y1pt) / 2 * s) > 4]              # skip the error-bar line through the middle
  xs <- round(xguess_pt * s) + (-12:12)
  e <- sapply(rows, function(r) { w <- I$dk[r, xs]; w <- pmax(w - median(w), 0); w[w < 0.3 * max(w)] <- 0; sum(xs * w) / sum(w) })
  c(mean = mean(e), sd = sd(e))
}
cove <- bar_end(265.336, 274.707, 286.645); mbe <- bar_end(241.879, 251.250, 252.512)
cove_a <- bar_end(223.082, 232.508, 261.711); mib_p <- bar_end(274.707, 284.133, 275.629)
cat(sprintf("Cove permethrin %.2f (sd %.2f px); M'be alpha-cypermethrin %.2f (sd %.2f px); checks: Cove alpha %.2f, Mibellon permethrin %.2f\n",
            v_of(cove[1]), cove[2], v_of(mbe[1]), mbe[2], v_of(cove_a[1]), v_of(mib_p[1])))
