# Shared raster digitising helpers. Rows grow downwards. dk = darkness (255 - mean RGB).
suppressMessages(library(png))
load_img <- function(f) {
  img <- readPNG(f); if (dim(img)[3] == 4) img <- img[, , 1:3]
  R <- round(img[,,1]*255); G <- round(img[,,2]*255); B <- round(img[,,3]*255)
  list(img = img, R = R, G = G, B = B, L = (R + G + B) / 3, dk = 255 - (R + G + B) / 3)
}
col_mask <- function(I, rgb, tol = 6) abs(I$R - rgb[1]) < tol & abs(I$G - rgb[2]) < tol & abs(I$B - rgb[3]) < tol
# weighted centroid of darkness over rows rr and columns cc, background-subtracted
centroid_rows <- function(I, rr, cc) { w <- rowSums(I$dk[rr, cc, drop = FALSE]); w <- pmax(w - min(w), 0); sum(rr * w) / sum(w) }
# top border of a vertical bar: per column, the dark run just above the first fill row below `from`
bar_top <- function(I, fill, cols, from = 1, to = nrow(fill)) {
  tops <- sapply(cols, function(cl) {
    f <- which(fill[from:to, cl]) + from - 1; tf <- min(f)
    rr <- (tf - 6):(tf - 1); bg <- min(I$dk[(tf - 12):(tf - 7), cl])
    w <- pmax(I$dk[rr, cl] - bg, 0); sum(rr * w) / sum(w)
  })
  c(mean = mean(tops), sd = sd(tops), n = length(tops))
}
# error bar through column cm: the dark vertical run containing row r0; cap centroids at both ends
error_bar <- function(I, cm, r0, thr = 128, side = 8) {
  # darkest column within +-2 of cm
  cm <- cm + which.max(colSums(I$dk[(r0 - 3):(r0 + 3), (cm - 2):(cm + 2), drop = FALSE])) - 3
  dcol <- I$L[, cm] < thr | I$L[, cm - 1] < thr | I$L[, cm + 1] < thr
  up <- r0; while (up > 1 && dcol[up - 1]) up <- up - 1
  lo <- r0; while (lo < length(dcol) && dcol[lo + 1]) lo <- lo + 1
  capc <- function(r) { rr <- (r - 3):(r + 3); cc <- c((cm - side):(cm - 3), (cm + 3):(cm + side)); centroid_rows(I, rr, cc) }
  c(col = cm, run_top = up, run_bottom = lo, cap_top = capc(up), cap_bottom = capc(lo))
}
