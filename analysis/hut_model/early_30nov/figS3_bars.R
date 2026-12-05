# Sample sizes of both arms of each dual-AI trial from the 95% bars of their
# Fig. S3B (Jeffreys intervals, Beta(0.5 + d, 0.5 + n - d), eq. S4): trace
# each bar (colour 69,139,116; axes: x 0-100% at px 1064.5-1629.5, y 0-100%
# at rows 715.5-107.5), then solve for n given the trial's mortality
suppressMessages({library(png); library(tidyverse)})
D <- Sys.getenv("D")
img <- readPNG(file.path(D, "figS3-000.png"))
bar <- abs(img[, , 1] * 255 - 69) < 6 & abs(img[, , 2] * 255 - 139) < 6 &
  abs(img[, , 3] * 255 - 116) < 6
col_of <- function(x) 1064.5 + 565 * x
row_of <- function(y) 715.5 - 608 * y
x_of <- function(col) (col - 1064.5) / 565
y_of <- function(row) (715.5 - row) / 608
# the extent of the bar run through `at` along `line` (logical), bridging
# gaps of up to `gap` pixels where other lines cross
run_extent <- function(line, at, gap = 4) {
  if (!any(line[max(1, at - 1):min(length(line), at + 1)])) return(c(NA, NA))
  lo <- at; misses <- 0
  while (lo > 1 && misses <= gap) { lo <- lo - 1; misses <- if (line[lo]) 0 else misses + 1 }
  hi <- at; misses <- 0
  while (hi < length(line) && misses <= gap) { hi <- hi + 1; misses <- if (line[hi]) 0 else misses + 1 }
  c(lo + gap + 1, hi - gap - 1)
}
# the horizontal bar nearest the expected row, and the vertical bar nearest
# the expected column, each through the point
trace <- function(x, y) {
  c0 <- round(col_of(x)); r0 <- round(row_of(y))
  # horizontal: the nearest row (within 10) whose run through the point is
  # longer than a crossing vertical bar (6 px)
  h <- map(-10:10, function(dr) {
    e <- run_extent(bar[r0 + dr, ], c0); c(dr, e, diff(e))
  })
  h <- do.call(rbind, h)
  h <- h[!is.na(h[, 2]) & h[, 4] > 6, , drop = FALSE]
  v <- map(-4:4, function(dc) {
    e <- run_extent(bar[, c0 + dc], r0); c(dc, e, diff(e))
  })
  v <- do.call(rbind, v); v <- v[!is.na(v[, 2]), , drop = FALSE]
  hb <- if (nrow(h)) h[which.min(abs(h[, 1])), ] else rep(NA, 4)
  vb <- if (nrow(v)) v[which.min(abs(v[, 1])), ] else rep(NA, 4)
  tibble(x_lo = x_of(hb[2] - 0.5), x_hi = x_of(hb[3] + 0.5),
         y_lo = y_of(vb[3] + 0.5), y_hi = y_of(vb[2] - 0.5),
         h_row_offset = hb[1], v_col_offset = vb[1])
}
# n such that the Jeffreys 95% interval of proportion p matches (lo, hi)
n_from_interval <- function(p, lo, hi) {
  if (is.na(lo) || is.na(hi)) return(NA_real_)
  loss <- function(log_n) {
    n <- exp(log_n)
    q <- qbeta(c(0.025, 0.975), 0.5 + p * n, 0.5 + (1 - p) * n)
    sum((q - c(lo, hi))^2)
  }
  exp(optimize(loss, log(c(2, 5000)))$minimum)
}
# the trial at x = 0.5: both figures show n about 8 at y 0.625 (5/8), not
# the public Oxborough et al. counts (61/106), so the fitted row is that one
data <- read_csv(file.path(D, "churcher2024_dual_ai_data.csv"), show_col_types = FALSE) %>%
  mutate(n = if_else(row == 19, 8, n), d = if_else(row == 19, 5, d),
         y = d / n,
         author = if_else(row == 19, NA_character_, author),
         source = if_else(row == 19, "From their Fig. 1A", source))
public_pyr <- tribble(~row, ~n_pyr_known,
                      1, 255, 2, 631, 3, 175, 4, 94, 5, 74, 6, 80)
out <- data %>%
  mutate(bars = map2(x, y, trace)) %>%
  unnest(bars) %>%
  mutate(n_pyr_bar = pmap_dbl(list(x, x_lo, x_hi), n_from_interval),
         n_dual_bar = pmap_dbl(list(y, y_lo, y_hi), n_from_interval)) %>%
  left_join(public_pyr, by = "row")
print(out %>% arrange(x) %>%
        transmute(row, source, x = round(x, 3), y = round(y, 3),
                  x_int = sprintf("%.3f-%.3f", x_lo, x_hi),
                  y_int = sprintf("%.3f-%.3f", y_lo, y_hi),
                  n_pyr_bar = round(n_pyr_bar), n_pyr_known,
                  n_dual_bar = round(n_dual_bar), n_dual_fig1a = n,
                  h_row_offset, v_col_offset), n = 30, width = 200)
write_csv(out, file.path(D, "figS3_bars.csv"))
# the data with both arms: pyrethroid-only n known where public, otherwise
# from the bars; d = x n (x exact from the fit)
final <- out %>%
  transmute(row, author, source, x, n_pyr = round(coalesce(n_pyr_known, n_pyr_bar)),
            d_pyr = round(x * n_pyr), n_pyr_source = if_else(is.na(n_pyr_known), "Fig. S3B bar", "public"),
            y, n, d)
write_csv(final, file.path(D, "churcher2024_dual_ai_data_both_arms.csv"))
cat("\nknown vs bar n_pyr (public trials):\n")
print(out %>% filter(!is.na(n_pyr_known)) %>% transmute(row, x = round(x, 3), n_pyr_known, n_pyr_bar = round(n_pyr_bar), ratio = round(n_pyr_bar / n_pyr_known, 2)))
