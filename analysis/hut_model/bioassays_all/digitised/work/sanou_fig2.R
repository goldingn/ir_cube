# Sanou 2026 Figure 2: alpha-cypermethrin and deltamethrin bars, per site and year (also control, chlorfenapyr).
# Usage: Rscript sanou_fig2.R <png> <label> <px_margin> <cap_half>
# Geometry: each year's bars touch and share one bottom outline, so the dark run along the baseline gives the
# group's extent; it splits evenly into 3 bars (control, alpha, delta) or 4 (+ chlorfenapyr, 2021-2022).
# Bar value = centre of its top outline = outer (white->dark) edge + half the outline thickness, the thickness
# measured on the large bars (outer edge to inner dark->fill edge). Columns near the outline verticals and
# under the error bar and its caps are excluded.
source("digi_lib.R")
args <- commandArgs(TRUE); f <- args[1]; lab <- args[2]; marg <- as.numeric(args[3]); caph <- as.numeric(args[4])
I <- load_img(f); M <- pmax(I$R, I$G, I$B); nr <- nrow(M); nc <- ncol(M)
ax <- which.max(colSums(I$L[, 1:round(nc * 0.15)] < 100))
tk <- rowSums(I$L[, (ax - 8):(ax - 2)] < 150); tr <- which(tk >= 3)
tgrp <- split(tr, cumsum(c(1, diff(tr) > 2)))
tick <- sapply(tgrp, function(g) centroid_rows(I, (min(g) - 2):(max(g) + 2), (ax - 8):(ax - 2)))
vals <- c(100, 75, 50, 25, 0)
fit <- lm(vals ~ tick); cat(lab, "ticks:", round(tick, 2), " resid:", round(resid(fit), 3), " pp/px:", round(coef(fit)[2], 4), "\n")
v_of <- function(r) unname(coef(fit)[1] + coef(fit)[2] * r)
zero <- tick[5]; ppx <- abs(coef(fit)[2])
cross <- function(p, rr, h) { for (k in 1:(length(p) - 1)) if ((p[k] - h) * (p[k + 1] - h) <= 0 && p[k] != p[k + 1]) return(rr[k] + (rr[k + 1] - rr[k]) * (p[k] - h) / (p[k] - p[k + 1])); NA }
rr0 <- round(zero) + (-2:2)
dark <- apply(M[rr0, ], 2, min) < 110
r <- rle(dark); e <- cumsum(r$lengths); s <- e - r$lengths + 1
g <- data.frame(s = s[r$values], e = e[r$values]); g <- g[g$e - g$s > 40, ]
stopifnot(nrow(g) == 8)
g$site <- rep(c("Tengrela", "Tiefora"), each = 4); g$year <- rep(2019:2022, 2); g$k <- ifelse(g$year >= 2021, 4, 3)
ins <- c("control", "alpha-cypermethrin", "deltamethrin", "chlorfenapyr")
bars <- do.call(rbind, lapply(1:8, function(i) { w <- (g$e[i] - g$s[i]) / g$k[i]
  data.frame(site = g$site[i], year = g$year[i], insecticide = ins[1:g$k[i]], x0 = g$s[i] + (0:(g$k[i] - 1)) * w, x1 = g$s[i] + (1:g$k[i]) * w) }))
top_scan <- round(zero - 105 / ppx)       # 105% level: above every bar
prof <- function(c0) {
  up <- top_scan:(round(zero) + 8); p <- M[up, c0]
  e_top <- cross(p, up, 127.5)                                # outer top edge, from above
  dn <- rev(up); q <- M[dn, c0]
  e_bot <- cross(q, dn, 127.5)                                # outer bottom edge, from below
  # inner top edge (dark -> fill), only meaningful for tall bars
  kb <- round(e_top) + 1; seg <- kb:min(kb + 10, round(e_bot) - 1)
  inner <- if (length(seg) > 4) { kk <- seg[which.min(M[seg, c0])]; ss <- kk:min(kk + 8, round(e_bot) - 1); fm <- max(M[ss, c0]); if (fm > 140 && fm < 230) cross(M[ss, c0], ss, fm / 2) else NA } else NA
  c(e_top, e_bot, inner)
}
res <- do.call(rbind, lapply(seq_len(nrow(bars)), function(i) {
  x0 <- bars$x0[i]; x1 <- bars$x1[i]; mid <- (x0 + x1) / 2
  cc <- c(ceiling(x0 + marg):floor(mid - caph), ceiling(mid + caph):floor(x1 - marg))
  pr <- t(sapply(cc, prof))
  data.frame(bars[i, ], ncol = length(cc), e_top = mean(pr[, 1]), e_top_sd = sd(pr[, 1]), e_bot = mean(pr[, 2]),
             thick = mean(pr[, 3] - pr[, 1], na.rm = TRUE))
}))
tall <- res$e_bot - res$e_top > 25 / ppx * ppx * 0 + 30           # bars taller than 30 px
t_out <- median(res$thick[tall], na.rm = TRUE)
cat("outline thickness (px, median over", sum(tall), "tall bars):", round(t_out, 2), "\n")
res$top_centre <- res$e_top + t_out / 2; res$bot_centre <- res$e_bot - t_out / 2
res$value <- v_of(res$top_centre); res$zero_check <- v_of(res$bot_centre); res$value_height <- (res$bot_centre - res$top_centre) * ppx
# error bars: the dark vertical line at the bar centre, above and below the top outline; caps at the run ends
eb <- t(sapply(seq_len(nrow(res)), function(i) {
  mid <- (res$x0[i] + res$x1[i]) / 2; tc <- res$top_centre[i]
  win <- (round(mid) - 3):(round(mid) + 3)
  rows_above <- max(1, round(tc) - round(8 / ppx)):(round(tc) - 2)
  cm <- win[which.min(colMeans(I$L[rows_above, win, drop = FALSE]))]
  dline <- pmin(M[, cm], M[, cm - 1], M[, cm + 1]) < 90     # max channel: the green and teal fills stay above 140
  side <- c((cm - caph):(cm - 2), (cm + 2):(cm + caph))
  # upper end
  u <- round(tc); gap <- 0; while (u > 2 && gap <= 1) { u <- u - 1; gap <- if (dline[u]) 0 else gap + 1 }; u <- u + gap
  hi <- centroid_rows(I, (u - 3):(u + 3), side)
  # lower end: inside the fill the line stays dark; stop at the bottom outline
  b <- round(tc) + 2; gap <- 0; while (b < round(res$bot_centre[i]) - 1 && gap <= 1) { b <- b + 1; gap <- if (dline[b]) 0 else gap + 1 }; b <- b - gap
  lo <- if (b >= round(res$bot_centre[i]) - 2) NA else centroid_rows(I, (b - 3):(b + 3), side)
  c(eb_col = cm, ci_hi = v_of(hi), ci_lo = if (is.na(lo)) NA else v_of(lo))
}))
res <- cbind(res, eb)
out <- res[, c("site", "year", "insecticide", "x0", "x1", "ncol", "e_top_sd", "value", "value_height", "zero_check", "ci_lo", "ci_hi")]
num <- sapply(out, is.numeric); out[num & names(out) != "year"] <- lapply(out[num & names(out) != "year"], round, 2)
print(out, row.names = FALSE)
saveRDS(list(fit = coef(fit), res = res, ticks = tick, t_out = t_out), paste0("sanou_fig2_", lab, ".rds"))
