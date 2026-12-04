# Agbevo 2024 Fig. 7 (page 12 image, 1847 x 802 px at 300 ppi): bar tops and error-bar caps
source("digi_lib.R")
I <- load_img("agb24-001.png")
pink <- col_mask(I, c(242,207,238)); blue <- col_mask(I, c(202,238,251)); green <- col_mask(I, c(194,241,200))
fill <- pink | blue | green
plotrows <- 10:688
gapcols <- which(colSums(fill[plotrows, ]) == 0 & colSums(I$L[plotrows, ] < 150) == 0)
gapcols <- gapcols[gapcols > 135 & gapcols < 1840 & !(gapcols > 150 & gapcols < 400)]   # avoid the legend box
approx_rows <- c(`100`=17, `90`=84, `80`=151.5, `70`=219, `60`=286, `50`=354, `40`=421.5, `30`=489, `20`=556.5, `10`=624, `0`=691)
cent <- sapply(approx_rows, function(r0) centroid_rows(I, (round(r0)-4):(round(r0)+4), gapcols))
vals <- as.numeric(names(approx_rows))
fit <- lm(vals ~ cent); print(cbind(vals, row = round(cent, 2), resid = round(resid(fit), 3)))
v_of <- function(row) unname(coef(fit)[1] + coef(fit)[2] * row)
runs <- function(x) { r <- rle(x); e <- cumsum(r$lengths); s <- e - r$lengths + 1; data.frame(s = s[r$values], e = e[r$values]) }
# bar extents along row 686, merging runs split by the error-bar line (gap <= 4 px)
b <- runs(fill[686, ]); m <- b[1, ]; out <- list()
for (i in 2:nrow(b)) { if (b$s[i] - m$e <= 7) m$e <- b$e[i] else { out[[length(out)+1]] <- m; m <- b[i, ] } }
out[[length(out)+1]] <- m; bars <- do.call(rbind, out)
bars$colour <- ifelse(pink[686, bars$s + 2], "pink", ifelse(blue[686, bars$s + 2], "blue", "green"))
bars$group <- rep(c("alpha 1x", "alpha 5x", "alpha 10x", "PBO+alpha", "delta 1x", "delta 5x", "delta 10x", "PBO+delta", "CFP 1x"), each = 3)
res <- do.call(rbind, lapply(seq_len(nrow(bars)), function(i) {
  s <- bars$s[i]; e <- bars$e[i]; mid <- (s + e) / 2
  cc <- c((s + 4):(floor(mid) - 4), (ceiling(mid) + 4):(e - 4))
  bt <- bar_top(I, fill, cc, from = if (e < 400) 150 else 14)   # below the legend box (x 160-390, rows < 146)
  eb <- error_bar(I, round(mid), round(bt["mean"]))
  data.frame(group = bars$group[i], colour = bars$colour[i], x0 = s, x1 = e, top_row = bt["mean"], top_sd = bt["sd"],
             value = v_of(bt["mean"]), ci_hi = v_of(eb["cap_top"]), ci_lo = v_of(eb["cap_bottom"]), eb_col = eb["col"],
             cap_top_row = eb["cap_top"], cap_bottom_row = eb["cap_bottom"])
}))
rownames(res) <- NULL
res$hw_up <- res$ci_hi - res$value; res$hw_down <- res$value - res$ci_lo
num <- sapply(res, is.numeric); res[num] <- lapply(res[num], round, 2)
print(res)
saveRDS(list(fit = coef(fit), res = res), "agb24_fig7.rds")
