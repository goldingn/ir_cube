# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# Rough digitisation of Churcher et al. 2024 appendix 1 Fig S1A (embedded 900x386 PNG) to
# check which data rows appear in the figure. Orange point blobs -> centroids in data units.
library(png)
setwd("/home/nick/ir_cube_checks/2026-11-30_epi_impact/churcher_check")
im <- readPNG("papers/img/ch24_p6img-000.png")
r <- im[, , 1]; g <- im[, , 2]; b <- im[, , 3]
or <- r > 0.85 & g > 0.45 & g < 0.8 & b < 0.35
or[, 450:900] <- FALSE
# plot box: rows 48 (y = 104) to 311 (y = -4); cols 96 (x = -4) to 403 (x = 104)
px2x <- function(col) -4 + (col - 96) / (403 - 96) * 108
px2y <- function(row) 104 - (row - 48) / (311 - 48) * 108
lab <- matrix(0L, nrow(or), ncol(or)); k <- 0L
idx <- which(or, arr.ind = TRUE)
for (i in seq_len(nrow(idx))) {
  if (lab[idx[i, 1], idx[i, 2]] != 0L) next
  k <- k + 1L; stack <- list(idx[i, ]); lab[idx[i, 1], idx[i, 2]] <- k
  while (length(stack)) {
    p <- stack[[length(stack)]]; stack[[length(stack)]] <- NULL
    for (dr in -1:1) for (dc in -1:1) {
      q <- p + c(dr, dc)
      if (q[1] < 1 || q[2] < 1 || q[1] > nrow(or) || q[2] > ncol(or)) next
      if (or[q[1], q[2]] && lab[q[1], q[2]] == 0L) { lab[q[1], q[2]] <- k; stack[[length(stack) + 1]] <- q }
    }
  }
}
res <- do.call(rbind, lapply(seq_len(k), function(j) {
  w <- which(lab == j, arr.ind = TRUE)
  data.frame(blob = j, npix = nrow(w), x_survival_bioassay = round(px2x(mean(w[, 2])), 1),
             y_survival_hut = round(px2y(mean(w[, 1])), 1),
             x_min = round(px2x(min(w[, 2])), 1), x_max = round(px2x(max(w[, 2])), 1),
             y_min = round(px2y(max(w[, 1])), 1), y_max = round(px2y(min(w[, 1])), 1))
}))
res <- res[res$npix >= 4, ]
res <- res[order(res$x_survival_bioassay, res$y_survival_hut), ]
print(res, row.names = FALSE)
write.csv(res, "data/churcher2024_figS1A_blobs_rough.csv", row.names = FALSE)
