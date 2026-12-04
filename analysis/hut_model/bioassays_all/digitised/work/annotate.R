# Draw a crop of a figure image with the read values marked, for checking by eye.
# marks: data.frame(x, y [image px], dir = "h" (horizontal tick at a bar top / point) or "v" (vertical tick at a bar end),
#                   len [px], label, col, pos (text position 1-4), dash)
suppressMessages(library(png))
annotate <- function(src, crop, scale, marks, out, title = NULL, legend = NULL) {
  img <- readPNG(src); if (dim(img)[3] == 4) img <- img[, , 1:3]
  x0 <- crop[1]; y0 <- crop[2]; w <- crop[3]; h <- crop[4]
  sub <- img[(y0 + 1):(y0 + h), (x0 + 1):(x0 + w), ]
  top <- if (is.null(title) && is.null(legend)) 0 else 22 * (length(legend) + !is.null(title)) + 8
  W <- round(w * scale); H <- round(h * scale) + top
  png(out, width = W, height = H, type = "cairo")
  par(mar = c(0, 0, 0, 0)); plot.new(); plot.window(xlim = c(0, W), ylim = c(H, 0), xaxs = "i", yaxs = "i")
  rect(0, 0, W, H, col = "white", border = NA)
  rasterImage(sub, 0, top + h * scale, w * scale, top, interpolate = FALSE)
  tx <- function(x) (x - x0) * scale; ty <- function(y) top + (y - y0) * scale
  if (!is.null(title)) text(6, 14, title, adj = c(0, 0.5), cex = 1.05, font = 2)
  if (!is.null(legend)) for (i in seq_along(legend)) text(6, 14 + 22 * (i - 1 + !is.null(title)), legend[i], adj = c(0, 0.5), cex = 0.95,
                                                          col = names(legend)[i])
  for (i in seq_len(nrow(marks))) {
    m <- marks[i, ]; X <- tx(m$x); Y <- ty(m$y); L <- m$len * scale / 2
    lty <- if (isTRUE(m$dash)) 2 else 1
    if (m$dir == "h") segments(X - L, Y, X + L, Y, col = m$col, lwd = 2.5, lty = lty) else segments(X, Y - L, X, Y + L, col = m$col, lwd = 2.5, lty = lty)
    if (nzchar(m$label)) {
      if (!is.null(m$lx) && !is.na(m$lx)) { LX <- tx(m$lx); LY <- ty(m$ly); segments(X, Y, LX, LY, col = m$col, lwd = 1) } else {
        LX <- X + if (m$pos == 4) L + 3 else if (m$pos == 2) -L - 3 else 0; LY <- Y + if (m$pos == 3) -L - 8 else if (m$pos == 1) L + 8 else 0 }
      aj <- if (m$pos == 4) 0 else if (m$pos == 2) 1 else 0.5
      sw <- strwidth(m$label, cex = 0.9, font = 2); sh <- strheight(m$label, cex = 0.9, font = 2)
      rect(LX - aj * sw - 2, LY - sh * 0.75, LX + (1 - aj) * sw + 2, LY + sh * 0.75, col = adjustcolor("white", 0.85), border = NA)
      text(LX, LY, m$label, adj = c(aj, 0.5), col = m$col, cex = 0.9, font = 2)
    }
  }
  dev.off()
  cat(out, file.size(out), "bytes\n")
}
