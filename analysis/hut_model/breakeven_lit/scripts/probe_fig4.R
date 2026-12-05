# probe pixel colours in Churcher et al. 2024 Figure 4 (gr4.jpg) to locate
# axis ticks and the pyrethroid-only boxes' bottom edges
img <- jpeg::readJPEG(commandArgs(TRUE)[1])
cat("dims", dim(img), "\n")
hex <- function(r, c) rgb(img[r, c, 1], img[r, c, 2], img[r, c, 3])
# dark pixels along rows: find axis lines (columns with many dark pixels)
dark <- (img[, , 1] + img[, , 2] + img[, , 3]) / 3 < 0.35
cs <- colSums(dark); cat("dark cols:", which(cs > 150), "\n")
rs <- rowSums(dark); cat("dark rows:", which(rs > 150), "\n")
for (cc in c(38, 40, 42, 376, 378, 379)) cat("col", cc, "dark rows:", which(dark[, cc]), "\n")
# colours down a column inside each panel at x = 4.9 (right side of boxes)
for (cc in c(330, 670)) {
  runs <- rle(sapply(1:nrow(img), function(r) hex(r, cc)))
  ends <- cumsum(runs$lengths)
  cat("column", cc, "\n")
  print(data.frame(end = ends, len = runs$lengths, col = runs$values)[runs$lengths < 6, ][1:80, ])
}
