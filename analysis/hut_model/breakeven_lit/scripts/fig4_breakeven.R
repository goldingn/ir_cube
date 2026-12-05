# Read the pyrethroid-pyrrole break-even prices off Churcher et al. 2024
# (Lancet Glob Health 12:e1973-e1983, doi:10.1016/S2214-109X(24)00329-2)
# Figure 4 (gr4.jpg from the open-access Europe PMC supplementary files,
# PMC11584316). Each panel's three boxes mark, for pyrethroid-only nets at
# US$1.80, 2.00 and 2.20, the pyrrole and PBO prices at which pyrethroid-only
# nets are the most cost-effective (lowest cost per case averted). A box's
# bottom edge is the pyrrole price at which pyrrole and pyrethroid-only nets
# have the same cost per case averted. With MINT's costing (appendix 1 eq.
# S33: cost = (net price + 2.75) x nets) the effectiveness ratio
# r = cases averted (pyrethroid-only) / cases averted (pyrrole) at that
# boundary is r = (P_pyr + 2.75) / (P_pyrrole* + 2.75), comparable to our e*.
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
img <- jpeg::readJPEG(commandArgs(TRUE)[1])
# axis calibration from tick rows (tick marks left of the y-axes):
# top panels: $5 at row 34, $4 at 122, $3 at 210, $2 at 297.5
# bottom panels: $5 at 366, $4 at 453.5, $3 at 541, $2 at 629
price_top <- function(row) 5 - (row - 34) / ((297.5 - 34) / 3)
price_bottom <- function(row) 5 - (row - 366) / ((629 - 366) / 3)
# a bluish line pixel: blue clearly above green (the backgrounds are green)
bluish <- function(r, c) img[r, c, 3] > img[r, c, 2] + 0.025
lines_in <- function(col, rows) {
  hit <- rows[sapply(rows, bluish, c = col)]
  # group adjacent rows into lines, report centre row and colour
  grp <- cumsum(c(1, diff(hit) > 1))
  out <- lapply(split(hit, grp), function(h) {
    r <- round(mean(h))
    data.frame(row = mean(h), red = img[r, col, 1], green = img[r, col, 2],
               blue = img[r, col, 3])
  })
  do.call(rbind, out)
}
panels <- list(
  A = list(col = 335, rows = 40:296, price = price_top),
  B = list(col = 660, rows = 40:296, price = price_top),
  C = list(col = 335, rows = 372:628, price = price_bottom),
  D = list(col = 660, rows = 372:628, price = price_bottom)
)
res <- do.call(rbind, lapply(names(panels), function(p) {
  x <- panels[[p]]
  l <- lines_in(x$col, x$rows)
  l$panel <- p
  l$pyrrole_price <- x$price(l$row)
  l
}))
print(res, digits = 3)

# keep the box bottoms (the three lowest bluish lines in each panel; the
# line near $4.9 is the boxes' shared top edge), match them to the
# pyrethroid-only prices by order (lowest box = $1.80), and convert
res <- do.call(rbind, lapply(split(res, res$panel), function(p) {
  p <- p[order(-p$row), ][1:3, ]
  p$pyr_price <- c(1.80, 2.00, 2.20)
  p
}))
delivery <- 2.75  # MINT's default, added per net (appendix 1 eq. S33)
res$ratio <- (res$pyr_price + delivery) / (res$pyrrole_price + delivery)
res$premium <- res$pyrrole_price - res$pyr_price
res$setting <- c(A = "PfPR 20%, resistance 20%", B = "PfPR 20%, resistance 80%",
                 C = "PfPR 40%, resistance 20%", D = "PfPR 40%, resistance 80%")[res$panel]
out <- res[, c("panel", "setting", "pyr_price", "pyrrole_price", "premium", "ratio")]
print(out, digits = 3, row.names = FALSE)
cat("\nmean ratio by panel\n")
print(tapply(res$ratio, res$panel, mean), digits = 3)
write.csv(out, file.path(HUT_OUT, "breakeven_lit/churcher2024_fig4_breakeven.csv"), row.names = FALSE)
