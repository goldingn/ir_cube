# Annotated crops (one per figure panel read) written to the parent folder. Run in work/ after the readers.
source("annotate.R")
OUT <- ".."
# ---- Agbevo 2025 Fig. 2 (vector; drawn on a 300 dpi render of page 6, 1 pt = 300/72 px)
s <- 300 / 72
xpx <- function(p) (208.750 + p / 100 * (523.547 - 208.750)) * s
ypx <- function(a, b) (a + b) / 2 * s
m <- data.frame(
  x = c(xpx(24.744), xpx(13.902), xpx(30), xpx(15)),
  y = c(ypx(265.336, 274.707), ypx(241.879, 251.250), ypx(274.707, 284.133), ypx(284.133, 293.504)),
  dir = "v", len = c(60, 60, 44, 44),
  label = c("Cove permethrin 24.74 (read)", "M’be alpha-cypermethrin 13.90 (read)", "Mibellon permethrin: text 30", "M’be permethrin: text ~15"),
  col = c("blue", "blue", "darkorange3", "darkorange3"), pos = 4, dash = c(FALSE, FALSE, TRUE, TRUE),
  lx = xpx(38), ly = c(ypx(265.336, 274.707) - 10, ypx(241.879, 251.250), ypx(274.707, 284.133) + 8, ypx(284.133, 293.504) + 22))
annotate("agb25p6-06.png", c(267, 367, 1941, 1190), 0.72, m, file.path(OUT, "agbevo2025_Fig2.png"),
  title = "Agbevo 2025 Fig. 2 (page 6, vector; drawn from a 300 dpi render)",
  legend = c(blue = "blue: digitised bar ends, read from the PDF drawing operators (x axis 0-100% at 208.750-523.547 pt)",
             darkorange3 = "orange dashed: printed text values that the bars contradict; text used, not digitised"))
# ---- Agbevo 2024 Fig. 7 (raster, page 12 image)
r <- readRDS("agb24_fig7.rds")$res
pick <- function(g, col) r[r$group == g & r$colour == col, ]
b <- rbind(pick("alpha 1x", "pink"), pick("alpha 1x", "blue"), pick("alpha 1x", "green"), pick("delta 1x", "pink"), pick("delta 1x", "blue"), pick("delta 1x", "green"))
m <- data.frame(x = (b$x0 + b$x1) / 2, y = b$top_row, dir = "h", len = 40,
  label = c("alpha 2021: 28.46 (text 24)", "alpha 2022: 3.98", "alpha 2023: 3.44 (Syme 89/3)",
            "delta 2021: 23.88 (text 28)", "delta 2022: 10.38 (Syme 96/10)", "delta 2023: 3.15 (Syme 96/3)"),
  col = c("blue", "blue", "grey35", "blue", "grey35", "grey35"), pos = 4, dash = FALSE,
  lx = c(140, 140, 140, 870, 870, 870), ly = c(330, 365, 400, 300, 335, 370))
annotate("agb24-001.png", c(0, 0, 1115, 802), 1, m, file.path(OUT, "agbevo2024_Fig7.png"),
  title = "Agbevo 2024 Fig. 7 (page 12, raster 300 ppi): 1x bars at 12/24/36 months = 2021/2022/2023",
  legend = c(blue = "blue: digitised bar tops (centre of the top outline; gridline fit 0.148 pp/px). 2021: text ranges (alpha 3-24%, delta 3-28%) used, see NOTES",
             grey35 = "grey: same test printed as counts in Syme 2023b Table S3 / Syme 2025 Table S4 (existing rows; read only as a check)"))
# ---- Sanou 2026 Figure 2 (two facets; drawn on the published PNG, values = mean of the preprint and published reads)
A <- readRDS("sanou_fig2_preprint.rds")$res; P <- readRDS("sanou_fig2_published.rds"); B <- P$res; f <- P$fit
row_of <- function(v) (v - f[1]) / f[2]
k <- B$insecticide %in% c("alpha-cypermethrin", "deltamethrin")
d <- data.frame(site = B$site, year = B$year, ins = B$insecticide, x = (B$x0 + B$x1) / 2, v = (A$value + B$value) / 2)[k, ]
lab <- function(dd) paste0(ifelse(dd$ins == "deltamethrin", "delta ", "alpha "), sprintf("%.2f", dd$v), ifelse(dd$year == 2022, " (2022, not used)", ""))
mk <- function(dd, lx, ly) data.frame(x = dd$x, y = unname(row_of(dd$v)), dir = "h", len = 34, label = lab(dd),
  col = ifelse(dd$year == 2022, "grey35", "blue"), pos = 4, dash = FALSE, lx = lx, ly = ly)
t <- d[d$site == "Tengrela", ]; t <- t[order(t$year, t$ins), ]
annotate("sanou2026_published_Fig2.png", c(0, 0, 960, 906), 1, mk(t, lx = c(228, 289, 428, 489, 600, 606, 700, 760), ly = c(560, 610, 560, 610, 520, 610, 470, 420)),
  file.path(OUT, "sanou2026_Fig2-Tengrela.png"),
  title = "Sanou 2026 Figure 2, Tengrela facet (published Sci Rep copy; same figure as the preprint)",
  legend = c(blue = "blue: bar tops read (mean of preprint JPEG and published PNG reads; they differ by <= 0.11 pp)",
             grey35 = "grey: 2022 tests, after the 2019-2021 hut trials (not used)"))
s2 <- d[d$site == "Tiefora", ]; s2 <- s2[order(s2$year, s2$ins), ]
ax <- data.frame(x = 993, y = unname(row_of(c(0, 25, 50, 75, 100))), dir = "h", len = 12, label = paste0(c(0, 25, 50, 75, 100), "%"),
                 col = "darkgreen", pos = 4, dash = FALSE, lx = NA, ly = NA)
annotate("sanou2026_published_Fig2.png", c(985, 0, 824, 906), 1,
  rbind(ax, mk(s2, lx = c(1090, 1150, 1290, 1350, 1410, 1450, 1600, 1600), ly = c(330, 380, 330, 380, 280, 230, 180, 130))),
  file.path(OUT, "sanou2026_Fig2-Tiefora.png"),
  title = "Sanou 2026 Figure 2, Tiefora facet (published Sci Rep copy)",
  legend = c(blue = "blue: bar tops read (mean of preprint JPEG and published PNG reads; they differ by <= 0.11 pp)",
             grey35 = "grey: 2022 tests, after the 2019-2021 hut trials (not used)",
             darkgreen = "green: the shared y-axis ticks (from the Tengrela facet axis), redrawn here"))
# ---- Oruni 2024 Fig. 4, top row (three panels)
O <- readRDS("oruni_fig4.rds"); r <- O$res
r$v <- (r$value_marker + r$value_polyline) / 2; r$v[r$v < 0.15] <- 0          # points on the 0 gridline read as 0
panels <- list(permethrin = c(0, 0, 625, 540), `alpha-cypermethrin` = c(625, 0, 712, 540), deltamethrin = c(1337, 0, 646, 540))
for (ins in names(panels)) {
  dd <- r[r$insecticide == ins, ]; dd <- dd[order(dd$k), ]
  used <- dd$time %in% c("May 2023", "Nov 2023")
  m <- data.frame(x = dd$marker_x, y = dd$marker_row, dir = "h", len = 14,
                  label = paste0(sub(" 20", " ", dd$time), ": ", ifelse(dd$v == 0, "0", sprintf("%.2f", dd$v))),
                  col = ifelse(used, "blue", "grey35"), pos = 4, dash = FALSE, lx = dd$marker_x - 10, ly = c(150, 120, 150, 120, 90))
  annotate("oruni2024_Fig4_full.png", panels[[ins]], 1.5, m, file.path(OUT, paste0("oruni2024_Fig4-", ins, ".png")),
    title = paste0("Oruni 2024 Fig. 4, top row, ", ins, " panel (Springer full-size PNG): 1x points (red line)"),
    legend = c(blue = "blue: read and used for dual_w28 (2023 tests; marker centre and polyline vertex agree within 0.1 pp)",
               grey35 = "grey: earlier time points, read but not used (listed in NOTES)"))
}
