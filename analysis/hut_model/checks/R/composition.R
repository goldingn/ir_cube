# Shared by the figures of the composition of feeding attempts (plot_net_composition.R,
# plot_net_composition_churcher.R): the resistance scaling of the An. gambiae complex by region, and the direct labels
# of a panel of stacked areas. Needs R/draws.R (lrc_column()) and the tidyverse.
line_col <- "#404040"   # PBO West and Central boundaries: dark grey
lab_size <- 2.4         # mm; about 0.024 of the panel width per character, 0.06 of its height

# resistance scaling of the An. gambiae complex by outcome and region, psi = exp(lrc) (killing in West and Central:
# 1); R_o = R^psi_o, R = g(k) / g(1). lr: the fit's lrc at the draws used (draws x cells)
gambiae_scaling <- function(lr) {
  psi <- function(o, east) exp(lr[, lrc_column(o, east)])
  list(East = list(kill = psi(1, 1), feed = psi(2, 1), enter = psi(3, 1)),
       WC = list(kill = rep(1, nrow(lr)), feed = psi(2, 0), enter = psi(3, 0)))
}

# Direct labels of the areas of one panel, pl (its rows: x k, area `part`, boundaries ymin, ymax; parts, the areas
# bottom up): each label centred on the window (its estimated text width) where the area's free height, min(ymax) -
# max(ymin) over the window, is largest, so a horizontal label there lies inside the area. An area too thin for its
# label anywhere (free height under 0.06) is labelled just below it, in the area below (the bottom area: above it), with
# a short leader line into it where it is thickest; the area below then places its own label clear of that one.
# Returns one row per part: label centre k, y; leader (TRUE: a leader from y0 to y1 at x xa).
direct_labels <- function(pl, parts) {
  sp <- diff(range(pl$k)); hw_of <- function(lab) min(0.48, 0.012 * nchar(lab) + 0.02) * sp
  place <- function(x, hw, avoid = NULL) {    # best window centre for area x (rows over x), clear of label `avoid`
    cand <- x$k[x$k >= min(x$k) + hw & x$k <= max(x$k) - hw]
    free <- sapply(cand, \(c0) { s <- abs(x$k - c0) <= hw; c(min(x$ymax[s]) - max(x$ymin[s]), (min(x$ymax[s]) + max(x$ymin[s])) / 2) })
    sc <- free[1, ]
    if (!is.null(avoid)) sc[abs(cand - avoid$k) < hw + avoid$hw & abs(free[2, ] - avoid$y) < 0.09] <- -Inf
    j <- which.max(sc); tibble(k = cand[j], y = free[2, j], free = free[1, j], hw = hw)
  }
  labs <- map_dfr(parts, \(pt) place(filter(pl, part == pt), hw_of(pt)) %>% mutate(part = pt, leader = FALSE, y0 = NA_real_, y1 = NA_real_, xa = NA_real_))
  for (pt in labs$part[labs$free < 0.06]) {
    x <- filter(pl, part == pt); hw <- hw_of(pt); r <- range(x$k)
    ok <- x$k >= r[1] + 0.03 * sp & x$k <= r[2] - 0.03 * sp
    xa <- x$k[ok][which.max((x$ymax - x$ymin)[ok])]                  # leader at the area's thickest point
    c0 <- min(max(xa, r[1] + hw), r[2] - hw); s <- abs(x$k - c0) <= hw # label window, as near the leader as fits
    bel <- match(pt, parts) > 1                                      # below it, unless it is the bottom area: then above
    ya <- approx(x$k, (x$ymin + x$ymax) / 2, xa)$y; yl <- if (bel) min(x$ymin[s]) - 0.035 else max(x$ymax[s]) + 0.035
    labs[labs$part == pt, c("k", "y", "y0", "y1", "xa", "leader")] <- list(c0, yl, ya, yl + if (bel) 0.025 else -0.025, xa, TRUE)
    up <- parts[match(pt, parts) + if (bel) -1 else 1]
    labs[labs$part == up, c("k", "y", "free", "hw")] <- place(filter(pl, part == up), hw_of(up), filter(labs, part == pt))
  }
  labs
}
