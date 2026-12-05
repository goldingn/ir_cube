# Extract from Fig 5's draws cache what panel C needs (read-only): per cell band, people 2025, in_limits, and
# the interval probabilities between k knots. Saves a small rds here.
suppressMessages({library(terra)})
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))   # before setwd: HUT and HUT_OUT are absolute
setwd(path.expand(Sys.getenv("FIG5_WORKTREE", "~/Dropbox/github/ir_cube_sim_curves")))   # the checkout that renders Fig. 5
x <- readRDS("temporary/fig_ento_epi_impact_draws.rds")
str(x, max.level = 2)
dr <- if (!is.null(x$data)) x$data else if (!is.null(x$value)) x$value else x
str(dr, max.level = 1)
ip <- (dr$below[, -1] - dr$below[, -length(dr$knots)]) / dr$n_draws
mask <- rast("data/clean/pfpr_water_mask.tif")
in_limits <- !is.na(terra::values(mask, mat = FALSE)[dr$cells$cell])
saveRDS(list(knots = dr$knots, ip = ip, band = dr$cells$band, people = dr$cells$people_2025, in_limits = in_limits),
        file.path(HUT_OUT, "review_bias/panelC_cells.rds"))
cat("cells", nrow(ip), "in limits", sum(in_limits), "\n")
# k posterior mean distribution by population
km <- as.vector(ip %*% ((head(dr$knots, -1) + dr$knots[-1]) / 2))
w <- dr$cells$people_2025 * in_limits
cat("population-weighted quantiles of cell posterior-mean k (2025):\n")
o <- order(km); cw <- cumsum(w[o]) / sum(w)
print(sapply(c(.1,.25,.5,.75,.9), function(p) km[o][which(cw >= p)[1]]))
print(tapply(w, dr$cells$band, sum) / sum(w))
