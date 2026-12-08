# The map of Fig. 5 (panel D: the most cost-effective net type in 2025, marginal over the hut-model posterior) under
# tornado items, one map per item in map_items: dual_decay, the dual-AI net's gamman Churcher et al. (2024)'s for
# pyrethroid-pyrrole nets at the same bioassay mortality; and churcher_nets, both net types at the switch Churcher et
# al.'s nets (R/fig_epi_impact_tornado.R, which writes each item's curves to <HUT_OUT>/fig5/curves_<item>.rds). The maps
# are drawn by Fig. 5's own functions (R/cost_effective_maps.R) from Fig. 5's caches
# (temporary/fig_ento_epi_impact_draws.rds and _regions.rds), as the map of the two-map figure, map A, with its legend.
# Checks: Fig. 5's map from the same functions has the class shares of Fig. 5's render
# (<HUT_OUT>/fig5/class_shares.csv), and each item's map those of its tornado row (tornado.csv).
# Writes figures/epi_impact/sensitivity_<item>_map.png and outputs/epi_impact/sensitivity_class_shares.csv (map:
# baseline, Fig. 5's map, or the item; class; people; share of the population at risk in 2025 within the limits of
# transmission).
#   Rscript R/fig_epi_impact_sensitivity_maps.R   (from the repository root, after R/fig_epi_impact_tornado.R)
suppressMessages({
  source("R/packages.R")
  source("R/functions.R")
})
source("R/net_effectiveness.R")
source("R/cost_effective_maps.R")
source("R/hut_model_functions.R")
fig5_dir <- out_dir("fig5")

# Fig. 5's map cells (its caches; map_cells())
draws <- readRDS("temporary/fig_ento_epi_impact_draws.rds")$data
cells <- map_cells(draws, readRDS("temporary/fig_ento_epi_impact_regions.rds")$data$east)
rm(draws)
regions <- c(east = "east", west = "west")
# the items mapped: their names in tornado.csv
map_items <- c(dual_decay = "Dual-AI decay", churcher_nets = "Nets")
# the stratum curves of each region: Fig. 5's and the items'
curve_sets <- c(
  list(baseline = lapply(regions, function(region) {
    curves <- readRDS(file.path(fig5_dir, paste0("curves_", region, ".rds")))
    stopifnot(isTRUE(all.equal(curves$break_even, break_even)))
    curves$stratum_curves
  })),
  lapply(setNames(nm = names(map_items)), function(set) readRDS(file.path(fig5_dir, paste0("curves_", set, ".rds"))))
)
prevalence_levels <- sort(unique(curve_sets$baseline$east$prevalence))
stopifnot(all(map_lgl(curve_sets, ~ identical(sort(unique(.x$east$prevalence)), prevalence_levels))))

# the maps' classes, every stratum and hut-model draw a setting (the marginal map), and their shares
classes <- lapply(curve_sets, function(sc) {
  cell_classes(cells, draw_points(sc$east, break_even), draw_points(sc$west, break_even))
})
class_shares <- class_shares_table(cells, classes)
shares_of <- function(m) with(filter(class_shares, map == m), setNames(100 * share, as.character(class))[class_names])
rendered <- read_csv(step_file("class_shares.csv", "fig5"), show_col_types = FALSE) %>% filter(map == "marginal")
tornado <- read_csv(file.path(epi_dir("outputs"), "tornado.csv"), show_col_types = FALSE)
stopifnot(max(abs(shares_of("baseline") - 100 * rendered$share[match(class_names, rendered$class)])) < 1e-6)
for (set in names(map_items)) {
  row <- filter(tornado, item == map_items[[set]])
  stopifnot(nrow(row) == 1, max(abs(shares_of(set) - unlist(row[class_names]))) <= 0.05 + 1e-9)
}
write_csv(class_shares, file.path(epi_dir("outputs"), "sensitivity_class_shares.csv"))
cat("Classes of the maps (% of the population at risk in 2025 within the limits of transmission):\n")
print(as.data.frame(do.call(rbind, lapply(setNames(nm = names(curve_sets)), shares_of))), digits = 3)

# the maps, their size and legend as map A of the two-map figure (epi_impact_pinned_figure())
for (set in names(map_items)) {
  fig <- cost_effective_panel(cells, classes[[set]]) +
    pinned_legend_inset() +
    plot_layout(design = "#A", widths = unit(c(0.3, pinned_map_width), "in"))
  file <- file.path(epi_dir("figures"), paste0("sensitivity_", set, "_map.png"))
  ggsave(file, fig, bg = "white", width = 6.613, height = 6.983, scale = 0.75, dpi = 400)
  cat("wrote", file, "\n")
}
