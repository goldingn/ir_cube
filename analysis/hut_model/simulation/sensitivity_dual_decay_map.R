# The map of Fig. 5 (panel D: the most cost-effective net type in 2025, averaged over the hut-model posterior) under the
# tornado's dual-AI decay item: the dual-AI net's gamman Churcher et al. (2024)'s for pyrethroid-pyrrole nets at the
# same bioassay mortality (tornado.R, which writes the item's curves to <HUT_OUT>/fig5/curves_dual_decay.rds). The map
# is drawn by Fig. 5's own functions (R/fig_ento_epi_impact.R: its definitions are evaluated from its code, without
# running the rest of it) from Fig. 5's caches (temporary/fig_ento_epi_impact_draws.rds and _regions.rds), as the map
# of the two-map figure, map A, with its legend. Checks: Fig. 5's map from the same functions has the class shares of
# Fig. 5's render (<HUT_OUT>/fig5/class_shares.csv), and this map those of the tornado's row (tornado.csv).
# Writes figures/epi_impact/sensitivity_dual_decay_map.png and outputs/epi_impact/sensitivity_dual_decay_class_shares.csv
# (map: baseline, Fig. 5's map, or dual_decay; class; people; share of the population at risk in 2025 within the
# limits of transmission).
#   Rscript analysis/hut_model/simulation/sensitivity_dual_decay_map.R   (from the repository root, after tornado.R)
suppressMessages({
  source("R/packages.R")
  source("R/functions.R")
})
source("R/net_effectiveness.R")
source("analysis/hut_model/paths.R")
fig5_dir <- out_dir("fig5")

# Fig. 5's caches, and its curves as the map's settings (each stratum and hut-model draw), Fig. 5's and the item's
draws <- readRDS("temporary/fig_ento_epi_impact_draws.rds")$data
region_shares <- readRDS("temporary/fig_ento_epi_impact_regions.rds")$data
regions <- c(east = "east", west = "west")
curve_sets <- list(
  baseline = lapply(regions, function(region) {
    curves <- readRDS(file.path(fig5_dir, paste0("curves_", region, ".rds")))
    stopifnot(isTRUE(all.equal(curves$break_even, break_even)))
    curves$stratum_curves
  }),
  dual_decay = readRDS(file.path(fig5_dir, "curves_dual_decay.rds"))
)
prevalence_levels <- sort(unique(curve_sets$baseline$east$prevalence))
# as Fig. 5's curve_points[["<region>_draws"]], here "<region>_<set>_draws"
curve_points <- list()
for (set in names(curve_sets)) {
  for (region in regions) {
    curve_points[[paste0(region, "_", set, "_draws")]] <- curve_sets[[set]][[region]] %>%
      transmute(prevalence, setting = paste(stratum, draw), susceptibility = k, effectiveness = e,
                threshold = break_even * e_d)
  }
}
stopifnot(identical(sort(unique(curve_sets$dual_decay$east$prevalence)), prevalence_levels))

# Fig. 5's definitions of the maps' classes and of the map panel and its legend
fig5_code <- parse("R/fig_ento_epi_impact.R", keep.source = FALSE)
fig5_names <- c("borders", "band_curves", "interval_probability", "region_probability", "cost_effective_probability",
                "variant_class", "limits_mask", "in_limits", "cost_effective_map", "africa_bg", "border_col",
                "cost_effective_panel", "cost_effective_legend", "pinned_map_width")
for (e in fig5_code) {
  if (is.call(e) && identical(e[[1]], as.name("<-")) && is.name(e[[2]]) && as.character(e[[2]]) %in% fig5_names) {
    eval(e, globalenv())
  }
}
stopifnot(all(vapply(fig5_names, exists, logical(1))))

# the classes' shares, as Fig. 5's class_shares
variants <- c(baseline = "_baseline_draws", dual_decay = "_dual_decay_draws")
class_shares <- map_dfr(names(variants), function(map) {
  tibble(map = map, class = factor(class_names[variant_class(variants[[map]])], levels = class_names),
         people = draws$cells$people_2025)[in_limits, ]
}) %>%
  group_by(map, class) %>%
  summarise(people = sum(people), .groups = "drop_last") %>%
  mutate(share = people / sum(people)) %>%
  ungroup() %>%
  complete(map, class, fill = list(people = 0, share = 0))
shares_of <- function(m) with(filter(class_shares, map == m), setNames(100 * share, as.character(class))[class_names])
rendered <- read_csv(step_file("class_shares.csv", "fig5"), show_col_types = FALSE) %>% filter(map == "averaged")
tornado <- read_csv(file.path(epi_dir("outputs"), "tornado.csv"), show_col_types = FALSE) %>%
  filter(item == "Dual-AI decay")
stopifnot(max(abs(shares_of("baseline") - 100 * rendered$share[match(class_names, rendered$class)])) < 1e-6,
          nrow(tornado) == 1, max(abs(shares_of("dual_decay") - unlist(tornado[class_names]))) <= 0.05 + 1e-9)
write_csv(class_shares, file.path(epi_dir("outputs"), "sensitivity_dual_decay_class_shares.csv"))
cat("Classes of the map (% of the population at risk in 2025 within the limits of transmission):\n")
print(as.data.frame(rbind(`Fig. 5` = shares_of("baseline"), `Dual-AI decay` = shares_of("dual_decay"))), digits = 3)

# the map, its size and legend as map A of the two-map figure (epi_impact_pinned_figure())
fig <- cost_effective_panel(variants[["dual_decay"]]) +
  inset_element(cost_effective_legend(), left = -0.0716, bottom = 0.1446, right = 0.2713, top = 0.3988,
                align_to = "panel", ignore_tag = TRUE) +
  plot_layout(design = "#A", widths = unit(c(0.3, pinned_map_width), "in"))
file <- file.path(epi_dir("figures"), "sensitivity_dual_decay_map.png")
ggsave(file, fig, bg = "white", width = 6.613, height = 6.983, scale = 0.75, dpi = 400)
cat("wrote", file, "\n")
