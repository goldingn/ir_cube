# The supplement's map of the expected PfPR2-10 just before the switch under the simulations' history of
# pyrethroid-only nets (campaigns to 40% use every 3 years). Each map cell's PfPR2-10 in 2000, taken as its prevalence
# at the no-intervention equilibrium, goes to the log no-intervention EIR (malariasimulation's init_EIR) by each
# stratum's relation without nets (the emulator's prevalence smooth, emulator.R; cells outside the burn-ins' range of
# log EIR are set to its nearest end, and counted, with their share of the population at risk in 2025: population in
# 2025 times PfPR2-10 in 2000); then the stratum's smooth of prevalence before the switch with the
# history (prevalence_history) gives PfPR2-10 at that log EIR and the cell's bioassay mortality k in 2025 (the
# posterior mean of the two-stage model's LLIN pyrethroid susceptibility,
# outputs/two_stage/ir_maps/llin_effective/ir_2025_susceptibility.tif). The 8 strata are averaged with equal weight,
# as Fig. 5's settings. Masked to the limits of transmission and water bodies
# (data/clean/pfpr_water_mask.tif).
# Writes figures/epi_impact/prevalence_under_history.png.
#   Rscript analysis/hut_model/simulation/prevalence_under_history.R   (from the repository root, after emulator.R)
suppressMessages({
  source("R/packages.R")
  source("R/functions.R")
})
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "simulation/settings.R"))
library(mgcv)
emulator <- readRDS(file.path(sim_dir, "emulator.rds"))

pr2000 <- rast("data/clean/pfpr_2000.tif")
k_map <- rast("outputs/two_stage/ir_maps/llin_effective/ir_2025_susceptibility.tif")
water_mask <- rast("data/clean/pfpr_water_mask.tif")
stopifnot(compareGeom(pr2000, k_map, water_mask))
cells <- which(!is.na(values(water_mask, mat = FALSE)) & !is.na(values(pr2000, mat = FALSE)) &
                 !is.na(values(k_map, mat = FALSE)))
z_2000 <- qlogis(values(pr2000, mat = FALSE)[cells])
k <- values(k_map, mat = FALSE)[cells]
pop <- c(rast("data/clean/pop_cube.tif"), rast("data/clean/pop_cube_future.tif"))
at_risk <- values(pop[["pop_2025"]], mat = FALSE)[cells] * plogis(z_2000)
at_risk[is.na(at_risk)] <- 0

# per stratum: log EIR from the relation without nets, inverted on a fine grid of the burn-ins' log EIR (it must
# increase), then prevalence before the switch with the history
grid_size <- 2001
per_stratum <- map(strata$stratum, function(s) {
  em <- emulator[[s]]
  grid <- seq(em$log_eir_range[1], em$log_eir_range[2], length.out = grid_size)
  z_grid <- as.vector(predict(em$prevalence, tibble(log_eir = grid)))
  stopifnot(all(diff(z_grid) > 0))
  log_eir <- approx(z_grid, grid, xout = pmin(pmax(z_2000, z_grid[1]), z_grid[grid_size]))$y
  below <- z_2000 < z_grid[1]
  above <- z_2000 > z_grid[grid_size]
  list(below = sum(below), above = sum(above), below_at_risk = sum(at_risk[below]) / sum(at_risk),
       above_at_risk = sum(at_risk[above]) / sum(at_risk),
       pfpr = plogis(as.vector(predict(em$prevalence_history, tibble(log_eir = log_eir, k = k)))))
})
cat("Cells (of", length(cells), "within the limits of transmission) whose PfPR2-10 in 2000 maps below or above the",
    "burn-ins' range of EIR, set to its end, and their % of the population at risk in 2025:\n")
print(tibble(stratum = strata$stratum, seasonality = strata$seasonality,
             below = map_int(per_stratum, "below"), above = map_int(per_stratum, "above"),
             below_at_risk = round(100 * map_dbl(per_stratum, "below_at_risk"), 2),
             above_at_risk = round(100 * map_dbl(per_stratum, "above_at_risk"), 2)))
pfpr <- rowMeans(sapply(per_stratum, `[[`, "pfpr"))
cat("PfPR2-10 (%), median and 95% range over cells: in 2000", sprintf("%.1f [%.1f, %.1f]",
    100 * median(plogis(z_2000)), 100 * quantile(plogis(z_2000), 0.025), 100 * quantile(plogis(z_2000), 0.975)),
    "; under the history", sprintf("%.1f [%.1f, %.1f]", 100 * median(pfpr), 100 * quantile(pfpr, 0.025),
                                     100 * quantile(pfpr, 0.975)), "\n")

# the map, styled as the repository's maps (R/fig_covariate_maps.R)
borders <- readRDS("data/clean/country_borders.RDS")
prevalence <- rast(pr2000)
prevalence[cells] <- pfpr
names(prevalence) <- "pfpr"
fig <- ggplot() +
  geom_sf(data = borders, linewidth = 0, fill = grey(0.75)) +
  geom_spatraster(data = prevalence) +
  geom_sf(data = borders, col = grey(0.4), linewidth = 0.1, fill = "transparent") +
  scale_fill_gradient(name = "PfPR2-10", labels = scales::percent, limits = c(0, 1), low = "#FEE5D9",
                      high = "#99000D", na.value = "transparent") +
  theme_ir_maps()
file <- file.path(epi_dir("figures"), "prevalence_under_history.png")
ggsave(file, fig, bg = "white", width = 6, height = 6, dpi = 300)
cat("wrote", file, "\n")
