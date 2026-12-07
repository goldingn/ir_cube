# The data of Fig. 5's ratio panel (B; drawn by R/fig_ento_epi_impact.R): the ratio of the effective coverage of
# dual-AI to pyrethroid-only nets, e_d(k) / e(k), against bioassay mortality k, at one pre-intervention prevalence: the
# mean PfPR2-10 in 2000 over the population at risk in 2025 (population in 2025 times PfPR in 2000, at the cells in a
# country within the 2025 resistance map, as Fig. 5's map shares), read as prevalence without nets. Curves from the emulator (emulator.R) at
# the log EIR giving that prevalence, with the history's nets at each k, for the 200 hut-model draws of each region's
# nets (net_draws.R), clamped to the design and with the 8 strata averaged with equal weight, as curves.R; the
# regions' e and e_d mixed by the East's share of the population at risk in 2025 (UN M49 Eastern and Southern Africa,
# and Sudan, as Fig. 5's regions), draw by draw, then the ratio: the convention of Fig. 5's panels over Africa. Spread
# over the draws, pointwise in k: the 95% band and the posterior mean.
# Break-even: dual-AI nets are more cost-effective where e_d / e > 1 / e* (pyrethroid-only nets where e > e* e_d).
# Where the mean and the band's edges cross 1 / e*.
# Writes <HUT_OUT>/fig5/ratio_quantiles.csv (k, lo95, hi95, mean, prevalence) and ratio_crossings.csv (quantity,
# value: threshold, prevalence, cross_<mean|lo95|hi95>).
#   Rscript analysis/hut_model/simulation/ratio_panel.R   (from the repository root: reads the rasters in data/clean)
suppressMessages({ library(tidyverse); library(terra); library(mgcv) })
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "simulation/settings.R"))
source(file.path(HUT, "simulation/emulator_curves.R"))
source("R/net_effectiveness.R")

# --- the mean pre-intervention prevalence over the population at risk, and the East's share of it ---------------
ir <- rast(file.path("outputs/two_stage/ir_maps/llin_effective", "ir_2025_susceptibility.tif"))
pr2000 <- rast("data/clean/pfpr_2000.tif")
pop <- c(rast("data/clean/pop_cube.tif"), rast("data/clean/pop_cube_future.tif"))
names(pop) <- str_remove(names(pop), "^pop_")
par_2025 <- mask(pop[["2025"]] * pr2000, ir)
people <- values(par_2025, mat = FALSE)   # the population at risk in 2025, by raster cell
pfpr <- values(pr2000, mat = FALSE)
at_risk <- !is.na(people) & !is.na(pfpr) & people > 0
country <- as.character(terra::extract(rast("data/clean/country_raster.tif"), which(at_risk))$country_name)
# only cells in a country, as Fig. 5's (compute_epi_draws(), R/fig_ento_epi_impact.R)
at_risk[which(at_risk)[is.na(country)]] <- FALSE
country <- country[!is.na(country)]
prev <- sum(people[at_risk] * pfpr[at_risk]) / sum(people[at_risk])
cat(sprintf("mean PfPR2-10 in 2000 over the population at risk in 2025: %.4f\n", prev))
# the UN M49 regions (country_region_lookup(), R/functions.R, read into its own environment for this one function)
functions <- new.env()
sys.source("R/functions.R", envir = functions)
regions <- functions$country_region_lookup()
east <- regions$region[match(country, regions$country_name)] %in% c("Eastern Africa", "Southern Africa") |
  country %in% "Sudan"
east_share <- sum(people[at_risk][east]) / sum(people[at_risk])
cat(sprintf("East share of the population at risk in 2025: %.4f\n", east_share))
rm(ir, pr2000, pop, par_2025, people, pfpr, at_risk)

# --- curves at that prevalence (as curves.R) --------------------------------------------------------------------
e_star <- break_even
emulator <- readRDS(file.path(sim_dir, "emulator.rds"))
levels <- eir_levels(emulator, prev)
stopifnot(!anyNA(levels$log_eir))
region_curves <- function(region) {
  hut <- read_csv(file.path(fig5_dir, paste0("net_draws_", region, ".csv")), show_col_types = FALSE)
  hut_long <- clamp_to_design(net_draws_long(hut, c("pyr", "dual")), emulator)
  strata_curves(emulator, hut_long, levels) %>%
    group_by(draw, k) %>% summarise(e = mean(e), e_d = mean(e_d), .groups = "drop")
}
# the regions' curves mixed, draw by draw
west <- region_curves("west")
curves <- inner_join(region_curves("east"), west, by = c("draw", "k"), suffix = c("", "_w")) %>%
  mutate(e = east_share * e + (1 - east_share) * e_w, e_d = east_share * e_d + (1 - east_share) * e_d_w) %>%
  select(draw, k, e, e_d)
stopifnot(nrow(curves) == nrow(west))
curves <- curves %>% mutate(ratio = e_d / e)
q <- curves %>% group_by(k) %>%
  summarise(lo95 = quantile(ratio, 0.025), hi95 = quantile(ratio, 0.975), mean = mean(ratio), .groups = "drop")
threshold <- 1 / e_star
crossing <- function(x, y, h) {   # first k where y falls through h, by linear interpolation
  i <- which(diff(sign(y - h)) != 0)[1]
  if (is.na(i)) return(NA_real_)
  x[i] + (h - y[i]) * (x[i + 1] - x[i]) / (y[i + 1] - y[i])
}
cross <- tibble(quantile = c("mean", "lo95", "hi95")) %>%
  mutate(k = map_dbl(quantile, \(x) crossing(q$k, q[[x]], threshold)))
cat(sprintf("break-even ratio 1/e* = %.4f (e* = %.4f)\n", threshold, e_star)); print(cross)
write_csv(mutate(q, prevalence = prev), file.path(fig5_dir, "ratio_quantiles.csv"))
write_csv(bind_rows(tibble(quantity = "threshold", value = threshold), tibble(quantity = "prevalence", value = prev),
                    transmute(cross, quantity = paste0("cross_", quantile), value = k)),
          file.path(fig5_dir, "ratio_crossings.csv"))
