# The data of Fig. 5's ratio panel (B; drawn by R/fig_ento_epi_impact.R): the ratio of the effective coverage of
# dual-AI to pyrethroid-only nets, e_d(k) / e(k), against bioassay mortality k, at one pre-intervention prevalence: the
# mean PfPR2-10 in 2000 over the population at risk in 2025 (population in 2025 times PfPR in 2000, within the 2025
# resistance map, as Fig. 5's map shares). Curves from the emulator (emulator.R) at that prevalence, for the 200
# hut-model draws of each region's nets (net_draws.R), clamped to the design and with the 8 strata averaged with equal
# weight, as curves.R; the regions' e and e_d mixed by the East's share of the population at risk in 2025 (UN M49
# Eastern and Southern Africa, and Sudan, as Fig. 5's regions), draw by draw, then the ratio: the convention of
# Fig. 5's panels over Africa. Spread over the draws, pointwise in k: the 95% band, the 10%, 25%, 75% and 90%
# quantiles, and the posterior mean. Break-even: dual-AI nets are more cost-effective where e_d / e > 1 / e*
# (pyrethroid-only nets where e > e* e_d). Where each quantile line, the mean and the band's edges cross 1 / e*:
# the 75% quantile of the ratio crosses where P(ratio > 1 / e*) = 0.25, i.e. where the 25% quantile of
# d = e - e* e_d crosses 0 (the map pinned at the 25th percentile), and vice versa.
# Writes <HUT_OUT>/fig5/ratio_quantiles.csv (k, lo95, q10, q25, q75, q90, hi95, mean, prevalence) and
# ratio_crossings.csv (quantity, value: threshold, prevalence, cross_<quantile>).
#   Rscript analysis/hut_model/simulation/ratio_panel.R   (from the repository root: reads the rasters in data/clean)
suppressMessages({ library(tidyverse); library(terra); library(mgcv) })
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "simulation/settings.R"))

# --- the mean pre-intervention prevalence over the population at risk, and the East's share of it ---------------
ir <- rast(file.path("outputs/two_stage/ir_maps/llin_effective", "ir_2025_susceptibility.tif"))
pr2000 <- rast("data/clean/pfpr_2000.tif")
pop <- c(rast("data/clean/pop_cube.tif"), rast("data/clean/pop_cube_future.tif"))
names(pop) <- str_remove(names(pop), "^pop_")
par_2025 <- mask(pop[["2025"]] * pr2000, ir)
w <- values(par_2025, mat = FALSE); p <- values(pr2000, mat = FALSE)
ok <- !is.na(w) & !is.na(p) & w > 0
prev <- sum(w[ok] * p[ok]) / sum(w[ok])
cat(sprintf("mean PfPR2-10 in 2000 over the population at risk in 2025: %.4f\n", prev))
fn <- new.env(); sys.source("R/functions.R", envir = fn)
cr <- rast("data/clean/country_raster.tif")
cname <- as.character(terra::extract(cr, which(ok))$country_name)
regions <- fn$country_region_lookup()
east <- regions$region[match(cname, regions$country_name)] %in% c("Eastern Africa", "Southern Africa") |
  cname %in% "Sudan"
east_share <- sum(w[ok][east]) / sum(w[ok])
cat(sprintf("East share of the population at risk in 2025: %.4f\n", east_share))
rm(ir, pr2000, pop, par_2025, w, p, ok)

# --- curves at that prevalence (as curves.R) --------------------------------------------------------------------
effectiveness <- new.env(); sys.source("R/net_effectiveness.R", envir = effectiveness)
e_star <- effectiveness$break_even
emulator <- readRDS(file.path(sim_dir, "emulator.rds"))
types <- c("pyr", "dual")
hut_of <- function(region) {
  hut <- read_csv(file.path(fig5_dir, paste0("net_draws_", region, ".csv")), show_col_types = FALSE)
  em <- emulator[[1]]
  map_dfr(types, function(tp) tibble(draw = hut$draw, k = hut$k, type = tp, s_n0 = hut[[paste0("s_", tp)]],
                                     q_kill = hut[[paste0("q_", tp)]], log_g = log(hut[[paste0("gamman_", tp)]]))) %>%
    mutate(s_n0 = pmin(pmax(s_n0, em$s_range[1]), em$s_range[2]),
           q_kill = pmin(pmax(q_kill, em$q_range[1]), em$q_range[2]),
           log_g = pmin(pmax(log_g, em$log_g_range[1]), em$log_g_range[2]))
}
inverse_prevalence <- function(fit, range, p) {
  f <- function(x) predict(fit, data.frame(log_eir = x)) - qlogis(p)
  if (f(range[1]) > 0 || f(range[2]) < 0) return(NA_real_)
  uniroot(f, range, tol = 1e-8)$root
}
region_curves <- function(region) {
  hut_long <- hut_of(region)
  map_dfr(strata$stratum, function(s) {
    le <- inverse_prevalence(emulator[[s]]$prevalence, emulator[[s]]$log_eir_range, prev)
    stopifnot(!is.na(le))
    a <- 1 - exp(as.vector(predict(emulator[[s]]$effect, mutate(hut_long, log_eir = le))))
    hut_long %>% select(draw, k, type) %>% mutate(a = a) %>% pivot_wider(names_from = type, values_from = a) %>%
      group_by(draw) %>% mutate(reference = pyr[near(k, 1)]) %>% ungroup() %>%
      transmute(stratum = s, draw, k, e = pyr / reference, e_d = dual / reference)
  }) %>%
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
  summarise(lo95 = quantile(ratio, 0.025), q10 = quantile(ratio, 0.1), q25 = quantile(ratio, 0.25),
            q75 = quantile(ratio, 0.75), q90 = quantile(ratio, 0.9), hi95 = quantile(ratio, 0.975),
            mean = mean(ratio), .groups = "drop")
threshold <- 1 / e_star
crossing <- function(x, y, h) {   # first k where y falls through h, by linear interpolation
  i <- which(diff(sign(y - h)) != 0)[1]
  if (is.na(i)) return(NA_real_)
  x[i] + (h - y[i]) * (x[i + 1] - x[i]) / (y[i + 1] - y[i])
}
cross <- tibble(quantile = c("q10", "q25", "q75", "q90", "mean", "lo95", "hi95")) %>%
  mutate(k = map_dbl(quantile, \(x) crossing(q$k, q[[x]], threshold)))
cat(sprintf("break-even ratio 1/e* = %.4f (e* = %.4f)\n", threshold, e_star)); print(cross)
write_csv(mutate(q, prevalence = prev), file.path(fig5_dir, "ratio_quantiles.csv"))
write_csv(bind_rows(tibble(quantity = "threshold", value = threshold), tibble(quantity = "prevalence", value = prev),
                    transmute(cross, quantity = paste0("cross_", quantile), value = k)),
          file.path(fig5_dir, "ratio_crossings.csv"))
