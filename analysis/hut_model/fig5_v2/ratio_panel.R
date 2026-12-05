# A small panel for Fig. 5 (between A and B): the ratio of effective coverage of dual-AI to pyrethroid-only nets,
# e_d(k) / e(k), against bioassay mortality k, at one pre-intervention prevalence: the mean PfPR2-10 in 2000 over the
# population at risk in 2025 (population in 2025 times PfPR in 2000, within the 2025 resistance map, as Fig. 5's map
# shares). Curves from the second design's emulator (emulator_v2.R) at that prevalence, for the 200 hut-model draws of
# f3a_splPDENL_v7 (net_draws_f3a_splPDENL_v7.csv), clamped to the design and with the 8 strata averaged with equal
# weight, as curves_v2.R. Spread over the draws: 95% band, and the 25% and 75% quantiles as lines, pointwise in k.
# Break-even: dual-AI nets are more cost-effective where e_d / e > 1 / e* (curves_v2.R: pyrethroid-only where
# e > e* e_d). Where each quantile line crosses 1 / e*, a line drops to the x axis, labelled with k. The 75% quantile
# of the ratio crosses where P(ratio > 1/e*) = 0.25, i.e. where the 25% quantile of d = e - e* e_d crosses 0 (the
# map pinned at the 25th percentile), and vice versa.
# Fifth design (emulator_v5.R; draws of s, q, gamman from make_net_draws_v5.R): the draws clamped to the design as
# curves_v5.R (s <= 0.5, q <= 0.8, half-life range). Region scalings (DRAWS = two draw sets "<East set>,<West and
# Central set>", NAME the name written): each set's strata-averaged e and e_d mixed by the East's share of the population
# at risk in 2025 (UN M49 Eastern and Southern Africa and Sudan, as Fig. 5's PBO regions), draw by draw, then the ratio:
# the convention of Fig. 5's PBO nets (curves mixed by the regions' shares of the panel's weights).
# Run from ~/Dropbox/github/ir_cube_sim_curves:
#   systemd-run --user --scope -p MemoryMax=10G Rscript <epi-impact repo>/analysis/hut_model/fig5_v2/ratio_panel.R
suppressMessages({ library(tidyverse); library(terra); library(mgcv) })
# results folder and draw set from the environment (SIM, DRAWS); defaults: the second design, f3a_splPDENL_v7
sim <- Sys.getenv("SIM", "malariasimulation_v2")
draw_sets <- strsplit(Sys.getenv("DRAWS", "f3a_splPDENL_v7"), ",")[[1]]
draw_set <- if (length(draw_sets) == 1) draw_sets else Sys.getenv("NAME")
stopifnot(length(draw_sets) %in% 1:2, nzchar(draw_set))
sim_repo <- getwd(); stopifnot(file.exists("R/fig_ento_epi_impact.R"))
# run from the sim-curves checkout: the hut-model code is in the epi-impact checkout (HUT_DIR)
if (!nzchar(Sys.getenv("HUT_DIR"))) Sys.setenv(HUT_DIR = path.expand("~/Dropbox/github/ir_cube_epi_impact/analysis/hut_model"))
source(file.path(Sys.getenv("HUT_DIR"), "paths.R"))
OUT <- file.path(HUT_OUT, "fig5_v2")
source(file.path(HUT, "mint_sim/common.R"))

# --- the mean pre-intervention prevalence over the population at risk ---------
ir <- rast(file.path("outputs/two_stage/ir_maps/llin_effective", "ir_2025_susceptibility.tif"))
pr2000 <- rast("data/clean/pfpr_2000.tif")
pop <- c(rast("data/clean/pop_cube.tif"), rast("data/clean/pop_cube_future.tif"))
names(pop) <- str_remove(names(pop), "^pop_")
par_2025 <- mask(pop[["2025"]] * pr2000, ir)
w <- values(par_2025, mat = FALSE); p <- values(pr2000, mat = FALSE)
ok <- !is.na(w) & !is.na(p) & w > 0
prev <- sum(w[ok] * p[ok]) / sum(w[ok])
cat(sprintf("mean PfPR2-10 in 2000 over the population at risk in 2025: %.4f\n", prev))
if (length(draw_sets) == 2) {   # the East's share of the population at risk in 2025 (Fig. 5's PBO regions)
  fn <- new.env(); sys.source("R/functions.R", envir = fn)
  cr <- rast("data/clean/country_raster.tif")
  cname <- as.character(terra::extract(cr, which(ok))$country_name)
  regions <- fn$country_region_lookup()
  east <- regions$region[match(cname, regions$country_name)] %in% c("Eastern Africa", "Southern Africa") | cname %in% "Sudan"
  east_share <- sum(w[ok][east]) / sum(w[ok])
  cat(sprintf("East share of the population at risk in 2025: %.4f\n", east_share))
}
rm(ir, pr2000, pop, par_2025, w, p, ok)

# --- curves at that prevalence (as curves_v2.R) --------------------------------
setwd(epi_worktree); mint <- new.env(); sys.source("R/net_effectiveness.R", envir = mint); setwd(sim_repo)
e_star <- mint$break_even
emulator <- readRDS(file.path(results_dir(sim), "emulator.rds"))
types <- c("pyr", "dual")
log_g_range <- emulator[[1]]$log_g_range
v5 <- !is.null(emulator[[1]]$s_range)   # the fifth design: s, q, gamman (curves_v5.R); else m0, gamman (curves_v2.R)
hut_of <- function(set) {
  hut <- read_csv(file.path(mint_sim_dir, "results", paste0("net_draws_", set, ".csv")), show_col_types = FALSE)
  if (v5) {
    map_dfr(types, function(tp) tibble(draw = hut$draw, k = hut$k, type = tp, s_n0 = hut[[paste0("s_", tp)]],
                                         q_kill = hut[[paste0("q_", tp)]], log_g = log(hut[[paste0("gamman_", tp)]]))) %>%
      mutate(s_n0 = pmin(pmax(s_n0, emulator[[1]]$s_range[1]), emulator[[1]]$s_range[2]),
             q_kill = pmin(pmax(q_kill, emulator[[1]]$q_range[1]), emulator[[1]]$q_range[2]),
             log_g = pmin(pmax(log_g, log_g_range[1]), log_g_range[2]))
  } else {
    map_dfr(types, function(tp) tibble(draw = hut$draw, k = hut$k, type = tp, m = hut[[paste0("m0_", tp)]],
                                         log_g = log(hut[[paste0("gamman_", tp)]]))) %>%
      mutate(m = pmin(pmax(m, 0), m_max), log_g = pmin(pmax(log_g, log_g_range[1]), log_g_range[2]))
  }
}
measure <- "pfpr_2_10_mean365"
inverse_prevalence <- function(fit, range, p) {
  f <- function(x) predict(fit, data.frame(log_eir = x)) - qlogis(p)
  if (f(range[1]) > 0 || f(range[2]) < 0) return(NA_real_)
  uniroot(f, range, tol = 1e-8)$root
}
set_curves <- function(set) {
  hut_long <- hut_of(set)
  map_dfr(strata$stratum, function(s) {
    le <- inverse_prevalence(emulator[[s]]$prevalence[[measure]], emulator[[s]]$log_eir_range, prev)
    stopifnot(!is.na(le))
    a <- 1 - exp(as.vector(predict(emulator[[s]]$effect, mutate(hut_long, log_eir = le))))
    hut_long %>% select(draw, k, type) %>% mutate(a = a) %>% pivot_wider(names_from = type, values_from = a) %>%
      group_by(draw) %>% mutate(reference = pyr[near(k, 1)]) %>% ungroup() %>%
      transmute(stratum = s, draw, k, e = pyr / reference, e_d = dual / reference)
  }) %>%
    group_by(draw, k) %>% summarise(e = mean(e), e_d = mean(e_d), .groups = "drop")
}
curves <- set_curves(draw_sets[1])
if (length(draw_sets) == 2) {   # the regions' curves mixed, draw by draw
  west <- set_curves(draw_sets[2])
  curves <- inner_join(curves, west, by = c("draw", "k"), suffix = c("", "_w")) %>%
    mutate(e = east_share * e + (1 - east_share) * e_w, e_d = east_share * e_d + (1 - east_share) * e_d_w) %>%
    select(draw, k, e, e_d)
  stopifnot(nrow(curves) == nrow(west))
}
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
# (and, for the single-map figure, the posterior mean and the 95% band's edges)
cross <- tibble(quantile = c("q10", "q25", "q75", "q90", "mean", "lo95", "hi95")) %>%
  mutate(k = map_dbl(quantile, \(x) crossing(q$k, q[[x]], threshold)))
cat(sprintf("break-even ratio 1/e* = %.4f (e* = %.4f)\n", threshold, e_star)); print(cross)
# for Fig. 5 (R/fig_ento_epi_impact.R reads these): the quantiles by k, and the break-even and crossings
res <- results_dir(sim)
write_csv(mutate(q, prevalence = prev), file.path(res, paste0("ratio_quantiles_", draw_set, ".csv")))
write_csv(bind_rows(tibble(quantity = "threshold", value = threshold), tibble(quantity = "prevalence", value = prev),
                    transmute(cross, quantity = paste0("cross_", quantile), value = k)),
          file.path(res, paste0("ratio_crossings_", draw_set, ".csv")))

# --- the panel (styled as Fig. 5 panel B) -------------------------------------
dual_ai_col <- "#AE017E"
fig <- ggplot(q, aes(k)) +
  geom_ribbon(aes(ymin = lo95, ymax = hi95), fill = "#B7CDB0", alpha = 0.6) +   # the muted green of the hut figures
  geom_line(aes(y = q25), colour = dual_ai_col, linewidth = 0.5) +
  geom_line(aes(y = q75), colour = dual_ai_col, linewidth = 0.5) +
  geom_hline(yintercept = threshold, colour = grey(0.4), linetype = 3) +
  geom_segment(data = filter(cross, str_starts(quantile, "q"), !is.na(k)), aes(x = k, xend = k, y = threshold, yend = -Inf),
               colour = grey(0.4), linetype = 2, linewidth = 0.3) +
  geom_text(data = filter(cross, str_starts(quantile, "q"), !is.na(k)), aes(x = k, y = -Inf, label = sprintf("%.0f%%", 100 * k)),
            vjust = -0.4, hjust = -0.1, size = 2.6, colour = grey(0.3)) +
  scale_x_continuous(labels = scales::percent, name = "Bioassay mortality", breaks = c(0, 0.5, 1),
                     expand = c(0, 0)) +
  scale_y_continuous(name = "Dual-AI / pyrethroid-only\neffective coverage") +
  coord_cartesian(xlim = c(0, 1), ylim = c(min(0.9, min(q$lo95)), max(q$hi95)), clip = "off") +
  theme_minimal() +
  theme(panel.grid = element_blank(),
        axis.line = element_line(colour = grey(0.3), linewidth = 0.3),
        axis.ticks = element_line(colour = grey(0.3), linewidth = 0.3),
        plot.margin = margin(5.5, 14, 5.5, 5.5))
png_file <- file.path(OUT, paste0("ratio_panel_", sim, if (v5) paste0("_", draw_set), ".png"))
ggsave(png_file, fig, width = 2.75, height = 2.3, scale = 1, dpi = 400, bg = "white")
cat("wrote", png_file, "\n")
