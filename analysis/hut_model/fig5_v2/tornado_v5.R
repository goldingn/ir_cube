# Tornado screen of Fig. 5's maps (supplement), one input at a time, on the fifth design (malariasimulation_v5;
# emulator_v5.R) with the final hut model f3a_splPDENL_v7_feedfin: the baseline is Fig. 5's regions model
# (R/fig_ento_epi_impact.R, sim_malariasimulation_v5): each cell's map from its own region's net draws, the East's
# resistance scalings (draw set f3a_splPDENL_v7_feedfin_E) in Eastern and Southern Africa and Sudan, West and Central's
# (_WC) elsewhere. From the saved emulator and draws only: no new simulations, no refit. As tornado.R (third design;
# dual_ai/fig5_v2/tornado.R with dual_ai/review_bias/engine.R) otherwise: panel C's classes from each cell's interval
# probabilities between k knots (review_bias/panelC_cells.rds, extracted from Fig. 5's draws cache), the cell's band of
# PfPR in 2000 and its region (Fig. 5's cache temporary/fig_ento_epi_impact_pbo_regions.rds).
# Items: the baseline; strata subsets (biting on people, indoor biting, seasonality); prevalence (every cell at PfPR 5%
# or 60%); break-even e* (0.80, 0.90, 0.855); dual-AI product PermaNet Dual (its nu alone; net draws
# _dual_PermaNetDual, make_net_draws_v5.R DUAL_PRODUCT); dual-AI decay as MINT (the dual-AI net's gamman = the
# pyrethroid-only net's, same draw and k); emulator error (one N(0, RMSE^2) residual on y per stratum, prevalence level,
# hut draw and net type, the stratum's held-out RMSE of y, emulator_validation.csv; the same residuals in both regions'
# sets; two seeds); and the resistance scalings: the East's everywhere, or West and Central's everywhere. Not
# recomputable here: net retention (1.8 y, 3.5 y), which needs simulations at those retentions.
# Outcomes: panel C class shares (% of the 2025 population at risk within the limits of transmission) of the averaged
# map (every stratum and draw a setting; tornado_v5.csv) and of the maps pinned at the 10th and 90th percentiles of the
# hut-model posterior of d(k) = e(k) - e* e_d(k) (tornado_pinned_v5.csv); and k* at PfPR 30% for each region's curves.
# Then the agreed figures tornado_pinned_v5.png and tornado3_v5.png (tornado_pinned_plot.R, tornado3_plot.R,
# TORNADO_TAG=_v5).
# Run from ~/Dropbox/github/ir_cube_sim_curves (Fig. 5's caches):
#   systemd-run --user --scope -p MemoryMax=8G -p CPUQuota=400% Rscript <epi-impact repo>/analysis/hut_model/fig5_v2/tornado_v5.R
suppressMessages({ library(tidyverse); library(mgcv) })
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
source(file.path(HUT, "mint_sim/common.R"))
OUT2 <- file.path(HUT_OUT, "fig5_v2")
sim <- "malariasimulation_v5"; fit <- "f3a_splPDENL_v7_feedfin"
emulator <- readRDS(file.path(results_dir(sim), "emulator.rds"))
base <- lapply(c(E = "E", WC = "WC"), function(r) readRDS(file.path(results_dir(sim), paste0("curves_", fit, "_", r, ".rds"))))
stopifnot(isTRUE(all.equal(base$E$levels, base$WC$levels)), base$E$break_even == base$WC$break_even)
levels_tab <- base$E$levels
estar0 <- base$E$break_even
mint_prev <- c(0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6)
cells <- readRDS(file.path(HUT_OUT, "review_bias/panelC_cells.rds"))
east <- readRDS("temporary/fig_ento_epi_impact_pbo_regions.rds")$data$east
stopifnot(length(east) == nrow(cells$ip))
sc0 <- lapply(base, function(b) select(b$stratum_curves, stratum, prevalence, draw, k, e, e_d))

# curves from net draws (as curves_v5.R, pyrethroid-only and dual-AI nets; clamped to the design); eps: optional
# residuals on y (stratum, prevalence, draw, type)
hut_of <- function(set) read_csv(file.path(mint_sim_dir, "results", paste0("net_draws_", set, ".csv")), show_col_types = FALSE)
curves_from <- function(hut, eps = NULL) {
  em <- emulator[[1]]
  long <- map_dfr(c("pyr", "dual"), function(tp) {
    tibble(draw = hut$draw, k = hut$k, type = tp, s_n0 = hut[[paste0("s_", tp)]], q_kill = hut[[paste0("q_", tp)]],
           log_g = log(hut[[paste0("gamman_", tp)]]))
  }) %>%
    mutate(s_n0 = pmin(pmax(s_n0, em$s_range[1]), em$s_range[2]), q_kill = pmin(pmax(q_kill, em$q_range[1]), em$q_range[2]),
           log_g = pmin(pmax(log_g, em$log_g_range[1]), em$log_g_range[2]))
  levels_tab %>% filter(!is.na(log_eir)) %>% pmap_dfr(function(stratum, prevalence, log_eir) {
    y <- as.vector(predict(emulator[[stratum]]$effect, mutate(long, log_eir = log_eir)))
    out <- long %>% select(draw, k, type) %>% mutate(y = y, stratum = stratum, prevalence = prevalence)
    if (!is.null(eps)) out <- out %>% left_join(eps, by = c("stratum", "prevalence", "draw", "type")) %>% mutate(y = y + eps)
    out %>% transmute(draw, k, type, a = 1 - exp(y)) %>%
      pivot_wider(names_from = type, values_from = a) %>%
      group_by(draw) %>% mutate(reference = pyr[near(k, 1)]) %>% ungroup() %>%
      transmute(stratum = stratum, prevalence = prevalence, draw, k, e = pyr / reference, e_d = dual / reference)
  })
}
hut0 <- lapply(c(E = "E", WC = "WC"), function(r) hut_of(paste0(fit, "_", r)))
chk <- curves_from(hut0$E)
cat("curves_from vs saved curves (East set), max |diff| e, e_d:", max(abs(chk$e - sc0$E$e)), max(abs(chk$e_d - sc0$E$e_d)), "\n")
stopifnot(max(abs(chk$e - sc0$E$e)) < 1e-8, max(abs(chk$e_d - sc0$E$e_d)) < 1e-8)
rm(chk)

# panel C classes: per prevalence level the share of each k interval where d > 0 averaged over the settings (every
# stratum and draw; or, pinned, the q-quantile of d over draws per stratum), per cell its band's level, each cell its
# region's curves
above_share <- function(e0, e1, e_star) {
  share <- (pmax(e0, e1) - e_star) / abs(e1 - e0)
  share[e0 == e1] <- (e0 > e_star)[e0 == e1]
  pmin(pmax(share, 0), 1)
}
level_shares <- function(sc, estar, q = NULL) {
  sc <- mutate(sc, d = e - estar * e_d)
  if (!is.null(q)) sc <- sc %>% group_by(prevalence, stratum, k) %>% summarise(d = quantile(d, q), .groups = "drop") %>% mutate(draw = 0)
  sapply(mint_prev, function(p) {
    m <- sc %>% filter(near(prevalence, p)) %>% arrange(stratum, draw, k)
    D <- matrix(m$d, nrow = 101)
    rowMeans(above_share(D[-101, , drop = FALSE], D[-1, , drop = FALSE], 0))
  })
}
classes <- function(scE, scW, estar = estar0, band_prev = mint_prev, q = NULL) {
  col <- match(band_prev, mint_prev)[cells$band]
  pE <- rowSums(cells$ip * t(level_shares(scE, estar, q))[col, ])
  pW <- rowSums(cells$ip * t(level_shares(scW, estar, q))[col, ])
  p <- if_else(east, pE, pW)
  cl <- case_when(p >= 0.9 ~ "pyr90", p >= 0.75 ~ "pyr75", 1 - p >= 0.9 ~ "dual90", 1 - p >= 0.75 ~ "dual75",
                  .default = "uncertain")
  w <- cells$people * cells$in_limits
  out <- tapply(w, factor(cl, c("pyr90", "pyr75", "uncertain", "dual75", "dual90")), sum) / sum(w)
  out[is.na(out)] <- 0
  round(100 * out, 1)
}
bek <- function(susceptibility, difference) {   # break_even_susceptibility() of R/net_effectiveness.R
  below <- which(difference < 0)
  if (length(below) == 0) return(0)
  i <- max(below); if (i == length(difference)) return(1)
  susceptibility[i] + diff(susceptibility[i + 0:1]) * -difference[i] / diff(difference[i + 0:1])
}
kstar_30 <- function(sc, estar) {   # k* at PfPR 30%: on the strata- and draw-averaged curves, and the median over draws
  cur <- sc %>% filter(near(prevalence, 0.3)) %>% group_by(draw, k) %>% summarise(e = mean(e), e_d = mean(e_d), .groups = "drop")
  m <- cur %>% group_by(k) %>% summarise(e = mean(e), e_d = mean(e_d), .groups = "drop")
  c(mean_curves = bek(m$k, m$e - estar * m$e_d),
    median_draws = median(cur %>% group_by(draw) %>% summarise(ks = bek(k, e - estar * e_d)) %>% pull(ks)))
}

# the variants' curves
sc_a <- lapply(hut0, function(h) curves_from(mutate(h, gamman_dual = gamman_pyr)))
sc_pnd <- lapply(c(E = "E", WC = "WC"), function(r) curves_from(hut_of(paste0(fit, "_", r, "_dual_PermaNetDual"))))
validation <- read_csv(file.path(results_dir(sim), "emulator_validation.csv"), show_col_types = FALSE) %>%
  filter(stratum != "all") %>% mutate(stratum = as.integer(stratum))
eps_of <- function(seed) {
  set.seed(seed)
  expand_grid(levels_tab %>% filter(!is.na(log_eir)) %>% select(stratum, prevalence), draw = unique(hut0$E$draw),
              type = c("pyr", "dual")) %>%
    left_join(select(validation, stratum, y_rmse), by = "stratum") %>%
    mutate(eps = rnorm(n(), 0, y_rmse)) %>% select(-y_rmse)
}
sc_err <- lapply(c(2026, 7), function(seed) { eps <- eps_of(seed); lapply(hut0, curves_from, eps = eps) })
strata_subset <- function(column, level) lapply(sc0, function(sc) filter(sc, stratum %in% strata$stratum[strata[[column]] == level]))

scenario <- function(item, value, sc, estar = estar0, band_prev = mint_prev) {
  list(item = item, value = value, sc = sc, estar = estar, band_prev = band_prev)
}
scenarios <- list(
  scenario("Baseline", "as Fig. 5", sc0),
  scenario("Biting on people", "high", strata_subset("biting_people", "high")),
  scenario("Biting on people", "low", strata_subset("biting_people", "low")),
  scenario("Indoor biting", "high", strata_subset("biting_indoors", "high")),
  scenario("Indoor biting", "low", strata_subset("biting_indoors", "low")),
  scenario("Seasonality", "seasonal", strata_subset("seasonality", "seasonal")),
  scenario("Seasonality", "perennial", strata_subset("seasonality", "perennial")),
  scenario("Prevalence", "every cell at PfPR 5%", sc0, band_prev = rep(0.05, 7)),
  scenario("Prevalence", "every cell at PfPR 60%", sc0, band_prev = rep(0.6, 7)),
  scenario("Break-even e*", "0.80", sc0, estar = 0.80),
  scenario("Break-even e*", "0.90", sc0, estar = 0.90),
  scenario("Break-even e*", "0.855 (use concavity, freight)", sc0, estar = 0.855),
  scenario("Dual-AI product", "PermaNet Dual", sc_pnd),
  scenario("Dual-AI decay", "MINT: pyrethroid-only gamman", sc_a),
  scenario("Emulator error", "added (seed 1)", sc_err[[1]]),
  scenario("Emulator error", "added (seed 2)", sc_err[[2]]),
  scenario("Resistance scalings", "East everywhere", list(E = sc0$E, WC = sc0$E)),
  scenario("Resistance scalings", "West and Central everywhere", list(E = sc0$WC, WC = sc0$WC))
)
class_cols <- function(cl) tibble(pyr90 = cl[["pyr90"]], pyr75 = cl[["pyr75"]], uncertain = cl[["uncertain"]],
                                  dual75 = cl[["dual75"]], dual90 = cl[["dual90"]])
tab <- map_dfr(scenarios, function(x) {
  kE <- kstar_30(x$sc$E, x$estar); kW <- kstar_30(x$sc$WC, x$estar)
  bind_cols(tibble(item = x$item, value = x$value), class_cols(classes(x$sc$E, x$sc$WC, x$estar, x$band_prev)),
            tibble(kstar30_east_mean_curves = 100 * kE[[1]], kstar30_east_median_draws = 100 * kE[[2]],
                   kstar30_west_mean_curves = 100 * kW[[1]], kstar30_west_median_draws = 100 * kW[[2]]))
})
pinned <- map_dfr(scenarios, function(x) {
  map_dfr(c(0.1, 0.9), function(q) bind_cols(tibble(item = x$item, value = x$value, quantile = q),
                                              class_cols(classes(x$sc$E, x$sc$WC, x$estar, x$band_prev, q))))
})
# the baseline against Fig. 5's render (fig5_render_v5regions.log: sim_malariasimulation_v5_draws, _pinned_lo, _pinned_hi)
b <- unlist(tab[1, c("pyr90", "pyr75", "uncertain", "dual75", "dual90")])
bp <- as.matrix(pinned[pinned$item == "Baseline", c("pyr90", "pyr75", "uncertain", "dual75", "dual90")])
print(b); print(bp)
# (RENDER_LOG: the render's log, as run_fig5_v5.sh writes it; class shares read from its "<model>, <class>: share x" lines)
rl <- readLines(Sys.getenv("RENDER_LOG", file.path(HUT_OUT, "fig5_v2", "fig5_render_v5regions.log")))
rshare <- function(m) { x <- str_match(rl, paste0("^", m, ", (\\w+): share ([0-9.]+)$")); x <- x[!is.na(x[, 1]), , drop = FALSE]
  v <- setNames(as.numeric(x[, 3]), x[, 2])[c("pyrethroid", "pyrethroid_probable", "uncertain", "dual_ai_probable", "dual_ai")]
  replace(v, is.na(v), 0) }
stopifnot(isTRUE(all.equal(b, rshare("sim_malariasimulation_v5_draws"), check.attributes = FALSE, tolerance = 0.002)),
          isTRUE(all.equal(bp[1, ], rshare("sim_malariasimulation_v5_pinned_lo"), check.attributes = FALSE, tolerance = 0.002)),
          isTRUE(all.equal(bp[2, ], rshare("sim_malariasimulation_v5_pinned_hi"), check.attributes = FALSE, tolerance = 0.002)))
write_csv(tab, file.path(OUT2, "tornado_v5.csv")); write_csv(pinned, file.path(OUT2, "tornado_pinned_v5.csv"))
options(width = 250)
print(as.data.frame(tab), digits = 3, row.names = FALSE)
print(as.data.frame(pinned), digits = 3, row.names = FALSE)

Sys.setenv(TORNADO_TAG = "_v5")
source(file.path(HUT, "fig5_v2/tornado_pinned_plot.R"), local = new.env())
source(file.path(HUT, "fig5_v2/tornado3_plot.R"), local = new.env())
