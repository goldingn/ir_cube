# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# Superseded by tornado_v5.R (fifth design) and its plot scripts.
# Tornado screen of Fig. 5 panel C (supplement), one input at a time, from
# the saved emulators only (no new simulations, no hut-model refit), on the
# main design: the third (malariasimulation_v3, net retention half-life 2.5 y,
# kappa 20; draw set f3a_splPDENL_v7_r25, gamman fitted to the net's killing
# above background with those retention weights; decay.R 2.5 20,
# DECAY_FIT=net). Uses the review's engine (review_bias/engine.R: emulator ->
# curves -> k* and panel C classes, as curves_v2.R and fig_ento_epi_impact.R),
# its baseline objects replaced here by the third design's, and the review's
# decay_variant.R (decay.R, DECAY_FIT=net, with switches), its retention
# weights replaced here by the third design's; both files read-only.
# Outcomes: panel C class shares, draws version (% of the 2025 population at
# risk within the limits of transmission), and k* at PfPR 30% (on the strata-
# and draw-averaged curves, as Fig. 5 prints it; and the median over draws).
# Writes tornado.csv and tornado.png here; and for the maps pinned at the
# 10th and 90th percentiles (the main figure's), tornado_pinned.csv and
# tornado_pinned.png; and the three columns together, tornado3.png.
OUT2 <- "/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/fig5_v2"
source("/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/review_bias/engine.R")
suppressMessages(library(patchwork))

# the third design's emulator, curves and hut draws in place of the engine's
# (second design's)
emulator <- readRDS(file.path(R, "malariasimulation_v3/emulator.rds"))
base_cv <- readRDS(file.path(R, "malariasimulation_v3/curves_f3a_splPDENL_v7_r25.rds"))
stopifnot(base_cv$draw_set == "f3a_splPDENL_v7_r25", base_cv$simulator == "malariasimulation_v3")
levels_tab <- base_cv$levels
estar0 <- base_cv$break_even
lg_rng <- emulator[[1]]$log_g_range
base_hut <- read_csv(base_cv$draw_file, show_col_types = FALSE) %>%
  transmute(draw, k, m_pyr = m0_pyr, g_pyr = gamman_pyr, m_dual = m0_dual, g_dual = gamman_dual)
sc0 <- base_cv$stratum_curves %>% select(stratum, prevalence, draw, k, e, e_d)
sc_check <- curves_from(base_hut)
cat("engine vs saved curves, max |diff| e, e_d:", max(abs(sc_check$e - sc0$e)),
    max(abs(sc_check$e_d - sc0$e_d)), "\n")
rm(sc_check)

# dual-AI decay, MINT's convention: dual-AI gamman = pyrethroid-only's (same draw and k, killing fit)
sc_a <- curves_from(mutate(base_hut, g_dual = g_pyr))

# dual-AI product PermaNet Dual: its nu (hut fit) for the dual-AI net, the decay refitted to killing above
# background (decay_variant(), DECAY_FIT=net)
source(file.path(OUT, "decay_variant.R"))
# the third design's retention weights (decay.R 2.5 20): MITN compact sigmoid,
# half-life 2.5 y, kappa 20, trapezoid weights on t_y
w <- local({
  kap <- 20; l <- 2.5 / sqrt(log(2) / (kap + log(2)))
  S <- function(t) { u <- pmin(t / l, 1); ifelse(u >= 1, 0, exp(kap * (1 - 1 / (1 - u^2)))) }
  x <- c(0.5, rep(1, nt - 2), 0.5) * S(t_y); x / sum(x)
})
v0 <- decay_variant()
chk <- inner_join(v0, base_hut, by = c("draw", "k"), suffix = c("", ".b"))
cat("decay_variant vs net draws, max |diff| m_pyr, m_dual; max rel diff g_pyr, g_dual:",
    max(abs(chk$m_pyr - chk$m_pyr.b)), max(abs(chk$m_dual - chk$m_dual.b)),
    max(abs(chk$g_pyr / chk$g_pyr.b - 1)), max(abs(chk$g_dual / chk$g_dual.b - 1)), "\n")
v_pnd <- decay_variant(dual_product = "PermaNet Dual")
cat("PermaNet Dual vs IG2 (medians at k = 0.5): m0", median(v_pnd$m_dual[v_pnd$k == 0.5]),
    median(v0$m_dual[v0$k == 0.5]), "; half-life (y)", median(v_pnd$g_dual[v_pnd$k == 0.5]) * log(2) / 365,
    median(v0$g_dual[v0$k == 0.5]) * log(2) / 365, "\n")
sc_pnd <- curves_from(v_pnd)

# net retention: the second design (half-life 1.78 y, Tan et al.; draw set
# f3a_splPDENL_v7) and the fourth (3.5 y; f3a_splPDENL_v7_r35), their own
# emulators' saved curves
retention_curves <- function(folder, draw_set) {
  cv <- readRDS(file.path(R, folder, paste0("curves_", draw_set, ".rds")))
  stopifnot(cv$draw_set == draw_set, cv$simulator == folder, isTRUE(all.equal(cv$break_even, estar0)),
            isTRUE(all.equal(cv$levels, levels_tab)))
  cv$stratum_curves %>% select(stratum, prevalence, draw, k, e, e_d)
}
sc_r18 <- retention_curves("malariasimulation_v2", "f3a_splPDENL_v7")
sc_r35 <- retention_curves("malariasimulation_v4", "f3a_splPDENL_v7_r35")

# emulator error: each setting (stratum, prevalence level, hut draw) and net
# type gets one residual on y = log(cases with nets / without), N(0, the
# stratum's held-out RMSE of y: emulator_validation.csv), the same at every k
# (the pyrethroid-only net's also in its reference at k = 1); pyrethroid-only
# and dual-AI residuals independent
validation <- read_csv(file.path(R, "malariasimulation_v3/emulator_validation.csv"),
                       show_col_types = FALSE) %>% filter(stratum != "all") %>%
  mutate(stratum = as.integer(stratum))
curves_with_error <- function(hut, seed) {
  set.seed(seed)
  long <- bind_rows(tibble(draw = hut$draw, k = hut$k, type = "pyr", m = hut$m_pyr, log_g = log(hut$g_pyr)),
                    tibble(draw = hut$draw, k = hut$k, type = "dual", m = hut$m_dual, log_g = log(hut$g_dual))) %>%
    mutate(m = pmin(pmax(m, 0), m_max), log_g = pmin(pmax(log_g, lg_rng[1]), lg_rng[2]))
  draws <- unique(long$draw)
  levels_tab %>% filter(!is.na(log_eir)) %>% pmap_dfr(function(stratum, prevalence, log_eir) {
    sd_y <- validation$y_rmse[validation$stratum == stratum]
    eps <- tibble(draw = rep(draws, 2), type = rep(c("pyr", "dual"), each = length(draws)),
                  eps = rnorm(2 * length(draws), 0, sd_y))
    y <- as.vector(predict(emulator[[stratum]]$effect, mutate(long, log_eir = log_eir)))
    long %>% select(draw, k, type) %>% mutate(y = y) %>% left_join(eps, by = c("draw", "type")) %>%
      transmute(draw, k, type, a = 1 - exp(y + eps)) %>%
      pivot_wider(names_from = type, values_from = a) %>%
      group_by(draw) %>% mutate(reference = pyr[near(k, 1)]) %>% ungroup() %>%
      transmute(stratum = stratum, prevalence = prevalence, draw, k, e = pyr / reference, e_d = dual / reference)
  })
}
sc_err <- curves_with_error(base_hut, 2026)
sc_err2 <- curves_with_error(base_hut, 7)   # a second seed, for the Monte Carlo error

# the scenarios: item, value, curves, e*, prevalence bands' levels, the level
# of k*, and whether the row is a marked point
strata_subset <- function(column, level) {
  filter(sc0, stratum %in% strata$stratum[strata[[column]] == level])
}
scenario <- function(item, value, sc, estar = estar0, band_prev = mint_prev, kstar_prev = 0.3,
                     marked = FALSE) {
  list(item = item, value = value, sc = sc, estar = estar, band_prev = band_prev, kstar_prev = kstar_prev,
       marked = marked)
}
scenarios <- list(
  scenario("Baseline", "as Fig. 5", sc0),
  scenario("Biting on people", "high", strata_subset("biting_people", "high")),
  scenario("Biting on people", "low", strata_subset("biting_people", "low")),
  scenario("Indoor biting", "high", strata_subset("biting_indoors", "high")),
  scenario("Indoor biting", "low", strata_subset("biting_indoors", "low")),
  scenario("Seasonality", "seasonal", strata_subset("seasonality", "seasonal")),
  scenario("Seasonality", "perennial", strata_subset("seasonality", "perennial")),
  scenario("Prevalence", "every cell at PfPR 5%", sc0, band_prev = rep(0.05, 7), kstar_prev = 0.05),
  scenario("Prevalence", "every cell at PfPR 60%", sc0, band_prev = rep(0.6, 7), kstar_prev = 0.6),
  scenario("Break-even e*", "0.80", sc0, estar = 0.80),
  scenario("Break-even e*", "0.90", sc0, estar = 0.90),
  scenario("Break-even e*", "0.855 (use concavity, freight)", sc0, estar = 0.855, marked = TRUE),
  scenario("Dual-AI product", "PermaNet Dual", sc_pnd),
  scenario("Dual-AI decay", "MINT: pyrethroid-only gamman", sc_a),
  scenario("Net retention", "half-life 1.8 y", sc_r18),
  scenario("Net retention", "half-life 3.5 y", sc_r35),
  scenario("Emulator error", "added (seed 1)", sc_err),
  scenario("Emulator error", "added (seed 2)", sc_err2)
)

# one row per scenario: classes (draws version) and k* at PfPR 30% (or at the
# level kstar_prev)
row_of <- function(x) {
  cl <- classes(x$sc, x$estar, TRUE, x$band_prev)
  ks <- kstar_tab(x$sc, x$estar) %>% filter(near(prevalence, x$kstar_prev))
  tibble(item = x$item, value = x$value, marked = x$marked,
         pyr90 = cl[["pyr90"]], pyr75 = cl[["pyr75"]], uncertain = cl[["uncertain"]],
         dual75 = cl[["dual75"]], dual90 = cl[["dual90"]],
         kstar_prev = 100 * x$kstar_prev, kstar_mean_curves = 100 * ks$kmean, kstar_median_draws = 100 * ks$med)
}
rows <- lapply(scenarios, row_of)

# the classes of the maps pinned at quantile q of the hut-model posterior, as
# Fig. 5's _pinned_ maps: per setting (stratum, prevalence level) the q-quantile
# over the hut draws of d(k) = e(k) - e* e_d(k), pointwise in k, then the
# classes from it as one curve per stratum
pinned_quantiles <- c(0.1, 0.9)
pinned_row_of <- function(x, q) {
  pinned <- x$sc %>%
    group_by(stratum, prevalence, k) %>%
    summarise(e = quantile(e - x$estar * e_d, q), .groups = "drop") %>%
    mutate(e_d = 0, draw = 0)
  cl <- classes(pinned, x$estar, TRUE, x$band_prev)
  tibble(item = x$item, value = x$value, quantile = q,
         pyr90 = cl[["pyr90"]], pyr75 = cl[["pyr75"]], uncertain = cl[["uncertain"]],
         dual75 = cl[["dual75"]], dual90 = cl[["dual90"]])
}
pinned <- bind_rows(lapply(scenarios, function(x) {
  bind_rows(lapply(pinned_quantiles, function(q) pinned_row_of(x, q)))
}))
write_csv(pinned, file.path(OUT2, "tornado_pinned.csv"))
print(as.data.frame(pinned), digits = 3, row.names = FALSE)
# the baseline rows against the main Fig. 5's maps (its render's printed
# class shares, 5 Dec): pinned at the 10th percentile and the 90th
pinned_base <- pinned %>% filter(item == "Baseline") %>% arrange(quantile) %>%
  select(pyr90, pyr75, uncertain, dual75, dual90)
stopifnot(isTRUE(all.equal(unlist(pinned_base[1, ]), c(5.9, 5.7, 47.7, 23.2, 17.4), check.attributes = FALSE)),
          isTRUE(all.equal(unlist(pinned_base[2, ]), c(100, 0, 0, 0, 0), check.attributes = FALSE)))
source(file.path(OUT2, "tornado_pinned_plot.R"), local = new.env())

tab <- bind_rows(rows) %>%
  mutate(pyr_at_75 = pyr90 + pyr75, dual_at_75 = dual75 + dual90)
base <- tab[1, ]
# against the main Fig. 5's averaged map (its render's printed class shares)
stopifnot(isTRUE(all.equal(c(base$pyr90, base$pyr75, base$uncertain, base$dual75, base$dual90),
                           c(14.2, 32.6, 53.2, 0, 0))))
tab <- tab %>% mutate(shift_pyr_at_75 = pyr_at_75 - base$pyr_at_75,
                      shift_dual_at_75 = dual_at_75 - base$dual_at_75)
write_csv(tab, file.path(OUT2, "tornado.csv"))
options(width = 250)
print(as.data.frame(tab), digits = 3, row.names = FALSE)

# the plot (tornado_plot.R, from tornado.csv)
source(file.path(OUT2, "tornado_plot.R"))

# the three-column figure (averaged map and the two pinned maps; tornado3_plot.R,
# from tornado.csv and tornado_pinned.csv)
source(file.path(OUT2, "tornado3_plot.R"), local = new.env())
