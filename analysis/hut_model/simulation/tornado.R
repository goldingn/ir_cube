# Sensitivity of Fig. 5's maps, one input at a time (supplement), from the saved emulator and net draws only: no new
# simulations, no refit. The baseline is Fig. 5 (R/fig_ento_epi_impact.R): each map cell takes its own region's curves
# (curves_east.rds in Eastern and Southern Africa and Sudan, curves_west.rds elsewhere); the maps' classes come from
# each cell's interval probabilities between k knots, its band of PfPR in 2000 and its region, read from Fig. 5's
# caches (temporary/fig_ento_epi_impact_draws.rds and _pbo_regions.rds).
# Items: the strata (biting on people, indoor biting, seasonality: the strata with one level only); prevalence (every
# cell at PfPR 5% or 60%); the break-even e* (0.80, 0.90, 0.855); the dual-AI product (PermaNet Dual, its nu alone:
# net_draws_<region>_permanet_dual.csv); the dual-AI net's decay as MINT's (the dual-AI net's gamman = the
# pyrethroid-only net's, same draw and k); emulator error (one N(0, RMSE^2) residual on y per stratum, prevalence
# level, hut draw and net type, the stratum's held-out RMSE of y, emulator_validation.csv; the same residuals in both
# regions; two seeds, the second in the tables only); and the resistance scalings (the East's everywhere, or West and
# Central's everywhere).
# Outcomes: the maps' class shares (% of the 2025 population at risk within the limits of transmission) of the
# averaged map (every stratum and hut-model draw a setting) and of the maps pinned at the 10th and 90th percentiles of
# the hut-model posterior of d(k) = e(k) - e* e_d(k); and k* at PfPR 30% for each region's curves. The baseline is
# checked against the shares of Fig. 5's render (class_shares.csv).
# Writes <HUT_OUT>/fig5/tornado.csv (averaged map, k*), tornado_pinned.csv (pinned maps) and tornado.png: one figure
# of three columns (10th percentile, averaged, 90th percentile), each a horizontal 100% stacked bar per item of the
# shares in the maps' five classes, left to right pyrethroid-only >= 90%, >= 75%, uncertain, dual-AI >= 75%, >= 90%,
# in the maps' colours; one row order for all three, ranked by the mean class in the averaged column
# (pyrethroid-only >= 90% = -2, >= 75% = -1, uncertain 0, dual-AI >= 75% = 1, >= 90% = 2, weighted by the shares),
# highest at the top; the baseline in its place in that ranking, in bold, with a gap either side.
#   Rscript analysis/hut_model/simulation/tornado.R   (from the repository root, after R/fig_ento_epi_impact.R)
suppressMessages({ library(tidyverse); library(mgcv); library(terra); library(ggtext) })
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "simulation/settings.R"))
emulator <- readRDS(file.path(sim_dir, "emulator.rds"))
regions <- c(east = "east", west = "west")
base <- lapply(regions, function(r) readRDS(file.path(fig5_dir, paste0("curves_", r, ".rds"))))
stopifnot(isTRUE(all.equal(base$east$levels, base$west$levels)), base$east$break_even == base$west$break_even)
levels_tab <- base$east$levels
estar0 <- base$east$break_even
sc0 <- lapply(base, function(b) select(b$stratum_curves, stratum, prevalence, draw, k, e, e_d))

# the map cells (Fig. 5's caches): interval probabilities of k between knots, band, people, within the limits of
# transmission, region
draws <- readRDS("temporary/fig_ento_epi_impact_draws.rds")$data
cells <- list(ip = (draws$below[, -1] - draws$below[, -length(draws$knots)]) / draws$n_draws,
              band = draws$cells$band, people = draws$cells$people_2025,
              in_limits = !is.na(terra::values(rast("data/clean/pfpr_water_mask.tif"), mat = FALSE)[draws$cells$cell]))
rm(draws)
east <- readRDS("temporary/fig_ento_epi_impact_pbo_regions.rds")$data$east
stopifnot(length(east) == nrow(cells$ip))

# curves from net draws (as curves.R, pyrethroid-only and dual-AI nets; clamped to the design); eps: optional
# residuals on y (stratum, prevalence, draw, type)
hut_of <- function(set) read_csv(file.path(fig5_dir, paste0("net_draws_", set, ".csv")), show_col_types = FALSE)
curves_from <- function(hut, eps = NULL) {
  em <- emulator[[1]]
  long <- map_dfr(c("pyr", "dual"), function(tp) {
    tibble(draw = hut$draw, k = hut$k, type = tp, s_n0 = hut[[paste0("s_", tp)]], q_kill = hut[[paste0("q_", tp)]],
           log_g = log(hut[[paste0("gamman_", tp)]]))
  }) %>%
    mutate(s_n0 = pmin(pmax(s_n0, em$s_range[1]), em$s_range[2]), q_kill = pmin(pmax(q_kill, em$q_range[1]), em$q_range[2]),
           log_g = pmin(pmax(log_g, em$log_g_range[1]), em$log_g_range[2]))
  levels_tab %>% pmap_dfr(function(stratum, prevalence, log_eir) {
    y <- as.vector(predict(emulator[[stratum]]$effect, mutate(long, log_eir = log_eir)))
    out <- long %>% select(draw, k, type) %>% mutate(y = y, stratum = stratum, prevalence = prevalence)
    if (!is.null(eps)) out <- out %>% left_join(eps, by = c("stratum", "prevalence", "draw", "type")) %>% mutate(y = y + eps)
    out %>% transmute(draw, k, type, a = 1 - exp(y)) %>%
      pivot_wider(names_from = type, values_from = a) %>%
      group_by(draw) %>% mutate(reference = pyr[near(k, 1)]) %>% ungroup() %>%
      transmute(stratum = stratum, prevalence = prevalence, draw, k, e = pyr / reference, e_d = dual / reference)
  })
}
hut0 <- lapply(regions, hut_of)
chk <- curves_from(hut0$east)
cat("curves_from vs saved curves (East), max |diff| e, e_d:", max(abs(chk$e - sc0$east$e)),
    max(abs(chk$e_d - sc0$east$e_d)), "\n")
stopifnot(max(abs(chk$e - sc0$east$e)) < 1e-8, max(abs(chk$e_d - sc0$east$e_d)) < 1e-8)
rm(chk)

# the maps' classes: per prevalence level the share of each k interval where d > 0 averaged over the settings (every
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
  sapply(prevalence_levels, function(p) {
    m <- sc %>% filter(near(prevalence, p)) %>% arrange(stratum, draw, k)
    D <- matrix(m$d, nrow = length(k_grid))
    rowMeans(above_share(D[-length(k_grid), , drop = FALSE], D[-1, , drop = FALSE], 0))
  })
}
class_names <- c("pyr90", "pyr75", "uncertain", "dual75", "dual90")
classes <- function(scE, scW, estar = estar0, band_prev = prevalence_levels, q = NULL) {
  col <- match(band_prev, prevalence_levels)[cells$band]
  pE <- rowSums(cells$ip * t(level_shares(scE, estar, q))[col, ])
  pW <- rowSums(cells$ip * t(level_shares(scW, estar, q))[col, ])
  p <- if_else(east, pE, pW)
  cl <- case_when(p >= 0.9 ~ "pyr90", p >= 0.75 ~ "pyr75", 1 - p >= 0.9 ~ "dual90", 1 - p >= 0.75 ~ "dual75",
                  .default = "uncertain")
  w <- cells$people * cells$in_limits
  out <- tapply(w, factor(cl, class_names), sum) / sum(w)
  out[is.na(out)] <- 0
  round(100 * out, 1)
}
kstar_30 <- function(sc, estar) {   # k* at PfPR 30%: on the strata- and draw-averaged curves, and the median over draws
  bek <- function(k, d) {             # break_even_susceptibility() of R/net_effectiveness.R
    below <- which(d < 0)
    if (length(below) == 0) return(0)
    i <- max(below); if (i == length(d)) return(1)
    k[i] + diff(k[i + 0:1]) * -d[i] / diff(d[i + 0:1])
  }
  cur <- sc %>% filter(near(prevalence, 0.3)) %>% group_by(draw, k) %>% summarise(e = mean(e), e_d = mean(e_d), .groups = "drop")
  m <- cur %>% group_by(k) %>% summarise(e = mean(e), e_d = mean(e_d), .groups = "drop")
  c(mean_curves = bek(m$k, m$e - estar * m$e_d),
    median_draws = median(cur %>% group_by(draw) %>% summarise(ks = bek(k, e - estar * e_d)) %>% pull(ks)))
}

# the items' curves
sc_decay <- lapply(hut0, function(h) curves_from(mutate(h, gamman_dual = gamman_pyr)))
sc_product <- lapply(regions, function(r) curves_from(hut_of(paste0(r, "_permanet_dual"))))
validation <- read_csv(file.path(sim_dir, "emulator_validation.csv"), show_col_types = FALSE) %>%
  filter(stratum != "all") %>% mutate(stratum = as.integer(stratum))
eps_of <- function(seed) {
  set.seed(seed)
  expand_grid(select(levels_tab, stratum, prevalence), draw = unique(hut0$east$draw), type = c("pyr", "dual")) %>%
    left_join(select(validation, stratum, y_rmse), by = "stratum") %>%
    mutate(eps = rnorm(n(), 0, y_rmse)) %>% select(-y_rmse)
}
sc_err <- lapply(c(2026, 7), function(seed) { eps <- eps_of(seed); lapply(hut0, curves_from, eps = eps) })
strata_subset <- function(column, level) lapply(sc0, function(sc) filter(sc, stratum %in% strata$stratum[strata[[column]] == level]))

item <- function(item, value, sc, estar = estar0, band_prev = prevalence_levels) {
  list(item = item, value = value, sc = sc, estar = estar, band_prev = band_prev)
}
items <- list(
  item("Baseline", "as Fig. 5", sc0),
  item("Biting on people", "high", strata_subset("biting_people", "high")),
  item("Biting on people", "low", strata_subset("biting_people", "low")),
  item("Indoor biting", "high", strata_subset("biting_indoors", "high")),
  item("Indoor biting", "low", strata_subset("biting_indoors", "low")),
  item("Seasonality", "seasonal", strata_subset("seasonality", "seasonal")),
  item("Seasonality", "perennial", strata_subset("seasonality", "perennial")),
  item("Prevalence", "every cell at PfPR 5%", sc0, band_prev = rep(0.05, 7)),
  item("Prevalence", "every cell at PfPR 60%", sc0, band_prev = rep(0.6, 7)),
  item("Break-even e*", "0.80", sc0, estar = 0.80),
  item("Break-even e*", "0.90", sc0, estar = 0.90),
  item("Break-even e*", "0.855 (use concavity, freight)", sc0, estar = 0.855),
  item("Dual-AI product", "PermaNet Dual", sc_product),
  item("Dual-AI decay", "MINT: pyrethroid-only gamman", sc_decay),
  item("Emulator error", "added (seed 1)", sc_err[[1]]),
  item("Emulator error", "added (seed 2)", sc_err[[2]]),
  item("Resistance scalings", "East everywhere", list(east = sc0$east, west = sc0$east)),
  item("Resistance scalings", "West and Central everywhere", list(east = sc0$west, west = sc0$west))
)
class_cols <- function(cl) as_tibble(as.list(cl[class_names]))
tab <- map_dfr(items, function(x) {
  kE <- kstar_30(x$sc$east, x$estar); kW <- kstar_30(x$sc$west, x$estar)
  bind_cols(tibble(item = x$item, value = x$value), class_cols(classes(x$sc$east, x$sc$west, x$estar, x$band_prev)),
            tibble(kstar30_east_mean_curves = 100 * kE[[1]], kstar30_east_median_draws = 100 * kE[[2]],
                   kstar30_west_mean_curves = 100 * kW[[1]], kstar30_west_median_draws = 100 * kW[[2]]))
})
pinned <- map_dfr(items, function(x) {
  map_dfr(c(0.1, 0.9), function(q) bind_cols(tibble(item = x$item, value = x$value, quantile = q),
                                              class_cols(classes(x$sc$east, x$sc$west, x$estar, x$band_prev, q))))
})
# the baseline against Fig. 5's render
rendered <- read_csv(file.path(fig5_dir, "class_shares.csv"), show_col_types = FALSE) %>%
  mutate(class = class_names[match(class, c("pyrethroid", "pyrethroid_probable", "uncertain", "dual_ai_probable",
                                            "dual_ai"))])
render_shares <- function(m) with(filter(rendered, map == m), setNames(100 * share, class)[class_names])
b <- unlist(tab[1, class_names])
bp <- as.matrix(pinned[pinned$item == "Baseline", class_names])
stopifnot(isTRUE(all.equal(b, render_shares("averaged"), check.attributes = FALSE, tolerance = 0.002)),
          isTRUE(all.equal(bp[1, ], render_shares("pinned_lo"), check.attributes = FALSE, tolerance = 0.002)),
          isTRUE(all.equal(bp[2, ], render_shares("pinned_hi"), check.attributes = FALSE, tolerance = 0.002)))
write_csv(tab, file.path(fig5_dir, "tornado.csv")); write_csv(pinned, file.path(fig5_dir, "tornado_pinned.csv"))
options(width = 250)
print(as.data.frame(tab), digits = 3, row.names = FALSE)
print(as.data.frame(pinned), digits = 3, row.names = FALSE)

# --- the figure ---------------------------------------------------------------------------------------------------
plot_tab <- bind_rows(
  select(tab, item, value, all_of(class_names)) %>% mutate(map = "Averaged"),
  pinned %>% mutate(map = sprintf("%.0fth percentile", 100 * quantile)) %>% select(-quantile)
) %>%
  filter(value != "added (seed 2)") %>%
  mutate(map = factor(map, c("10th percentile", "Averaged", "90th percentile")))
stopifnot(!anyNA(plot_tab$map), all(count(plot_tab, item, value)$n == 3))

# the maps' colours, computed as in R/fig_ento_epi_impact.R
pyrethroid_col <- "#56B1F7"
dual_ai_col <- "#AE017E"
band_cols <- c(pyr90 = pyrethroid_col,
               pyr75 = "#98C5F4",
               uncertain = colorRampPalette(
                 c(colorRampPalette(c(pyrethroid_col, dual_ai_col))(3)[2], "white"))(5)[4],
               dual75 = colorRampPalette(c(dual_ai_col, "white"))(3)[2],
               dual90 = dual_ai_col)
class_labels <- c(pyr90 = "Pyrethroid-only ≥90%", pyr75 = "Pyrethroid-only ≥75%",
                  uncertain = "Uncertain", dual75 = "Dual-AI ≥75%", dual90 = "Dual-AI ≥90%")
class_values <- c(pyr90 = -2, pyr75 = -1, uncertain = 0, dual75 = 1, dual90 = 2)

labels <- tribble(
  ~item, ~value, ~label,
  "Baseline", "as Fig. 5", "Baseline",
  "Biting on people", "low", "Biting on people: low",
  "Biting on people", "high", "Biting on people: high",
  "Indoor biting", "low", "Indoor biting: low",
  "Indoor biting", "high", "Indoor biting: high",
  "Seasonality", "seasonal", "Seasonality: seasonal",
  "Seasonality", "perennial", "Seasonality: perennial",
  "Prevalence", "every cell at PfPR 5%", "Prevalence: all at PfPR 5%",
  "Prevalence", "every cell at PfPR 60%", "Prevalence: all at PfPR 60%",
  "Break-even e*", "0.80", "Break-even e*: 0.80",
  "Break-even e*", "0.855 (use concavity, freight)", "Break-even e*: 0.855",
  "Break-even e*", "0.90", "Break-even e*: 0.90",
  "Dual-AI product", "PermaNet Dual", "Dual-AI product: PermaNet Dual",
  "Dual-AI decay", "MINT: pyrethroid-only gamman", "Dual-AI decay: MINT convention",
  "Emulator error", "added (seed 1)", "Emulator error: added",
  "Resistance scalings", "East everywhere", "Resistance scalings: East everywhere",
  "Resistance scalings", "West and Central everywhere", "Resistance scalings: West/Central everywhere"
)

# the rows ranked by the mean class in the averaged column; y with the baseline at 0 and a gap of half a row either
# side
long <- plot_tab %>%
  pivot_longer(all_of(class_names), names_to = "class", values_to = "share")
rows <- long %>%
  filter(map == "Averaged") %>%
  group_by(item, value) %>%
  summarise(score = sum(share * class_values[class]) / 100, .groups = "drop") %>%
  left_join(labels, by = c("item", "value")) %>%
  arrange(desc(score)) %>%
  mutate(r = seq_len(n()), rb = r[item == "Baseline"],
         y = case_when(r < rb ~ rb - r + 0.5, r > rb ~ rb - r - 0.5, TRUE ~ 0),
         side = if_else(item == "Baseline", "baseline", "other"))
stopifnot(!anyNA(rows$label))
cat("rows from the top (mean class, averaged map):\n")
print(as.data.frame(select(rows, label, score)), digits = 3, row.names = FALSE)

plot_data <- long %>%
  left_join(select(rows, item, value, y), by = c("item", "value")) %>%
  mutate(class = factor(class, rev(names(band_cols))),
         share = share / 100)
stopifnot(!anyNA(plot_data$y))

fig <- ggplot(plot_data, aes(x = share, y = y, fill = class)) +
  geom_col(orientation = "y", width = 0.75, position = position_fill()) +
  facet_wrap(~ map, nrow = 1) +
  scale_fill_manual(values = band_cols, labels = class_labels,
                    breaks = names(band_cols), name = NULL) +
  scale_x_continuous(labels = scales::percent, breaks = c(0, 0.5, 1), expand = c(0, 0)) +
  scale_y_continuous(breaks = rows$y,
                     labels = if_else(rows$side == "baseline", paste0("**", rows$label, "**"), rows$label),
                     expand = expansion(add = 0.5)) +
  labs(x = "Population at risk", y = NULL) +
  theme_minimal(base_size = 9) +
  theme(panel.grid = element_blank(),
        axis.text.y.left = element_markdown(colour = "black"),
        strip.text = element_text(size = 9),
        panel.spacing.x = unit(0.8, "cm"),
        legend.position = "bottom",
        legend.text = element_text(size = 7),
        legend.key.size = unit(0.35, "cm"),
        plot.margin = margin(5.5, 14, 5.5, 5.5)) +
  guides(fill = guide_legend(nrow = 1))
file <- file.path(fig5_dir, "tornado.png")
ggsave(file, fig, width = 7, height = 4.6, dpi = 300, bg = "white")
cat("wrote", file, "\n")
