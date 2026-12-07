# Sensitivity of Fig. 5's maps, one input at a time (supplement), from the saved emulator and net draws only: no new
# simulations, no refit. The baseline is Fig. 5 (R/fig_ento_epi_impact.R): each map cell takes its own region's curves
# (curves_east.rds in Eastern and Southern Africa and Sudan, curves_west.rds elsewhere); the maps' classes come from
# each cell's interval probabilities between k knots, its band of PfPR in 2000 and its region, read from Fig. 5's
# caches (temporary/fig_ento_epi_impact_draws.rds and _regions.rds).
# Items: the strata (biting on people, indoor biting, seasonality: the strata with one level only); prevalence (every
# cell at PfPR 5% or 60%); the break-even e* (0.80, 0.90, 0.855); the dual-AI product (PermaNet Dual, its nu alone:
# net_draws_<region>_permanet_dual.csv); the dual-AI net's decay as Churcher et al. (2024)'s (the dual-AI net's
# gamman = their pyrethroid-pyrrole net's at the same bioassay mortality k, every draw: data/churcher2024/, appendix 5;
# its other inputs, rnm included, unchanged); the nets as Churcher et al. (2024)'s (both net types at the switch take
# their published dn0, rn0 and gamman at the same bioassay mortality, appendices 3 and 5 of data/churcher2024/, and
# their rnm 0.24; the same in both regions and for every hut draw; the history's nets unchanged); emulator error (one
# N(0, RMSE^2) residual on y per stratum, prevalence level, hut draw and net type, the stratum's held-out RMSE of y,
# emulator_validation.csv; the same residuals in both regions); and the resistance scalings (the East's everywhere,
# or West and Central's everywhere).
# Outcomes: the maps' class shares (% of the 2025 population at risk within the limits of transmission) of the
# averaged map, "Marginal" in the figure (every stratum and hut-model draw a setting), and of the maps pinned at the
# 2.5th and 97.5th percentiles of the hut-model posterior of d(k) = e(k) - e* e_d(k). The baseline is checked against
# the shares of Fig. 5's render (<HUT_OUT>/fig5/class_shares.csv).
# Writes outputs/epi_impact/tornado.csv (averaged map, k*) and tornado_pinned.csv (pinned maps), the dual-AI decay
# and Churcher et al. nets items' curves for their maps (sensitivity_maps.R) to <HUT_OUT>/fig5/curves_dual_decay.rds
# and curves_churcher_nets.rds, and figures/epi_impact/tornado.png: one figure of three columns (marginal, 2.5th
# percentile, 97.5th percentile), each a horizontal 100% stacked bar per item of the shares in the maps' five
# classes, left to right pyrethroid-only >= 90%, >= 75%, uncertain, dual-AI >= 75%, >= 90%, in the maps' colours,
# washed out (blended 35% towards white) in the percentile columns as the bound rows of the hut-model net-composition
# figures; one row order for all three, ranked by the mean class in the marginal column (pyrethroid-only >= 90% = -2,
# >= 75% = -1, uncertain 0, dual-AI >= 75% = 1, >= 90% = 2, weighted by the shares), highest at the top; the baseline
# in its place in that ranking, in bold, its bar taller than the others', with a gap either side.
#   Rscript analysis/hut_model/simulation/tornado.R   (from the repository root, after R/fig_ento_epi_impact.R)
suppressMessages({ library(tidyverse); library(mgcv); library(terra); library(ggtext) })
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "simulation/settings.R"))
source(file.path(HUT, "simulation/emulator_curves.R"))
source("R/net_effectiveness.R")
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
east <- readRDS("temporary/fig_ento_epi_impact_regions.rds")$data$east
stopifnot(length(east) == nrow(cells$ip))

# curves from net draws (as curves.R, pyrethroid-only and dual-AI nets; clamped to the design); eps: optional
# residuals on y (stratum, prevalence, draw, type)
hut_of <- function(set) read_csv(file.path(fig5_dir, paste0("net_draws_", set, ".csv")), show_col_types = FALSE)
curves_from <- function(hut, eps = NULL) {
  long <- clamp_to_design(net_draws_long(hut, c("pyr", "dual")), emulator)
  levels_tab %>% pmap_dfr(function(stratum, prevalence, log_eir) {
    y <- emulated_y(emulator, stratum, long, log_eir)
    if (!is.null(eps)) {
      y <- y + left_join(mutate(select(long, draw, type), stratum = stratum, prevalence = prevalence), eps,
                         by = c("stratum", "prevalence", "draw", "type"))$eps
    }
    relative_averted(long, y) %>%
      transmute(stratum = stratum, prevalence = prevalence, draw, k, e = pyr, e_d = dual)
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
level_shares <- function(sc, estar, q = NULL) {
  sc <- mutate(sc, d = e - estar * e_d)
  if (!is.null(q)) sc <- sc %>% group_by(prevalence, stratum, k) %>% summarise(d = quantile(d, q), .groups = "drop") %>% mutate(draw = 0)
  sapply(prevalence_levels, function(p) {
    m <- sc %>% filter(near(prevalence, p)) %>% arrange(stratum, draw, k)
    D <- matrix(m$d, nrow = length(k_grid))
    rowMeans(above_share(D[-length(k_grid), , drop = FALSE], D[-1, , drop = FALSE], 0))
  })
}
classes <- function(scE, scW, estar = estar0, band_prev = prevalence_levels, q = NULL) {
  col <- match(band_prev, prevalence_levels)[cells$band]
  pE <- rowSums(cells$ip * t(level_shares(scE, estar, q))[col, ])
  pW <- rowSums(cells$ip * t(level_shares(scW, estar, q))[col, ])
  cl <- class_names[cost_effective_class(if_else(east, pE, pW))]
  w <- cells$people * cells$in_limits
  out <- tapply(w, factor(cl, class_names), sum) / sum(w)
  out[is.na(out)] <- 0
  round(100 * out, 1)
}
# the items' curves
# Churcher et al. (2024)'s nets (data/churcher2024/: appendix 3, pyrethroid-only nets; appendix 5, pyrethroid-pyrrole
# nets), at resistance 1 - k: their dn0 and rn0 as s = 1 - dn0 - rn0 and q = dn0 / (dn0 + rn0), as net_draws.R's;
# gamman, the mean lifetime of the insecticidal effect in years, in days; and their rnm 0.24
churcher_rnm <- 0.24
churcher_net <- function(file, k) {
  tab <- read_csv(file.path(HUT, "data/churcher2024", file), show_col_types = FALSE, name_repair = "unique_quiet")
  row <- match(round(100 * (1 - k)), round(100 * tab$resistance))
  stopifnot(!anyNA(row))
  tibble(s = 1 - tab$dn0[row] - tab$rn0[row], q = tab$dn0[row] / (tab$dn0[row] + tab$rn0[row]),
         gamman = year * tab$gamman[row], rnm = churcher_rnm)
}
# dual-AI decay: the dual-AI net's gamman Churcher et al.'s for pyrethroid-pyrrole nets at each k
hut_decay <- lapply(hut0, function(h) mutate(h, gamman_dual = churcher_net("pyrethroid_pyrrole_nets.csv", k)$gamman))
log_g_range <- emulator[[1]]$log_g_range
cat("Dual-AI decay item: Churcher et al. (2024) half-life",
    paste(sprintf("%.2f", range(churcher_net("pyrethroid_pyrrole_nets.csv", k_grid)$gamman) * log(2) / year),
          collapse = "-"), "years; rows (draw, k) with the dual-AI gamman outside the design, clamped (of",
    nrow(hut_decay$east), "per region):\n")
print(map_dfr(hut_decay, function(h) {
  tibble(below = sum(log(h$gamman_dual) < log_g_range[1]), above = sum(log(h$gamman_dual) > log_g_range[2]))
}, .id = "region"))
sc_decay <- lapply(hut_decay, curves_from)
saveRDS(sc_decay, file.path(fig5_dir, "curves_dual_decay.rds"))
sc_product <- lapply(regions, function(r) curves_from(hut_of(paste0(r, "_permanet_dual"))))
# Churcher et al.'s nets for both net types: without posterior draws, so one draw, the same in both regions
hut_churcher <- bind_cols(
  tibble(draw = 0L, k = k_grid),
  rename_with(churcher_net("pyrethroid_only_nets.csv", k_grid), ~ paste0(.x, "_pyr")),
  rename_with(churcher_net("pyrethroid_pyrrole_nets.csv", k_grid), ~ paste0(.x, "_dual"))
)
cat("Churcher et al.'s nets: values of k (of", length(k_grid), ") outside the design, clamped:\n")
print(as.data.frame(clamped_shares(net_draws_long(hut_churcher, c("pyr", "dual")), emulator) %>%
                      mutate(across(-type, ~ .x * length(k_grid)))), row.names = FALSE)
sc_churcher <- curves_from(hut_churcher)
sc_churcher <- list(east = sc_churcher, west = sc_churcher)
saveRDS(sc_churcher, file.path(fig5_dir, "curves_churcher_nets.rds"))
validation <- read_csv(file.path(epi_dir("outputs"), "emulator_validation.csv"), show_col_types = FALSE) %>%
  filter(stratum != "all") %>% mutate(stratum = as.integer(stratum))
eps_of <- function(seed) {
  set.seed(seed)
  expand_grid(select(levels_tab, stratum, prevalence), draw = unique(hut0$east$draw), type = c("pyr", "dual")) %>%
    left_join(select(validation, stratum, y_rmse), by = "stratum") %>%
    mutate(eps = rnorm(n(), 0, y_rmse)) %>% select(-y_rmse)
}
sc_err <- lapply(hut0, curves_from, eps = eps_of(2026))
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
  item("Break-even e*", "0.855", sc0, estar = 0.855),
  item("Dual-AI product", "PermaNet Dual", sc_product),
  item("Dual-AI decay", "Churcher et al. (2024): pyrethroid-pyrrole gamman", sc_decay),
  item("Nets", "Churcher et al. (2024): dn0, rn0, gamman, rnm 0.24", sc_churcher),
  item("Emulator error", "added", sc_err),
  item("Resistance scalings", "East everywhere", list(east = sc0$east, west = sc0$east)),
  item("Resistance scalings", "West and Central everywhere", list(east = sc0$west, west = sc0$west))
)
class_cols <- function(cl) as_tibble(as.list(cl[class_names]))
tab <- map_dfr(items, function(x) {
  bind_cols(tibble(item = x$item, value = x$value), class_cols(classes(x$sc$east, x$sc$west, x$estar, x$band_prev)))
})
pinned <- map_dfr(items, function(x) {
  map_dfr(c(0.025, 0.975), function(q) bind_cols(tibble(item = x$item, value = x$value, quantile = q),
                                              class_cols(classes(x$sc$east, x$sc$west, x$estar, x$band_prev, q))))
})
# the baseline against Fig. 5's render
rendered <- read_csv(step_file("class_shares.csv", "fig5"), show_col_types = FALSE)
render_shares <- function(m) with(filter(rendered, map == m), setNames(100 * share, class)[class_names])
b <- unlist(tab[1, class_names])
bp <- as.matrix(pinned[pinned$item == "Baseline", class_names])
stopifnot(isTRUE(all.equal(b, render_shares("averaged"), check.attributes = FALSE, tolerance = 0.002)),
          isTRUE(all.equal(bp[1, ], render_shares("pinned_lo"), check.attributes = FALSE, tolerance = 0.002)),
          isTRUE(all.equal(bp[2, ], render_shares("pinned_hi"), check.attributes = FALSE, tolerance = 0.002)))
write_csv(tab, file.path(epi_dir("outputs"), "tornado.csv"))
write_csv(pinned, file.path(epi_dir("outputs"), "tornado_pinned.csv"))
options(width = 250)
print(as.data.frame(tab), digits = 3, row.names = FALSE)
print(as.data.frame(pinned), digits = 3, row.names = FALSE)

# --- the figure ---------------------------------------------------------------------------------------------------
plot_tab <- bind_rows(
  select(tab, item, value, all_of(class_names)) %>% mutate(map = "Marginal"),
  pinned %>% mutate(map = sprintf("%.1fth percentile", 100 * quantile)) %>% select(-quantile)
) %>%
  mutate(map = factor(map, c("Marginal", "2.5th percentile", "97.5th percentile")))
stopifnot(!anyNA(plot_tab$map), all(count(plot_tab, item, value)$n == 3))

class_labels <- c(pyrethroid = "Pyrethroid-only ≥90%", pyrethroid_probable = "Pyrethroid-only ≥75%",
                  uncertain = "Uncertain", dual_ai_probable = "Dual-AI ≥75%", dual_ai = "Dual-AI ≥90%")
class_values <- c(pyrethroid = -2, pyrethroid_probable = -1, uncertain = 0, dual_ai_probable = 1, dual_ai = 2)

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
  "Break-even e*", "0.855", "Break-even e*: 0.855",
  "Break-even e*", "0.90", "Break-even e*: 0.90",
  "Dual-AI product", "PermaNet Dual", "Dual-AI product: PermaNet Dual",
  "Dual-AI decay", "Churcher et al. (2024): pyrethroid-pyrrole gamman", "Dual-AI decay: Churcher et al.",
  "Nets", "Churcher et al. (2024): dn0, rn0, gamman, rnm 0.24", "Nets: Churcher et al.",
  "Emulator error", "added", "Emulator error: added",
  "Resistance scalings", "East everywhere", "Resistance scalings: East everywhere",
  "Resistance scalings", "West and Central everywhere", "Resistance scalings: West/Central everywhere"
)

# the rows ranked by the mean class in the averaged column; y with the baseline at 0 and a gap of half a row either
# side
long <- plot_tab %>%
  pivot_longer(all_of(class_names), names_to = "class", values_to = "share")
rows <- long %>%
  filter(map == "Marginal") %>%
  group_by(item, value) %>%
  summarise(score = sum(share * class_values[class]) / 100, .groups = "drop") %>%
  left_join(labels, by = c("item", "value")) %>%
  arrange(desc(score)) %>%
  mutate(r = seq_len(n()), rb = r[item == "Baseline"],
         y = case_when(r < rb ~ rb - r + 0.5, r > rb ~ rb - r - 0.5, TRUE ~ 0),
         side = if_else(item == "Baseline", "baseline", "other"))
stopifnot(!anyNA(rows$label))
cat("rows from the top (mean class, marginal map):\n")
print(as.data.frame(select(rows, label, score)), digits = 3, row.names = FALSE)

# the percentile columns washed out: the maps' colours blended 35% towards white, as the bound rows of the hut-model
# net-composition figures (analysis/hut_model/checks/plot_net_composition.R); the legend in full colour
wash <- function(cl, a = 0.35) { x <- col2rgb(cl) / 255; rgb(t(1 - (1 - a) * (1 - x))) }
fill_values <- c(class_colours, setNames(wash(class_colours), paste0(names(class_colours), "_wash")))
plot_data <- long %>%
  left_join(select(rows, item, value, y), by = c("item", "value")) %>%
  mutate(fill = if_else(map == "Marginal", class, paste0(class, "_wash")),
         class = factor(class, rev(names(class_colours))),
         share = share / 100)
stopifnot(!anyNA(plot_data$y), all(plot_data$fill %in% names(fill_values)))

# the baseline's bars taller than the others'
fig <- ggplot(plot_data, aes(x = share, y = y, fill = fill, group = class)) +
  geom_col(data = filter(plot_data, item != "Baseline"), orientation = "y", width = 0.6, position = position_fill()) +
  geom_col(data = filter(plot_data, item == "Baseline"), orientation = "y", width = 0.9, position = position_fill()) +
  facet_wrap(~ map, nrow = 1) +
  scale_fill_manual(values = fill_values, labels = class_labels,
                    breaks = names(class_colours), name = NULL) +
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
file <- file.path(epi_dir("figures"), "tornado.png")
ggsave(file, fig, width = 7, height = 4.6, dpi = 300, bg = "white")
cat("wrote", file, "\n")
