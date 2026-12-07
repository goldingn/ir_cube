# Composition of feeding attempts under a new net, the final hut model against Churcher et al. (2024): stacked areas, as
# plot_net_composition.R, in malariasimulation's three combined classes, top to bottom repelled, killed, fed. One
# figure, two parts, each with its own x axis; in each, the hazard model (ours, the posterior mean) above Churcher et
# al. Columns: pyrethroid-only, PBO (fills East, phi_E; dashed boundaries West and Central, phi), dual-AI. Colours: muted
# versions of Churcher et al.'s hues (Fed red, Repelled orange, Killed blue); direct labels in each part's first row,
# pyrethroid-only panel, no legend. Methods: doc/supp_net_composition_comparison.md.
#   Top, against bioassay survival 1 - k, new nets, East African huts, typical site and trial, products averaged with
#     survey weights. Churcher et al.'s classes, by their construction on hut-scale probabilities (with n1n0 = p_enter
#     the entry relative to an untreated net, and among entrants hut mortality mort_hut and successful feeding
#     suc_hut): fed n1n0 suc_hut, repelled n1n0 (1 - suc_hut - mort_hut), deterred 1 - n1n0, killed n1n0 mort_hut, not
#     scaled by 0.699; mort_hut = 1 - exp(-exp(alpha)) p_survive (72 h, background included), suc_hut =
#     exp(-exp(alpha)) p_survive exp(-exp(alpha_f[East])) p_feed. Deterred is merged into repelled. Churcher et al.
#     row: the pointwise medians of their Fig. 1B (pyrethroid-pyrrole net, in the dual-AI column) and appendix 1 Figs
#     S5-S6 (pyrethroid-only, PBO), data/churcher2024/outcome_stack_medians.csv, deterred likewise merged into repelled.
#   Bottom, against net age t (0-3 years) at bioassay mortality k = 50%, in malariasimulation's three per-attempt
#     classes, fed s = 1 - dn - rn, repelled rn, killed dn, with its decay: dn(t) = dn0 exp(-t / gamman),
#     rn(t) = (rn0 - rnm) exp(-t / gamman) + rnm. As simulated row: dn0, rn0, gamman and rnm of each net type in the
#     200 draws of simulation/net_draws.R (east: East African settings; fig5/net_draws_east.csv; gamman and rnm fitted
#     together to the hut model's decay of killing and repelling); the mean over the draws. Churcher et al. (2024) &
#     malariasimulation row: their parameter tables (appendices 3-5, data/churcher2024/pyrethroid_{only,pbo,pyrrole}_nets.csv,
#     row resistance = 1 - k = 0.5; resistance is bioassay survival), columns dn0, rn0 and gamman, the mean lifetime in
#     years (half-life / log 2), so gamman = 365 gamman days; rnm 0.24 (Churcher et al. 2024, appendix 1 p 11,
#     following Griffin et al. 2010).
#   Rscript analysis/hut_model/checks/plot_net_composition_churcher.R   (after simulation/net_draws.R east)
#   writes FIGS/net_composition_vs_churcher.png
suppressMessages({library(tidyverse); library(patchwork)})
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "simulation/settings.R"))   # paths, year, fig5_dir
source(file.path(HUT, "R/tables.R")); source(file.path(HUT, "R/spline.R")); source(file.path(HUT, "R/draws.R"))
hE <- 2   # alpha_f[2]: East African huts
k_age <- 0.5
tb <- hut_tables()
d <- read_draws()
n_i <- length(d$alpha)                                               # all draws
wts <- tb$weights %>% filter(type %in% c("Pyrethroid-only", "PBO", "Dual-AI")) %>%
  mutate(tk = c(`Pyrethroid-only` = "pyr", PBO = "pbo", `Dual-AI` = "dual")[type])
pidx <- tb$index
W <- map(split(wts, wts$tk), \(w) w$weight / sum(w$weight))
set.seed(11)
NU <- map(split(wts, wts$tk), \(w) product_nu(d, seq_len(n_i), w, pidx))
lam_det <- d$lam_det; lam_det_c <- d$lam_det_c; lam_fed <- d$lam_fed; lam_fed_c <- d$lam_fed_c
zf <- d$zeta_fc; zd <- d$zeta_dc   # powers on the pyrethroid and chlorfenapyr terms
cs <- d$c_spl; lam1 <- exp(cs[, ncol(cs)])
ell_B <- d$ell_B; eta_chl <- d$eta_chl
bg_surv <- exp(-exp(d$alpha)); fed_u <- exp(-exp(d$alpha_f[, hE]))   # background survival; feeding, untreated net
# resistance scaling of the An. gambiae complex by outcome and region, psi = exp(lrc) (killing in West and Central:
# 1); R_o = R^psi_o, R = g(k) / g(1)
lr <- d$lrc
rho <- list(East = list(kill = exp(lr[, 3]), feed = exp(lr[, 7]), enter = exp(lr[, 11])),
            WC = list(kill = rep(1, n_i), feed = exp(lr[, 5]), enter = exp(lr[, 9])))
net_names <- c("Pyrethroid-only", "PBO", "PBO, West and Central", "Dual-AI")
line_col <- "#404040"   # PBO West and Central boundaries: dark grey
lab_size <- 2.4         # mm; about 0.024 of the panel width per character, 0.06 of its height

# --- against bioassay survival: Churcher et al.'s classes, deterred merged into repelled --------------------------------------------------------------
k_grid <- seq(0, 1, by = 0.01)
R <- exp(cs %*% t(spline_basis(k_grid, ncol(cs)))) / lam1           # draws x k: fraction of the susceptible hazard left
Chl <- eta_chl + 0 * R
# pyrethroid part of each net type for each outcome in region rg (phi: the region's PBO restoration)
hp <- function(lev, rg, phi = 0) map(rho[[rg]], function(r) { Ro <- R^r; lam1 * (lev * Ro + phi * (1 - Ro)) })
nets <- setNames(list(list(tk = "pyr", Hp = hp(1, "East"), Hc = 0 * R),
                      list(tk = "pbo", Hp = hp(ell_B, "East", d$phi_E), Hc = 0 * R),
                      list(tk = "pbo", Hp = hp(ell_B, "WC", d$phi), Hc = 0 * R),
                      list(tk = "dual", Hp = hp(1, "East"), Hc = Chl)), net_names)
ms_parts <- c("Fed", "Killed", "Repelled")   # malariasimulation's classes, bottom up
# product-weighted parts (draws x k), bottom up
probs <- function(n) {
  out <- rep(list(0), length(ms_parts)); nu <- NU[[n$tk]]; w <- W[[n$tk]]
  for (q in seq_along(w)) {
    f <- exp(nu[, q]); Hk <- f * n$Hp$kill; Hf <- f * n$Hp$feed; He <- f * n$Hp$enter; Hc <- f * n$Hc
    pe <- exp(-(lam_det * He^zd[, 1] + lam_det_c * Hc^zd[, 2])); ps <- exp(-(Hk + Hc)); pf <- exp(-(lam_fed * Hf^zf[, 1] + lam_fed_c * Hc^zf[, 2]))
    x <- list(pe * bg_surv * ps * fed_u * pf, pe * (1 - bg_surv * ps), pe * bg_surv * ps * (1 - fed_u * pf) + 1 - pe)
    out <- map2(out, x, \(a, b) a + w[q] * b)
  }
  setNames(out, ms_parts)
}
ours <- imap_dfr(nets, function(n, nm) {
  pr <- probs(n)
  stopifnot(max(abs(Reduce(`+`, pr) - 1)) < 1e-10)
  tibble(k = 1 - rep(k_grid, each = length(ms_parts)), part = rep(ms_parts, length(k_grid)),
         value = as.vector(t(sapply(pr, colMeans))), net = nm, row = "Hazard model")
})
churcher <- read_csv(file.path(HUT, "data/churcher2024/outcome_stack_medians.csv"), show_col_types = FALSE) %>%
  mutate(net = c(`Pyrethroid-only` = "Pyrethroid-only", PBO = "PBO", `Pyrethroid-pyrrole` = "Dual-AI")[net]) %>%
  mutate(Repelled = Repelled + Deterred) %>% pivot_longer(all_of(ms_parts), names_to = "part", values_to = "value") %>%
  transmute(k = survival, part, value, net, row = "Churcher et al. (2024)")
vs_bioassay <- bind_rows(churcher, ours)

# --- against net age at k = 50%: malariasimulation's classes and decay ----------------------------------------------
t_grid <- seq(0, 3, by = 0.05)
ms_comp <- function(dn, rn) tibble(k = rep(t_grid, 3), part = rep(c("Fed", "Killed", "Repelled"), each = length(t_grid)),
                                   value = c(1 - dn - rn, dn, rn))
published <- imap_dfr(c(`Pyrethroid-only` = "pyrethroid_only_nets.csv", PBO = "pyrethroid_pbo_nets.csv", `Dual-AI` = "pyrethroid_pyrrole_nets.csv"),
  function(f, nm) {
    x <- read_csv(file.path(HUT, "data/churcher2024", f), show_col_types = FALSE, name_repair = "unique_quiet") %>%
      filter(abs(resistance - (1 - k_age)) < 1e-9)
    stopifnot(nrow(x) == 1)   # gamman: the mean lifetime in years, so malariasimulation's gamman is 365 gamman days
    e <- exp(-t_grid / x$gamman)
    ms_comp(x$dn0 * e, (x$rn0 - 0.24) * e + 0.24) %>% mutate(net = nm)
  })
nd <- read_csv(file.path(fig5_dir, "net_draws_east.csv"), show_col_types = FALSE) %>% filter(abs(k - k_age) < 1e-9)
sim <- imap_dfr(c(`Pyrethroid-only` = "pyr", PBO = "pbo_east", `PBO, West and Central` = "pbo_west", `Dual-AI` = "dual"),
  function(ty, nm) {
    dn0 <- nd[[paste0("dn0_", ty)]]; rn0 <- nd[[paste0("rn0_", ty)]]; gm <- nd[[paste0("gamman_", ty)]]
    rnm <- nd[[paste0("rnm_", ty)]]
    cat(nm, ": rnm, posterior mean (95% interval):",
        sprintf("%.3f (%.3f-%.3f)", mean(rnm), quantile(rnm, 0.025), quantile(rnm, 0.975)), "\n")
    E <- exp(-outer(1 / gm, t_grid * year))
    ms_comp(colMeans(dn0 * E), colMeans((rn0 - rnm) * E + rnm)) %>% mutate(net = nm)
  })
cat("draws:", nrow(nd), "\n")
vs_age <- bind_rows(published %>% mutate(row = "Churcher et al. (2024) & malariasimulation"), sim %>% mutate(row = "Hazard model"))

# --- figure: hut-figure theme, muted colours, direct labels; layers as ribbons between cumulative boundaries --------
# one part (two rows); column titles in the top part only
plot_comp <- function(comp, parts, rows, xlab, strips) {
  np <- length(parts)
  part_cols <- setNames(c(Fed = "#C0625A", Repelled = "#E0A85E", Killed = "#6A93BA")[parts], parts)
  cum <- comp %>% mutate(part = factor(part, parts), net = factor(net, net_names), row = factor(row, rows)) %>%
    arrange(net, row, k, part) %>% group_by(net, row, k) %>% mutate(ymax = cumsum(value), ymin = ymax - value) %>% ungroup()
  main <- cum %>% filter(net != "PBO, West and Central") %>% mutate(net = droplevels(net))
  west <- cum %>% filter(net == "PBO, West and Central", part != parts[np]) %>%
    mutate(net = factor("PBO", levels(main$net)))
  # direct labels, first row (ours), pyrethroid-only panel: each label centred on the window (its estimated text width) where
  # the area's free height, min(ymax) - max(ymin) over the window, is largest, so a horizontal label there lies inside
  # the area. An area too thin for its label anywhere (free height under 0.06) is labelled just below it, in the area
  # below (the bottom area: above it), with a short leader line into it where it is thickest; the area below then
  # places its own label clear of that one.
  pl <- main %>% filter(row == rows[1], net == "Pyrethroid-only") %>% arrange(k)
  sp <- diff(range(pl$k)); hw_of <- function(lab) min(0.48, 0.012 * nchar(lab) + 0.02) * sp
  place <- function(x, hw, avoid = NULL) {    # best window centre for area x (rows over x), clear of label `avoid`
    cand <- x$k[x$k >= min(x$k) + hw & x$k <= max(x$k) - hw]
    free <- sapply(cand, \(c0) { s <- abs(x$k - c0) <= hw; c(min(x$ymax[s]) - max(x$ymin[s]), (min(x$ymax[s]) + max(x$ymin[s])) / 2) })
    sc <- free[1, ]
    if (!is.null(avoid)) sc[abs(cand - avoid$k) < hw + avoid$hw & abs(free[2, ] - avoid$y) < 0.09] <- -Inf
    j <- which.max(sc); tibble(k = cand[j], y = free[2, j], free = free[1, j], hw = hw)
  }
  labs <- map_dfr(parts, \(pt) place(filter(pl, part == pt), hw_of(pt)) %>% mutate(part = pt, leader = FALSE, y0 = NA_real_, y1 = NA_real_, xa = NA_real_))
  for (pt in labs$part[labs$free < 0.06]) {
    x <- filter(pl, part == pt); hw <- hw_of(pt); r <- range(x$k)
    ok <- x$k >= r[1] + 0.03 * sp & x$k <= r[2] - 0.03 * sp
    xa <- x$k[ok][which.max((x$ymax - x$ymin)[ok])]                  # leader at the area's thickest point
    c0 <- min(max(xa, r[1] + hw), r[2] - hw); s <- abs(x$k - c0) <= hw # label window, as near the leader as fits
    bel <- match(pt, parts) > 1                                      # below it, unless it is the bottom area: then above
    ya <- approx(x$k, (x$ymin + x$ymax) / 2, xa)$y; yl <- if (bel) min(x$ymin[s]) - 0.035 else max(x$ymax[s]) + 0.035
    labs[labs$part == pt, c("k", "y", "y0", "y1", "xa", "leader")] <- list(c0, yl, ya, yl + if (bel) 0.025 else -0.025, xa, TRUE)
    up <- parts[match(pt, parts) + if (bel) -1 else 1]
    labs[labs$part == up, c("k", "y", "free", "hw")] <- place(filter(pl, part == up), hw_of(up), filter(labs, part == pt))
  }
  labs <- labs %>% mutate(net = factor("Pyrethroid-only", levels(main$net)), row = factor(rows[1], rows),
                          part = factor(part, parts))
  print(labs)
  ggplot(main, aes(k)) +
    geom_ribbon(aes(ymin = ymin, ymax = ymax, fill = part), colour = NA) +
    geom_line(data = west, aes(y = ymax, group = part), colour = line_col, linewidth = 0.4, linetype = "22") +
    geom_segment(data = filter(labs, leader), aes(x = xa, xend = xa, y = y0, yend = y1), colour = "grey10", linewidth = 0.3) +
    geom_text(data = labs, aes(k, y, label = part), colour = "grey10", size = lab_size) +
    facet_grid(row ~ net, switch = "y", labeller = labeller(row = label_wrap_gen(18))) +   # long row labels on two lines
    scale_fill_manual(values = part_cols, breaks = rev(parts), name = NULL) +
    scale_y_continuous(labels = scales::percent, expand = c(0, 0), name = NULL) + coord_cartesian(ylim = c(0, 1)) +
    xlab +
    theme_classic(base_size = 9) +
    theme(strip.background = element_blank(), strip.text = element_text(face = "bold", size = 9),
          strip.placement = "outside", panel.spacing.x = unit(1.8, "lines"), panel.spacing.y = unit(0.8, "lines"),
          legend.position = "none", plot.margin = margin(5.5, 14, 5.5, 5.5)) +
    (if (!strips) theme(strip.text.x = element_blank()))
}
fig <- plot_comp(vs_bioassay, ms_parts, c("Hazard model", "Churcher et al. (2024)"),
                 scale_x_continuous(labels = scales::percent, expand = c(0, 0), name = "Bioassay survival"), TRUE) /
  plot_spacer() /
  plot_comp(vs_age, ms_parts, c("Hazard model", "Churcher et al. (2024) & malariasimulation"),
            scale_x_continuous(breaks = 0:3, expand = c(0, 0), name = "Net age (years)"), FALSE) +
  plot_layout(heights = c(1, 0.08, 1))
ggsave(fig_file("net_composition_vs_churcher.png"), fig, width = 7.2, height = 9.2, dpi = 300, bg = "white")
# values at bioassay survival 50% and at net age 1 year
print(bind_rows(vs_bioassay %>% filter(abs(k - 0.5) < 1e-9) %>% mutate(x = "survival 50%"),
                vs_age %>% filter(abs(k - 1) < 1e-9) %>% mutate(x = "age 1 y")) %>%
        mutate(value = round(value, 3)) %>% pivot_wider(names_from = part, values_from = value) %>%
        select(x, net, row, all_of(rev(ms_parts))) %>% arrange(x, net, row), n = 50, width = 200)
