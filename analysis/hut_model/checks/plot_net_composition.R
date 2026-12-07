# Composition of feeding attempts under a new net (stacked areas, after Nash et al. 2021's outcome stacks), from the
# final hut model: East African huts, typical site and trial, p_succeed_no_net = 0.699, the split into
# malariasimulation's probabilities of doc/supp_hut_trial_model.md, products averaged with survey weights. Per draw the
# attempts partition into, bottom up: fed successfully s_n0; entered and survived but blocked p_enter p_survive (1 -
# p_feed p_succeed_untreated_net / 0.699); entered but killed p_enter (1 - p_survive); repelled from entering 1 -
# p_enter. Colours: Nash's hues for the closest class (Fed red, Repelled orange = blocked, Deterred green = repelled from
# entering, Killed blue = killed), muted except fed, the main contrast, in full red. Direct labels in the Mean row's
# pyrethroid-only panel, no legend.
# Columns: pyrethroid-only, PBO (fills East, phi_E; dashed boundaries West and Central, phi), dual-AI. Rows:
#   Mean (top): posterior means of the four parts;
#   Upper 95% / Lower 95% (of feeding prevented, 1 - s_n0): at each x separately, the draws ranked by 1 - s_n0, and each
#   part's kernel-weighted mean over draws, Gaussian weights in rank space (u = (rank - 0.5) / n) centred on 0.975 /
#   0.025 with SD BW = 0.01 (all 8000 draws, about 280 effective draws): the expected composition given feeding
#   prevented at its pointwise 97.5% / 2.5% quantile. The parts sum to 1 by construction; the fed / blocked boundary is
#   the kernel-weighted mean of 1 - s_n0, checked against the pointwise quantile.
# Two figures: against bioassay mortality k, new nets (net_composition.png); and against net age t (years of household
# use, 0-3 y) at k = 50% (net_composition_age.png), hazards decayed with age as plot_fit.R's age figure: pyrethroid
# 2^(-t/T_pyr), PBO-restored 2^(-t/T_PBO), chlorfenapyr 2^(-t/T_chl); the bound rows ranked by feeding prevented at
# each age.
#   Rscript analysis/hut_model/checks/plot_net_composition.R
#   writes FIGS/net_composition{,_age}.png
suppressMessages({library(tidyverse)})
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
source(file.path(HUT, "R/tables.R")); source(file.path(HUT, "R/spline.R")); source(file.path(HUT, "R/draws.R"))
source(file.path(HUT, "checks/R/composition.R"))
K0 <- 0.699; hE <- 2   # p_succeed_no_net; alpha_f[2]: East African huts
BW <- 0.01
tb <- hut_tables()
d <- read_draws()
i <- seq_along(d$alpha); n_i <- length(i)                            # all draws
v <- function(x) x[i]
set.seed(11)
products <- net_type_products(tb, d, i); W <- products$W; NU <- products$NU
lam_det <- v(d$lam_det); lam_det_c <- v(d$lam_det_c); lam_fed <- v(d$lam_fed); lam_fed_c <- v(d$lam_fed_c)
zf <- d$zeta_fc[i, , drop = FALSE]; zd <- d$zeta_dc[i, , drop = FALSE]   # powers on the pyrethroid and chlorfenapyr terms
p_succ_u <- exp(-exp(d$alpha_f[i, hE])) * exp(-exp(v(d$alpha)))
cs <- d$c_spl[i, ]; lam1 <- exp(cs[, ncol(cs)])
ell_B <- v(d$ell_B); eta_chl <- v(d$eta_chl)
k_age <- 0.5
rho <- gambiae_scaling(d$lrc[i, , drop = FALSE])   # resistance scaling by region and outcome
parts <- c("Fed successfully", "Entered and survived but blocked", "Entered but killed", "Repelled from entering")   # bottom up
np <- length(parts)
fed_part <- parts[1]
part_cols <- setNames(c("#E41A1C", "#E0A85E", "#6A93BA", "#86AE6E"), parts)
wash <- function(cl, a = 0.35) { x <- col2rgb(cl) / 255; rgb(t(1 - (1 - a) * (1 - x))) }   # vectorised over colours

for (AGE in c(FALSE, TRUE)) {
  if (!AGE) {   # x = bioassay mortality k, new nets
    k_grid <- seq(0, 1, by = 0.01)
    R <- exp(cs %*% t(spline_basis(k_grid, ncol(cs)))) / lam1           # draws x k: fraction of the susceptible hazard left
    dp <- dpb <- dc <- 1
  } else {      # x = net age t (years), k = k_age; draws x t
    k_grid <- seq(0, 3, by = 0.05)
    R <- as.vector(exp(cs %*% t(spline_basis(k_age, ncol(cs))))) / lam1 + 0 * outer(rep(1, n_i), k_grid)
    dec <- function(Th) 2^(-outer(1 / v(Th), k_grid))
    dp <- dec(d$T_half[, 1]); dpb <- dec(d$T_half[, 2]); dc <- dec(d$T_half[, 3])
  }
  Chl <- eta_chl * dc + 0 * R
  # pyrethroid part of each net type for each outcome in region rg (phi: the region's PBO restoration)
  hp <- function(lev, rg, phi = 0) map(rho[[rg]], function(r) { Ro <- R^r; lam1 * (lev * Ro * dp + phi * (1 - Ro) * dpb) })
  nets <- list(`Pyrethroid-only` = list(tk = "pyr", Hp = hp(1, "East"), Hc = 0 * R),
               PBO = list(tk = "pbo", Hp = hp(ell_B, "East", v(d$phi_E)), Hc = 0 * R),
               `PBO, West and Central` = list(tk = "pbo", Hp = hp(ell_B, "WC", v(d$phi)), Hc = 0 * R),
               `Dual-AI` = list(tk = "dual", Hp = hp(1, "East"), Hc = Chl))
  tag <- paste0("net_composition", if (AGE) "_age")
  # product-weighted parts (draws x x), bottom up
  probs <- function(n) {
    out <- rep(list(0), np); nu <- NU[[n$tk]]; w <- W[[n$tk]]
    for (q in seq_along(w)) {
      f <- exp(nu[, q]); Hk <- f * n$Hp$kill; Hf <- f * n$Hp$feed; He <- f * n$Hp$enter; Hc <- f * n$Hc
      pe <- exp(-(lam_det * He^zd[, 1] + lam_det_c * Hc^zd[, 2])); ps <- exp(-(Hk + Hc)); pf <- exp(-(lam_fed * Hf^zf[, 1] + lam_fed_c * Hc^zf[, 2]))
      x <- list(pe * ps * pf * p_succ_u / K0, pe * ps * (1 - pf * p_succ_u / K0), pe * (1 - ps), 1 - pe)
      out <- map2(out, x, \(a, b) a + w[q] * b)
    }
    setNames(out, parts)
  }
  # composition given feeding prevented at rank u0: kernel weights over draws ranked by 1 - s_n0, at each x
  cond_comp <- function(pr, u0) {
    map_dfr(seq_along(k_grid), function(j) {
      u <- (rank(1 - pr[[fed_part]][, j], ties.method = "first") - 0.5) / n_i
      w <- dnorm(u, u0, BW); w <- w / sum(w)
      tibble(k = k_grid[j], part = parts, value = map_dbl(pr, \(m) sum(w * m[, j])),
             q_prev = quantile(1 - pr[[fed_part]][, j], u0), ess = 1 / sum(w^2))
    })
  }
  comp <- imap_dfr(nets, function(n, nm) {
    pr <- probs(n)
    stopifnot(max(abs(Reduce(`+`, pr) - 1)) < 1e-10)
    bind_rows(cond_comp(pr, 0.975) %>% mutate(row = "Upper 95%"),
              tibble(k = rep(k_grid, each = np), part = rep(parts, length(k_grid)),
                     value = as.vector(t(sapply(pr, colMeans)))) %>% mutate(row = "Mean"),
              cond_comp(pr, 0.025) %>% mutate(row = "Lower 95%")) %>% mutate(net = nm)
  }) %>% mutate(net = factor(net, names(nets)), row = factor(row, c("Mean", "Upper 95%", "Lower 95%")),
                part = factor(part, rev(parts)))
  # checks: parts sum to 1; the fed / blocked boundary (1 - fed) against the pointwise quantile of feeding prevented
  chk <- comp %>% filter(row != "Mean") %>% group_by(net, row, k) %>%
    summarise(total = sum(value), prevented = 1 - value[part == fed_part], q_prev = q_prev[1], ess = ess[1], .groups = "drop")
  cat(tag, ": max |sum - 1|", signif(max(abs(chk$total - 1)), 3), "; max |kernel prevented - pointwise quantile|",
      signif(max(abs(chk$prevented - chk$q_prev)), 3), "; effective draws", round(range(chk$ess)), "; BW", BW, "\n")
  # smoothness: mean |second difference in x| of each part, bounds rows against the mean row
  rough <- comp %>% group_by(net, row, part) %>% arrange(k, .by_group = TRUE) %>%
    summarise(rough = mean(abs(diff(value, differences = 2))), .groups = "drop") %>%
    group_by(row) %>% summarise(mean_abs_2nd_diff = signif(mean(rough), 3), max = signif(max(rough), 3))
  print(rough)
  # figure: hut-figure theme, muted colours (fed in full red), direct labels. Layers as ribbons between cumulative boundaries (bottom
  # up); Upper / Lower 95% rows washed out (fills blended 35% towards white), the Mean row in full colour. PBO column:
  # fills PBO East; dark grey dashed lines (washed out in the bound rows) the three internal layer boundaries of PBO West
  # and Central (same definitions, ranked by its own feeding prevented)
  cum <- comp %>% mutate(part = factor(as.character(part), parts)) %>% arrange(net, row, k, part) %>%
    group_by(net, row, k) %>% mutate(ymax = cumsum(value), ymin = ymax - value) %>% ungroup()
  main <- cum %>% filter(net != "PBO, West and Central") %>% mutate(net = droplevels(net))
  west <- cum %>% filter(net == "PBO, West and Central", part != parts[np]) %>%
    mutate(net = factor("PBO", levels(main$net)))
  # direct labels, Mean row, pyrethroid-only panel (composition.R)
  labs <- direct_labels(main %>% filter(row == "Mean", net == "Pyrethroid-only") %>% arrange(k), parts)
  labs <- labs %>% mutate(net = factor("Pyrethroid-only", levels(main$net)), row = factor("Mean", levels(main$row)),
                          part = factor(part, parts))
  print(labs)
  fig <- ggplot(main, aes(k)) +
    geom_ribbon(data = filter(main, row == "Mean"), aes(ymin = ymin, ymax = ymax, fill = part), colour = NA) +
    geom_ribbon(data = filter(main, row != "Mean") %>% mutate(fc = wash(part_cols[as.character(part)])),
                aes(ymin = ymin, ymax = ymax, group = part, fill = I(fc)), colour = NA) +
    geom_line(data = west %>% mutate(lc = if_else(row == "Mean", line_col, wash(line_col))),
              aes(y = ymax, group = part, colour = I(lc)), linewidth = 0.4, linetype = "22") +
    geom_segment(data = filter(labs, leader), aes(x = xa, xend = xa, y = y0, yend = y1), colour = "grey10", linewidth = 0.3) +
    geom_text(data = labs, aes(k, y, label = part), colour = "grey10", size = lab_size) +
    facet_grid(row ~ net, switch = "y") +
    scale_fill_manual(values = part_cols, breaks = rev(parts), name = NULL) +
    scale_y_continuous(labels = scales::percent, expand = c(0, 0), name = NULL) + coord_cartesian(ylim = c(0, 1)) +
    (if (AGE) scale_x_continuous(breaks = 0:3, expand = c(0, 0), name = "Net age (years)")
     else scale_x_continuous(labels = scales::percent, expand = c(0, 0), name = "Bioassay mortality")) +
    theme_classic(base_size = 9) +
    theme(strip.background = element_blank(), strip.text = element_text(face = "bold", size = 9),
          strip.placement = "outside", panel.spacing.x = unit(1.8, "lines"), panel.spacing.y = unit(0.8, "lines"),
          legend.position = "none", plot.margin = margin(5.5, 14, 5.5, 5.5))
  ggsave(fig_file(paste0(tag, ".png")), fig, width = 7.2, height = 6.6, dpi = 300, bg = "white")
  print(comp %>% filter(abs(k - if (AGE) 1 else 0.5) < 1e-9) %>% mutate(value = round(value, 3)) %>% pivot_wider(names_from = part, values_from = value) %>%
          select(net, row, all_of(parts)) %>% arrange(net, row), width = 200)
}
