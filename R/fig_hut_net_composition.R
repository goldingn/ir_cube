# The composition of feeding attempts under a new net, from the final hut model: against bioassay mortality and net
# age (net_composition.png, net_composition_age.png), and against Churcher et al. (2024)
# (net_composition_vs_churcher.png).
#   Rscript R/fig_hut_net_composition.R   (after R/net_sim_setup.R nets east)
#   writes FIGS/net_composition{,_age,_vs_churcher}.png
#
# Composition of feeding attempts under a new net (stacked areas, after Nash et al. 2021's outcome stacks), from the
# final hut model: East African huts, typical site and trial, p_succeed_no_net = 0.699, the split into
# malariasimulation's probabilities of the hazard model (supplement notes, not in git), products averaged with survey
# weights. Per draw the attempts partition into, bottom up: fed successfully s_n0; entered and survived but blocked
# p_enter p_survive (1 - p_feed p_succeed_untreated_net / 0.699); entered but killed p_enter (1 - p_survive); repelled
# from entering 1 - p_enter. Colours: Nash's hues for the closest class (Fed red, Repelled orange = blocked, Deterred green = repelled from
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
# use, 0-3 y) at k = 50% (net_composition_age.png), hazards decayed with age as R/fig_hut_fit.R's age figure: pyrethroid
# 2^(-t/T_pyr), PBO-restored 2^(-t/T_PBO), chlorfenapyr 2^(-t/T_chl); the bound rows ranked by feeding prevented at
# each age.
#
# Composition of feeding attempts under a new net, the final hut model against Churcher et al. (2024): stacked areas, as
# the figures above, in malariasimulation's three combined classes, top to bottom repelled, killed, fed. One
# figure, two parts, each with its own x axis; in each, the hazard model (ours, the posterior mean) above Churcher et
# al. Columns: pyrethroid-only, PBO (fills East, phi_E; dashed boundaries West and Central, phi), dual-AI. Colours: muted
# versions of Churcher et al.'s hues (Fed red, Repelled orange, Killed blue); direct labels in each part's first row,
# pyrethroid-only panel, no legend. Methods: supplement notes (not in git).
#   Top, against bioassay survival 1 - k, new nets, East African huts, typical site and trial, products averaged with
#     survey weights. Churcher et al.'s classes, by their construction on hut-scale probabilities (with n1n0 = p_enter
#     the entry relative to an untreated net, and among entrants hut mortality mort_hut and successful feeding
#     suc_hut): fed n1n0 suc_hut, repelled n1n0 (1 - suc_hut - mort_hut), deterred 1 - n1n0, killed n1n0 mort_hut, not
#     scaled by 0.699; mort_hut = 1 - exp(-exp(alpha)) p_survive (72 h, background included), suc_hut =
#     exp(-exp(alpha)) p_survive exp(-exp(alpha_f[East])) p_feed. Deterred is merged into repelled. Churcher et al.
#     row: the pointwise medians of their Fig. 1B (pyrethroid-pyrrole net, in the dual-AI column) and appendix 1 Figs
#     S5-S6 (pyrethroid-only, PBO), data/raw/churcher2024/outcome_stack_medians.csv, deterred likewise merged into
#     repelled.
#   Bottom, against net age t (0-3 years) at bioassay mortality k = 50%, in malariasimulation's three per-attempt
#     classes, fed s = 1 - dn - rn, repelled rn, killed dn, with its decay: dn(t) = dn0 exp(-t / gamman),
#     rn(t) = (rn0 - rnm) exp(-t / gamman) + rnm. As simulated row: dn0, rn0, gamman and rnm of each net type in the
#     200 draws of R/net_sim_setup.R nets (east: East African settings; fig5/net_draws_east.csv; gamman and rnm fitted
#     together to the hut model's decay of killing and repelling); the mean over the draws. Churcher et al. (2024) &
#     malariasimulation row: their parameter tables (appendices 3-5,
#     data/raw/churcher2024/pyrethroid_{only,pbo,pyrrole}_nets.csv, row resistance = 1 - k = 0.5; resistance is bioassay
#     survival), columns dn0, rn0 and gamman, the mean lifetime in years (half-life / log 2), so gamman = 365 gamman
#     days; rnm 0.24 (Churcher et al. 2024, appendix 1 p 11, following Griffin et al. 2010).
suppressMessages({
  library(tidyverse)
  library(patchwork)
})
source("R/net_sim_functions.R") # paths, year, fig5_dir

# ---- helpers --------------------------------------------------------------------------------------------------------
# shared by the two parts: the resistance scaling of the An. gambiae complex by region, and the direct labels of a
# panel of stacked areas
line_col <- "#404040" # PBO West and Central boundaries: dark grey
lab_size <- 2.4 # mm; about 0.024 of the panel width per character, 0.06 of its height

# resistance scaling of the An. gambiae complex by outcome and region, psi = exp(lrc) (killing in West and Central:
# 1); R_o = R^psi_o, R = g(k) / g(1). lr: the fit's lrc at the draws used (draws x cells)
gambiae_scaling <- function(lr) {
  psi <- function(o, east) exp(lr[, lrc_column(o, east)])
  list(
    East = list(kill = psi(1, 1), feed = psi(2, 1), enter = psi(3, 1)),
    WC = list(kill = rep(1, nrow(lr)), feed = psi(2, 0), enter = psi(3, 0))
  )
}

# Direct labels of the areas of one panel, pl (its rows: x k, area `part`, boundaries ymin, ymax; parts, the areas
# bottom up): each label centred on the window (its estimated text width) where the area's free height, min(ymax) -
# max(ymin) over the window, is largest, so a horizontal label there lies inside the area. An area too thin for its
# label anywhere (free height under 0.06) is labelled just below it, in the area below (the bottom area: above it), with
# a short leader line into it where it is thickest; the area below then places its own label clear of that one.
# Returns one row per part: label centre k, y; leader (TRUE: a leader from y0 to y1 at x xa).
direct_labels <- function(pl, parts) {
  sp <- diff(range(pl$k))
  hw_of <- function(lab) min(0.48, 0.012 * nchar(lab) + 0.02) * sp
  place <- function(x, hw, avoid = NULL) {
    # best window centre for area x (rows over x), clear of label `avoid`
    cand <- x$k[x$k >= min(x$k) + hw & x$k <= max(x$k) - hw]
    free <- sapply(cand, \(c0) {
      s <- abs(x$k - c0) <= hw
      c(min(x$ymax[s]) - max(x$ymin[s]), (min(x$ymax[s]) + max(x$ymin[s])) / 2)
    })
    sc <- free[1, ]
    if (!is.null(avoid)) {
      sc[
        abs(cand - avoid$k) < hw + avoid$hw & abs(free[2, ] - avoid$y) < 0.09
      ] <- -Inf
    }
    j <- which.max(sc)
    tibble(k = cand[j], y = free[2, j], free = free[1, j], hw = hw)
  }
  labs <- map_dfr(parts, \(pt) {
    place(filter(pl, part == pt), hw_of(pt)) %>%
      mutate(
        part = pt,
        leader = FALSE,
        y0 = NA_real_,
        y1 = NA_real_,
        xa = NA_real_
      )
  })
  for (pt in labs$part[labs$free < 0.06]) {
    x <- filter(pl, part == pt)
    hw <- hw_of(pt)
    r <- range(x$k)
    ok <- x$k >= r[1] + 0.03 * sp & x$k <= r[2] - 0.03 * sp
    xa <- x$k[ok][which.max((x$ymax - x$ymin)[ok])] # leader at the area's thickest point
    c0 <- min(max(xa, r[1] + hw), r[2] - hw)
    s <- abs(x$k - c0) <= hw # label window, as near the leader as fits
    bel <- match(pt, parts) > 1 # below it, unless it is the bottom area: then above
    ya <- approx(x$k, (x$ymin + x$ymax) / 2, xa)$y
    yl <- if (bel) min(x$ymin[s]) - 0.035 else max(x$ymax[s]) + 0.035
    labs[labs$part == pt, c("k", "y", "y0", "y1", "xa", "leader")] <- list(
      c0,
      yl,
      ya,
      yl + if (bel) 0.025 else -0.025,
      xa,
      TRUE
    )
    up <- parts[match(pt, parts) + if (bel) -1 else 1]
    labs[labs$part == up, c("k", "y", "free", "hw")] <- place(
      filter(pl, part == up),
      hw_of(up),
      filter(labs, part == pt)
    )
  }
  labs
}

# ---- against bioassay mortality and net age -------------------------------------------------------------------------
K0 <- 0.699
hE <- 2 # p_succeed_no_net; alpha_f[2]: East African huts
BW <- 0.01
tb <- hut_tables()
d <- read_draws()
i <- seq_along(d$alpha)
n_i <- length(i) # all draws
v <- function(x) x[i]
set.seed(11)
products <- net_type_products(tb, d, i)
W <- products$W
NU <- products$NU
lam_det <- v(d$lam_det)
lam_det_c <- v(d$lam_det_c)
lam_fed <- v(d$lam_fed)
lam_fed_c <- v(d$lam_fed_c)
zf <- d$zeta_fc[i, , drop = FALSE]
zd <- d$zeta_dc[i, , drop = FALSE] # powers on the pyrethroid and chlorfenapyr terms
p_succ_u <- exp(-exp(d$alpha_f[i, hE])) * exp(-exp(v(d$alpha)))
cs <- d$c_spl[i, ]
lam1 <- exp(cs[, ncol(cs)])
ell_B <- v(d$ell_B)
eta_chl <- v(d$eta_chl)
k_age <- 0.5
rho <- gambiae_scaling(d$lrc[i, , drop = FALSE]) # resistance scaling by region and outcome
parts <- c(
  "Fed successfully",
  "Entered and survived but blocked",
  "Entered but killed",
  "Repelled from entering"
) # bottom up
np <- length(parts)
fed_part <- parts[1]
part_cols <- setNames(c("#E41A1C", "#E0A85E", "#6A93BA", "#86AE6E"), parts)

for (AGE in c(FALSE, TRUE)) {
  if (!AGE) {
    # x = bioassay mortality k, new nets
    k_grid <- seq(0, 1, by = 0.01)
    R <- exp(cs %*% t(spline_basis(k_grid, ncol(cs)))) / lam1 # draws x k: fraction of the susceptible hazard left
    dp <- dpb <- dc <- 1
  } else {
    # x = net age t (years), k = k_age; draws x t
    k_grid <- seq(0, 3, by = 0.05)
    R <- as.vector(exp(cs %*% t(spline_basis(k_age, ncol(cs))))) /
      lam1 +
      0 * outer(rep(1, n_i), k_grid)
    dec <- function(Th) 2^(-outer(1 / v(Th), k_grid))
    dp <- dec(d$T_half[, 1])
    dpb <- dec(d$T_half[, 2])
    dc <- dec(d$T_half[, 3])
  }
  Chl <- eta_chl * dc + 0 * R
  # pyrethroid part of each net type for each outcome in region rg (phi: the region's PBO restoration)
  hp <- function(lev, rg, phi = 0) {
    map(rho[[rg]], function(r) {
      Ro <- R^r
      lam1 * (lev * Ro * dp + phi * (1 - Ro) * dpb)
    })
  }
  nets <- list(
    `Pyrethroid-only` = list(tk = "pyr", Hp = hp(1, "East"), Hc = 0 * R),
    PBO = list(tk = "pbo", Hp = hp(ell_B, "East", v(d$phi_E)), Hc = 0 * R),
    `PBO, West and Central` = list(
      tk = "pbo",
      Hp = hp(ell_B, "WC", v(d$phi)),
      Hc = 0 * R
    ),
    `Dual-AI` = list(tk = "dual", Hp = hp(1, "East"), Hc = Chl)
  )
  tag <- paste0("net_composition", if (AGE) "_age")
  # product-weighted parts (draws x x), bottom up
  probs <- function(n) {
    out <- rep(list(0), np)
    nu <- NU[[n$tk]]
    w <- W[[n$tk]]
    for (q in seq_along(w)) {
      f <- exp(nu[, q])
      Hk <- f * n$Hp$kill
      Hf <- f * n$Hp$feed
      He <- f * n$Hp$enter
      Hc <- f * n$Hc
      pe <- exp(-(lam_det * He^zd[, 1] + lam_det_c * Hc^zd[, 2]))
      ps <- exp(-(Hk + Hc))
      pf <- exp(-(lam_fed * Hf^zf[, 1] + lam_fed_c * Hc^zf[, 2]))
      x <- list(
        pe * ps * pf * p_succ_u / K0,
        pe * ps * (1 - pf * p_succ_u / K0),
        pe * (1 - ps),
        1 - pe
      )
      out <- map2(out, x, \(a, b) a + w[q] * b)
    }
    setNames(out, parts)
  }
  # composition given feeding prevented at rank u0: kernel weights over draws ranked by 1 - s_n0, at each x
  cond_comp <- function(pr, u0) {
    map_dfr(seq_along(k_grid), function(j) {
      u <- (rank(1 - pr[[fed_part]][, j], ties.method = "first") - 0.5) / n_i
      w <- dnorm(u, u0, BW)
      w <- w / sum(w)
      tibble(
        k = k_grid[j],
        part = parts,
        value = map_dbl(pr, \(m) sum(w * m[, j])),
        q_prev = quantile(1 - pr[[fed_part]][, j], u0),
        ess = 1 / sum(w^2)
      )
    })
  }
  comp <- imap_dfr(nets, function(n, nm) {
    pr <- probs(n)
    stopifnot(max(abs(Reduce(`+`, pr) - 1)) < 1e-10)
    bind_rows(
      cond_comp(pr, 0.975) %>% mutate(row = "Upper 95%"),
      tibble(
        k = rep(k_grid, each = np),
        part = rep(parts, length(k_grid)),
        value = as.vector(t(sapply(pr, colMeans)))
      ) %>%
        mutate(row = "Mean"),
      cond_comp(pr, 0.025) %>% mutate(row = "Lower 95%")
    ) %>%
      mutate(net = nm)
  }) %>%
    mutate(
      net = factor(net, names(nets)),
      row = factor(row, c("Mean", "Upper 95%", "Lower 95%")),
      part = factor(part, rev(parts))
    )
  # checks: parts sum to 1; the fed / blocked boundary (1 - fed) against the pointwise quantile of feeding prevented
  chk <- comp %>%
    filter(row != "Mean") %>%
    group_by(net, row, k) %>%
    summarise(
      total = sum(value),
      prevented = 1 - value[part == fed_part],
      q_prev = q_prev[1],
      ess = ess[1],
      .groups = "drop"
    )
  cat(
    tag,
    ": max |sum - 1|",
    signif(max(abs(chk$total - 1)), 3),
    "; max |kernel prevented - pointwise quantile|",
    signif(max(abs(chk$prevented - chk$q_prev)), 3),
    "; effective draws",
    round(range(chk$ess)),
    "; BW",
    BW,
    "\n"
  )
  # figure: hut-figure theme, muted colours (fed in full red), direct labels. Layers as ribbons between cumulative boundaries (bottom
  # up); Upper / Lower 95% rows washed out (fills blended 35% towards white), the Mean row in full colour. PBO column:
  # fills PBO East; dark grey dashed lines (washed out in the bound rows) the three internal layer boundaries of PBO West
  # and Central (same definitions, ranked by its own feeding prevented)
  cum <- comp %>%
    mutate(part = factor(as.character(part), parts)) %>%
    arrange(net, row, k, part) %>%
    group_by(net, row, k) %>%
    mutate(ymax = cumsum(value), ymin = ymax - value) %>%
    ungroup()
  main <- cum %>%
    filter(net != "PBO, West and Central") %>%
    mutate(net = droplevels(net))
  west <- cum %>%
    filter(net == "PBO, West and Central", part != parts[np]) %>%
    mutate(net = factor("PBO", levels(main$net)))
  # direct labels, Mean row, pyrethroid-only panel (direct_labels(), above)
  labs <- direct_labels(
    main %>% filter(row == "Mean", net == "Pyrethroid-only") %>% arrange(k),
    parts
  )
  labs <- labs %>%
    mutate(
      net = factor("Pyrethroid-only", levels(main$net)),
      row = factor("Mean", levels(main$row)),
      part = factor(part, parts)
    )
  fig <- ggplot(main, aes(k)) +
    geom_ribbon(
      data = filter(main, row == "Mean"),
      aes(ymin = ymin, ymax = ymax, fill = part),
      colour = NA
    ) +
    geom_ribbon(
      data = filter(main, row != "Mean") %>%
        mutate(fc = wash(part_cols[as.character(part)])),
      aes(ymin = ymin, ymax = ymax, group = part, fill = I(fc)),
      colour = NA
    ) +
    geom_line(
      data = west %>%
        mutate(lc = if_else(row == "Mean", line_col, wash(line_col))),
      aes(y = ymax, group = part, colour = I(lc)),
      linewidth = 0.4,
      linetype = "22"
    ) +
    geom_segment(
      data = filter(labs, leader),
      aes(x = xa, xend = xa, y = y0, yend = y1),
      colour = "grey10",
      linewidth = 0.3
    ) +
    geom_text(
      data = labs,
      aes(k, y, label = part),
      colour = "grey10",
      size = lab_size
    ) +
    facet_grid(row ~ net, switch = "y") +
    scale_fill_manual(values = part_cols, breaks = rev(parts), name = NULL) +
    scale_y_continuous(
      labels = scales::percent,
      expand = c(0, 0),
      name = NULL
    ) +
    coord_cartesian(ylim = c(0, 1)) +
    (if (AGE) {
      scale_x_continuous(
        breaks = 0:3,
        expand = c(0, 0),
        name = "Net age (years)"
      )
    } else {
      scale_x_continuous(
        labels = scales::percent,
        expand = c(0, 0),
        name = "Bioassay mortality"
      )
    }) +
    theme_classic(base_size = 9) +
    theme(
      strip.background = element_blank(),
      strip.text = element_text(face = "bold", size = 9),
      strip.placement = "outside",
      panel.spacing.x = unit(1.8, "lines"),
      panel.spacing.y = unit(0.8, "lines"),
      legend.position = "none",
      plot.margin = margin(5.5, 14, 5.5, 5.5)
    )
  ggsave(
    fig_file(paste0(tag, ".png")),
    fig,
    width = 7.2,
    height = 6.6,
    dpi = 300,
    bg = "white"
  )
  print(
    comp %>%
      filter(abs(k - if (AGE) 1 else 0.5) < 1e-9) %>%
      mutate(value = round(value, 3)) %>%
      pivot_wider(names_from = part, values_from = value) %>%
      select(net, row, all_of(parts)) %>%
      arrange(net, row),
    width = 200
  )
}

# ---- against Churcher et al. (2024) ---------------------------------------------------------------------------------
# the draws, products, hazards and resistance scalings of the part above (all draws)
bg_surv <- exp(-exp(d$alpha))
fed_u <- exp(-exp(d$alpha_f[, hE])) # background survival; feeding, untreated net
net_names <- c("Pyrethroid-only", "PBO", "PBO, West and Central", "Dual-AI")

# --- against bioassay survival: Churcher et al.'s classes, deterred merged into repelled --------------------------------------------------------------
k_grid <- seq(0, 1, by = 0.01)
R <- exp(cs %*% t(spline_basis(k_grid, ncol(cs)))) / lam1 # draws x k: fraction of the susceptible hazard left
Chl <- eta_chl + 0 * R
# pyrethroid part of each net type for each outcome in region rg (phi: the region's PBO restoration)
hp <- function(lev, rg, phi = 0) {
  map(rho[[rg]], function(r) {
    Ro <- R^r
    lam1 * (lev * Ro + phi * (1 - Ro))
  })
}
nets <- setNames(
  list(
    list(tk = "pyr", Hp = hp(1, "East"), Hc = 0 * R),
    list(tk = "pbo", Hp = hp(ell_B, "East", d$phi_E), Hc = 0 * R),
    list(tk = "pbo", Hp = hp(ell_B, "WC", d$phi), Hc = 0 * R),
    list(tk = "dual", Hp = hp(1, "East"), Hc = Chl)
  ),
  net_names
)
ms_parts <- c("Fed", "Killed", "Repelled") # malariasimulation's classes, bottom up
# product-weighted parts (draws x k), bottom up
probs <- function(n) {
  out <- rep(list(0), length(ms_parts))
  nu <- NU[[n$tk]]
  w <- W[[n$tk]]
  for (q in seq_along(w)) {
    f <- exp(nu[, q])
    Hk <- f * n$Hp$kill
    Hf <- f * n$Hp$feed
    He <- f * n$Hp$enter
    Hc <- f * n$Hc
    pe <- exp(-(lam_det * He^zd[, 1] + lam_det_c * Hc^zd[, 2]))
    ps <- exp(-(Hk + Hc))
    pf <- exp(-(lam_fed * Hf^zf[, 1] + lam_fed_c * Hc^zf[, 2]))
    x <- list(
      pe * bg_surv * ps * fed_u * pf,
      pe * (1 - bg_surv * ps),
      pe * bg_surv * ps * (1 - fed_u * pf) + 1 - pe
    )
    out <- map2(out, x, \(a, b) a + w[q] * b)
  }
  setNames(out, ms_parts)
}
ours <- imap_dfr(nets, function(n, nm) {
  pr <- probs(n)
  stopifnot(max(abs(Reduce(`+`, pr) - 1)) < 1e-10)
  tibble(
    k = 1 - rep(k_grid, each = length(ms_parts)),
    part = rep(ms_parts, length(k_grid)),
    value = as.vector(t(sapply(pr, colMeans))),
    net = nm,
    row = "Hazard model"
  )
})
churcher <- read_csv(
  "data/raw/churcher2024/outcome_stack_medians.csv",
  show_col_types = FALSE
) %>%
  mutate(
    net = c(
      `Pyrethroid-only` = "Pyrethroid-only",
      PBO = "PBO",
      `Pyrethroid-pyrrole` = "Dual-AI"
    )[net]
  ) %>%
  mutate(Repelled = Repelled + Deterred) %>%
  pivot_longer(all_of(ms_parts), names_to = "part", values_to = "value") %>%
  transmute(k = survival, part, value, net, row = "Churcher et al.")
vs_bioassay <- bind_rows(churcher, ours)

# --- against net age at k = 50%: malariasimulation's classes and decay ----------------------------------------------
t_grid <- seq(0, 3, by = 0.05)
ms_comp <- function(dn, rn) {
  tibble(
    k = rep(t_grid, 3),
    part = rep(c("Fed", "Killed", "Repelled"), each = length(t_grid)),
    value = c(1 - dn - rn, dn, rn)
  )
}
published <- imap_dfr(
  c(
    `Pyrethroid-only` = "pyrethroid_only_nets.csv",
    PBO = "pyrethroid_pbo_nets.csv",
    `Dual-AI` = "pyrethroid_pyrrole_nets.csv"
  ),
  function(f, nm) {
    x <- read_csv(
      file.path("data/raw/churcher2024", f),
      show_col_types = FALSE,
      name_repair = "unique_quiet"
    ) %>%
      filter(abs(resistance - (1 - k_age)) < 1e-9)
    stopifnot(nrow(x) == 1) # gamman: the mean lifetime in years, so malariasimulation's gamman is 365 gamman days
    e <- exp(-t_grid / x$gamman)
    ms_comp(x$dn0 * e, (x$rn0 - 0.24) * e + 0.24) %>% mutate(net = nm)
  }
)
nd <- read_csv(
  file.path(fig5_dir, "net_draws_east.csv"),
  show_col_types = FALSE
) %>%
  filter(abs(k - k_age) < 1e-9)
sim <- imap_dfr(
  c(
    `Pyrethroid-only` = "pyr",
    PBO = "pbo_east",
    `PBO, West and Central` = "pbo_west",
    `Dual-AI` = "dual"
  ),
  function(ty, nm) {
    dn0 <- nd[[paste0("dn0_", ty)]]
    rn0 <- nd[[paste0("rn0_", ty)]]
    gm <- nd[[paste0("gamman_", ty)]]
    rnm <- nd[[paste0("rnm_", ty)]]
    E <- exp(-outer(1 / gm, t_grid * year))
    ms_comp(colMeans(dn0 * E), colMeans((rn0 - rnm) * E + rnm)) %>%
      mutate(net = nm)
  }
)
vs_age <- bind_rows(
  published %>% mutate(row = "Churcher et al."),
  sim %>% mutate(row = "Hazard model")
)

# --- figure: hut-figure theme, muted colours, direct labels; layers as ribbons between cumulative boundaries --------
# one part (two rows); column titles in the top part only
plot_comp <- function(comp, parts, rows, xlab, strips) {
  np <- length(parts)
  part_cols <- setNames(
    c(Fed = "#C0625A", Repelled = "#E0A85E", Killed = "#6A93BA")[parts],
    parts
  )
  cum <- comp %>%
    mutate(
      part = factor(part, parts),
      net = factor(net, net_names),
      row = factor(row, rows)
    ) %>%
    arrange(net, row, k, part) %>%
    group_by(net, row, k) %>%
    mutate(ymax = cumsum(value), ymin = ymax - value) %>%
    ungroup()
  main <- cum %>%
    filter(net != "PBO, West and Central") %>%
    mutate(net = droplevels(net))
  west <- cum %>%
    filter(net == "PBO, West and Central", part != parts[np]) %>%
    mutate(net = factor("PBO", levels(main$net)))
  # direct labels, first row (ours), pyrethroid-only panel (direct_labels(), above)
  labs <- direct_labels(
    main %>% filter(row == rows[1], net == "Pyrethroid-only") %>% arrange(k),
    parts
  )
  labs <- labs %>%
    mutate(
      net = factor("Pyrethroid-only", levels(main$net)),
      row = factor(rows[1], rows),
      part = factor(part, parts)
    )
  ggplot(main, aes(k)) +
    geom_ribbon(aes(ymin = ymin, ymax = ymax, fill = part), colour = NA) +
    geom_line(
      data = west,
      aes(y = ymax, group = part),
      colour = line_col,
      linewidth = 0.4,
      linetype = "22"
    ) +
    geom_segment(
      data = filter(labs, leader),
      aes(x = xa, xend = xa, y = y0, yend = y1),
      colour = "grey10",
      linewidth = 0.3
    ) +
    geom_text(
      data = labs,
      aes(k, y, label = part),
      colour = "grey10",
      size = lab_size
    ) +
    facet_grid(
      row ~ net,
      switch = "y",
      labeller = labeller(row = label_wrap_gen(18))
    ) + # long row labels on two lines
    scale_fill_manual(values = part_cols, breaks = rev(parts), name = NULL) +
    scale_y_continuous(
      labels = scales::percent,
      expand = c(0, 0),
      name = NULL
    ) +
    coord_cartesian(ylim = c(0, 1)) +
    xlab +
    theme_classic(base_size = 9) +
    theme(
      strip.background = element_blank(),
      strip.text = element_text(face = "bold", size = 9),
      strip.placement = "outside",
      panel.spacing.x = unit(1.8, "lines"),
      panel.spacing.y = unit(0.8, "lines"),
      legend.position = "none",
      plot.margin = margin(5.5, 14, 5.5, 5.5)
    ) +
    (if (!strips) theme(strip.text.x = element_blank()))
}
fig <- plot_comp(
  vs_bioassay,
  ms_parts,
  c("Hazard model", "Churcher et al."),
  scale_x_continuous(
    labels = scales::percent,
    expand = c(0, 0),
    name = "Bioassay survival"
  ),
  TRUE
) /
  plot_spacer() /
  plot_comp(
    vs_age,
    ms_parts,
    c("Hazard model", "Churcher et al."),
    scale_x_continuous(
      breaks = 0:3,
      expand = c(0, 0),
      name = "Net age (years)"
    ),
    FALSE
  ) +
  plot_layout(heights = c(1, 0.08, 1))
ggsave(
  fig_file("net_composition_vs_churcher.png"),
  fig,
  width = 7.2,
  height = 9.2,
  dpi = 300,
  bg = "white"
)
# values at bioassay survival 50% and at net age 1 year
print(
  bind_rows(
    vs_bioassay %>% filter(abs(k - 0.5) < 1e-9) %>% mutate(x = "survival 50%"),
    vs_age %>% filter(abs(k - 1) < 1e-9) %>% mutate(x = "age 1 y")
  ) %>%
    mutate(value = round(value, 3)) %>%
    pivot_wider(names_from = part, values_from = value) %>%
    select(x, net, row, all_of(rev(ms_parts))) %>%
    arrange(x, net, row),
  n = 50,
  width = 200
)
