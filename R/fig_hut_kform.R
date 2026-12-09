# The k-form comparison (supplement notes, not in git): the evidence table, then
# the panels.
#   Rscript R/fig_hut_kform.R   writes
#                               temporary/hut_model/results/kform_evidence.csv
#                               (and a copy in STATS) and FIGS/kform_panels.png
#
# Evidence table: the stepping-stone log marginal likelihoods (R/fit_hut_model.R
# rung, ml; ml/<fit>.csv) of the five k-form fits (KFORM_FITS), their
# differences from the best (d, nats) and posterior model probabilities with
# equal prior weights (w).
#
# Panels of the k-form comparison: hut mortality of unused dual-AI and
# pyrethroid-only nets under the k forms, from the mortality-only k-form fits
# (KFORM_FITS). Columns: spline, linear, and Churcher et al. refitted, with
# their curves at their medians (the fixed model) dashed and, behind, Nash et
# al.'s logistic in Churcher et al.'s model (orange) in that column; posterior
# model probabilities (equal prior weights over the five models; the evidence
# table above) in the column titles. Caption: supplement notes (not in git).
# Rows, unused nets at a typical trial (all trial, site and arm effects 0), 72
# h: (1) dual-AI / pyrethroid-only hut mortality against bioassay mortality k;
# (2) dual-AI against pyrethroid-only hut mortality (each draw's dual-AI
# mortality interpolated at fixed pyrethroid-only mortality over the draws
# covering it, shown where at least half do); (3) dual-AI and (4)
# pyrethroid-only hut mortality against k. Posterior mean and pointwise 95%
# interval (2000 draws). Spline and linear: killing of the An. gambiae complex
# in West and Central Africa (resistance scaling 1), background e^alpha
# included, each net type's killing the survey-weighted average over its
# products (as R/fig_hut_fit.R). Churcher columns: their curves as the model
# uses them (each draw's a, b or beta_N, alpha_N, and alpha_1, alpha_2), treated
# arms without background, no product effects; dashed, their curves at their
# medians, as they define them: hut mortality, no background added. Data: unused
# arms with 72 h counts (24 h-only arms, squares, their 24 h counts); points at
# the posterior mean k of the arm's population (of the column's fit) with its
# 95% interval, vertical Jeffreys 95% interval of the raw proportion, size by
# mosquitoes, open = population without own bioassays; data under the ribbon,
# mean line on top. Pairs: a trial's dual-AI arm with its pyrethroid-only arms
# of the same pyrethroid (else all), pooled; row 1 at the dual-AI arm's k,
# vertical 95% Monte Carlo interval of the ratio (independent Jeffreys Beta
# draws of both proportions, 10^4), row 2 with Jeffreys intervals on both axes
# from the pooled counts.
suppressMessages({
  library(tidyverse)
  library(patchwork)
})
source("R/hut_model_functions.R")

# ---- evidence table ----------------------------------------------------------
ev <- map_dfr(
  unname(KFORM_FITS),
  ~ read_csv(
    file.path(HUT_TMP, "ml", paste0(.x, ".csv")),
    show_col_types = FALSE
  ) %>%
    mutate(model = .x)
) %>%
  mutate(d = log_ml - max(log_ml), w = exp(d) / sum(exp(d)))
write_step(ev, "kform_evidence.csv")
print(
  ev %>%
    transmute(
      model,
      log_ml = round(log_ml, 1),
      se = round(se, 1),
      d = round(d, 1),
      w = signif(w, 2),
      min_ess = round(min_ess),
      rejections,
      max_rhat_ll = round(max_rhat_ll, 3)
    ) %>%
    as.data.frame()
)

# ---- panels ------------------------------------------------------------------
tb <- hut_tables()
ch <- tb$churcher
cols <- c(
  spline = KFORM_FITS[["spline"]],
  linear = KFORM_FITS[["linear"]],
  cfree = KFORM_FITS[["churcher_refit"]],
  nash = KFORM_FITS[["nash_logistic"]]
)
# column titles: posterior model probabilities, the Churcher column's the
# largest of its three models
w <- function(f) ev$w[match(f, ev$model)]
pct <- function(w) {
  if (w < 0.001) {
    "<0.1%"
  } else if (w < 0.01) {
    "<1%"
  } else {
    sprintf("%.0f%%", 100 * w)
  }
}
w_ch <- w(KFORM_FITS[c("churcher_fixed", "churcher_refit", "nash_logistic")])
labels <- c(
  spline = sprintf("Hazard model (%s)", pct(w(cols[["spline"]]))),
  linear = sprintf("Linear hazard model (%s)", pct(w(cols[["linear"]]))),
  cfree = sprintf(
    "Nash/Churcher models (%s)",
    if (max(w_ch) < 0.001) {
      "all <0.1%"
    } else {
      paste(sapply(w_ch, pct), collapse = ", ")
    }
  )
)
green_line <- "#3D5A3A"
green_pale <- "#B7CDB0" # all rows in one muted green
orange_line <- "#B0703A"
orange_pale <- "#E9CBAA" # Nash et al.'s logistic, behind
sd <- readRDS(file.path(
  HUT_TMP,
  "model_data",
  paste0(cols[["spline"]], ".rds")
)) # arm order and latents (identical in all k-form fits)
wts <- tb$weights
pidx <- tb$index
k_grid <- seq(0.005, 1, by = 0.005)
u_grid <- seq(0.005, 1, by = 0.005)

# model curves and each fit's k draws
fit_k <- list()
curves <- map_dfr(names(cols), function(m) {
  d <- read_draws(cols[[m]])
  fit_k[[m]] <<- d$k
  set.seed(11)
  i <- round(seq(1, length(d$alpha), length.out = 2000))
  chf <- m %in% c("cfree", "nash")
  # Churcher et al., Nash et al.: no background on treated arms
  bg <- if (chf) 0 else exp(d$alpha[i])
  # pyrethroid-only hut mortality: Churcher et al.'s 1 / (1 + (k / b)^-a), Nash
  # et al.'s inv_logit(beta_N (k - alpha_N))
  Pk <- switch(
    m,
    cfree = plogis(d$chf_a[i] * outer(-log(d$chf_b[i]), log(k_grid), "+")),
    nash = plogis(d$nash_beta[i] * outer(-d$nash_alpha[i], k_grid, "+"))
  )
  hp <- switch(
    m,
    spline = exp(d$c_spl[i, ] %*% t(spline_basis(k_grid, ncol(d$c_spl)))),
    linear = d$eta0[i] + outer(d$eta1[i], k_grid),
    -log1p(-Pk)
  )
  hd <- if (chf) {
    -log1p(-plogis(d$chf_al1[i] + d$chf_al2[i] * Pk))
  } else {
    hp + d$eta_chl[i]
  }
  # product effects (spline, linear): survey-weighted average over each type's
  # products; Churcher et al.: none
  nu_of <- function(type) {
    w <- filter(wts, type == .env$type)
    list(
      nu = if (chf) {
        matrix(0, length(i), nrow(w))
      } else {
        product_nu(d, i, w, pidx)
      },
      w = w$weight / sum(w$weight)
    )
  }
  wk <- function(H, x) {
    Reduce(
      `+`,
      lapply(seq_along(x$w), \(q) {
        x$w[q] * -expm1(-(bg + H + expm1(x$nu[, q]) * H))
      })
    )
  }
  mp <- wk(hp, nu_of("Pyrethroid-only"))
  md <- wk(hd, nu_of("Dual-AI"))
  summ <- function(v, row) {
    tibble(
      row = row,
      x = k_grid,
      mean = colMeans(v),
      lo = apply(v, 2, quantile, 0.025),
      hi = apply(v, 2, quantile, 0.975)
    )
  }
  md_u <- t(sapply(seq_along(i), function(j) {
    approx(mp[j, ], md[j, ], xout = u_grid)$y
  }))
  cover <- colMeans(!is.na(md_u)) >= 0.5
  paired <- tibble(
    row = "paired",
    x = u_grid,
    mean = colMeans(md_u, na.rm = TRUE),
    lo = apply(md_u, 2, quantile, 0.025, na.rm = TRUE),
    hi = apply(md_u, 2, quantile, 0.975, na.rm = TRUE)
  )[cover, ]
  bind_rows(
    summ(md / mp, "ratio"),
    paired,
    summ(md, "dual"),
    summ(mp, "pyr")
  ) %>%
    mutate(model = m)
})
# Churcher et al.'s curves at their medians, as they define them: no background
# added
P <- 1 / (1 + (k_grid / ch$churcher_b)^(-ch$churcher_a))
m_D <- plogis(ch$alpha_1 + ch$alpha_2 * P)
churcher <- bind_rows(
  tibble(row = "ratio", x = k_grid, y = m_D / P),
  tibble(row = "paired", x = P, y = m_D),
  tibble(row = "dual", x = k_grid, y = m_D),
  tibble(row = "pyr", x = k_grid, y = P)
) %>%
  mutate(model = "cfree")

# data
arms <- tb$arms
stopifnot(nrow(arms) == sd$A)
# arms with 72 h counts use them; 24 h-only arms (squares) their 24 h counts, on
# the same axes (scales differ)
new <- arms %>%
  mutate(lat = sd$lat_a, has_bio = lat %in% sd$lat_b) %>%
  filter(
    age_years == 0,
    !is.na(d72) | !is.na(d24),
    type %in% c("pyrethroid", "dual")
  ) %>%
  mutate(tp = if_else(is.na(d72), "24 h only", "72 h"), dd = coalesce(d72, d24))
pairs <- new %>%
  filter(type == "dual") %>%
  select(trial, lat, has_bio, tp, pyrethroid, n_d = n, d_d = dd) %>%
  inner_join(
    new %>%
      filter(type == "pyrethroid") %>%
      select(trial, tp, pyr = pyrethroid, n_p = n, d_p = dd),
    by = c("trial", "tp"),
    relationship = "many-to-many"
  ) %>%
  group_by(trial, lat, has_bio, tp, pyrethroid, n_d, d_d) %>%
  filter(if (any(pyr == pyrethroid)) pyr == pyrethroid else TRUE) %>%
  summarise(n_p = sum(n_p), d_p = sum(d_p), .groups = "drop") %>%
  mutate(n = n_d + n_p)
jlo <- function(x, n) qbeta(0.025, x + 0.5, n - x + 0.5)
jhi <- function(x, n) qbeta(0.975, x + 0.5, n - x + 0.5)
# ratio intervals: Monte Carlo from independent Jeffreys posteriors of the
# dual-AI arm and its pooled pyrethroid-only arms
set.seed(7)
rq <- t(mapply(
  function(dd, nd, dp, np) {
    quantile(
      rbeta(1e4, dd + 0.5, nd - dd + 0.5) / rbeta(1e4, dp + 0.5, np - dp + 0.5),
      c(0.025, 0.975)
    )
  },
  pairs$d_d,
  pairs$n_d,
  pairs$d_p,
  pairs$n_p
))
pairs <- mutate(pairs, r_lo = rq[, 1], r_hi = rq[, 2])
points <- map_dfr(setdiff(names(cols), "nash"), function(m) {
  kd <- fit_k[[m]]
  km <- colMeans(kd)
  klo <- apply(kd, 2, quantile, 0.025)
  khi <- apply(kd, 2, quantile, 0.975)
  bind_rows(
    pairs %>%
      transmute(
        row = "ratio",
        x = km[lat],
        xmin = klo[lat],
        xmax = khi[lat],
        y = (d_d / n_d) / (d_p / n_p),
        ymin = r_lo,
        ymax = r_hi,
        n,
        has_bio,
        tp
      ),
    pairs %>%
      transmute(
        row = "paired",
        x = d_p / n_p,
        xmin = jlo(d_p, n_p),
        xmax = jhi(d_p, n_p),
        y = d_d / n_d,
        ymin = jlo(d_d, n_d),
        ymax = jhi(d_d, n_d),
        n,
        has_bio,
        tp
      ),
    new %>%
      filter(type == "dual") %>%
      transmute(
        row = "dual",
        x = km[lat],
        xmin = klo[lat],
        xmax = khi[lat],
        y = dd / n,
        ymin = jlo(dd, n),
        ymax = jhi(dd, n),
        n,
        has_bio,
        tp
      ),
    new %>%
      filter(type == "pyrethroid") %>%
      transmute(
        row = "pyr",
        x = km[lat],
        xmin = klo[lat],
        xmax = khi[lat],
        y = dd / n,
        ymin = jlo(dd, n),
        ymax = jhi(dd, n),
        n,
        has_bio,
        tp
      )
  ) %>%
    mutate(sh = paste(tp, has_bio), model = m)
})

panel_row <- function(r, ylab, xlab, ylim, ref = NULL, top = FALSE) {
  lv <- function(x) mutate(x, model = factor(labels[model], levels = labels))
  cv <- lv(filter(curves, row == r, model != "nash"))
  pt <- lv(filter(points, row == r))
  chl <- lv(filter(churcher, row == r))
  nv <- lv(
    filter(curves, row == r, model == "nash") %>% mutate(model = "cfree")
  ) # in the Churcher column
  p <- ggplot(cv, aes(x)) +
    ref +
    geom_linerange(
      data = pt,
      aes(y = y, xmin = xmin, xmax = xmax),
      colour = grey(0.8),
      linewidth = 0.25,
      inherit.aes = FALSE
    ) +
    geom_linerange(
      data = filter(pt, !is.na(ymin)),
      aes(x = x, ymin = ymin, ymax = ymax),
      colour = grey(0.8),
      linewidth = 0.25,
      inherit.aes = FALSE
    ) +
    geom_point(
      data = pt,
      aes(x, y, size = n, shape = sh),
      colour = grey(0.6),
      fill = "white",
      stroke = 0.4,
      inherit.aes = FALSE
    ) +
    geom_ribbon(
      data = nv,
      aes(ymin = lo, ymax = hi),
      fill = orange_pale,
      alpha = 0.6
    ) +
    geom_line(data = nv, aes(y = mean), colour = orange_line, linewidth = 0.6) +
    geom_ribbon(aes(ymin = lo, ymax = hi), fill = green_pale, alpha = 0.6) +
    geom_line(
      data = chl,
      aes(x, y),
      linetype = "42",
      colour = grey(0.25),
      linewidth = 0.5
    ) +
    geom_line(aes(y = mean), colour = green_line, linewidth = 0.7) +
    facet_wrap(~model, nrow = 1) +
    scale_shape_manual(
      values = c(
        `72 h TRUE` = 16,
        `72 h FALSE` = 21,
        `24 h only TRUE` = 15,
        `24 h only FALSE` = 22
      ),
      guide = "none"
    ) +
    scale_size_area(
      max_size = 3,
      limits = c(0, max(points$n)),
      guide = "none"
    ) +
    scale_x_continuous(labels = scales::percent, breaks = c(0, 0.5, 1)) +
    coord_cartesian(xlim = c(0, 1), ylim = ylim, expand = FALSE) +
    labs(x = xlab, y = ylab) +
    theme_classic(base_size = 10) +
    theme(
      strip.background = element_blank(),
      strip.text = element_text(face = "bold", size = 9),
      panel.spacing.x = unit(1.4, "lines"),
      axis.title.y = element_text(vjust = 0)
    ) # titles against the axis
  if (!top) {
    p <- p + theme(strip.text = element_blank())
  }
  p
}
pct_y <- scale_y_continuous(labels = scales::percent)
fig <- panel_row(
  "ratio",
  "Dual AI / pyrethroid-only\n hut mortality ratio",
  "Bioassay mortality",
  c(0, 6),
  geom_hline(yintercept = 1, linetype = "11", colour = grey(0.65)),
  top = TRUE
) /
  (panel_row(
    "paired",
    "Dual-AI hut mortality",
    "Pyrethroid-only hut mortality",
    c(0, 1),
    geom_abline(slope = 1, intercept = 0, linetype = "11", colour = grey(0.65))
  ) +
    pct_y) /
  (panel_row("dual", "Dual-AI hut mortality", "Bioassay mortality", c(0, 1)) +
    pct_y) /
  (panel_row(
    "pyr",
    "Pyrethroid-only hut mortality",
    "Bioassay mortality",
    c(0, 1)
  ) +
    pct_y)
ggsave(
  fig_file("kform_panels.png"),
  fig,
  width = 8.6,
  height = 11,
  dpi = 220,
  bg = "white"
)
