# Panels of the k-form comparison with the Nash et al. (2021) logistic added: hut mortality of unused dual-AI and
# pyrethroid-only nets under the k forms, from the mortality-only k-form fits (KFORM_FITS). Columns: spline, linear, and
# Churcher et al. refitted, with their published curves (at their medians, the fixed model) dashed in that column, and
# behind them, in orange, the Nash et al. logistic fit (k_form 5: Churcher et al.'s model with Nash et al.'s logistic
# pyrethroid-only curve), with its stepping-stone log marginal likelihood in the column title. Posterior model
# probabilities (w) in the column titles are over the four models without the Nash et al. logistic (equal prior
# weights; ml/<fit>.csv), as in the figure without it; the Churcher column is labelled with both. Rows,
# unused nets at a typical trial (all trial, site and arm effects 0), 72 h: (1) dual-AI / pyrethroid-only hut mortality
# against bioassay mortality k; (2) dual-AI against pyrethroid-only hut mortality (each draw's dual-AI mortality
# interpolated at fixed pyrethroid-only mortality over the draws covering it, shown where at least half do); (3) dual-AI
# and (4) pyrethroid-only hut mortality against k. Posterior mean and pointwise 95% interval (2000 draws). Spline and
# linear: killing of the An. gambiae complex in West and Central Africa (resistance scaling 1), background e^alpha
# included, each net type's killing the survey-weighted average over its products (as plot_fit.R). Churcher columns:
# their curves as the model uses them (each draw's a, b, alpha_1, alpha_2; Nash et al.: beta_N, alpha_N, alpha_1,
# alpha_2), treated arms without background, no product effects; dashed, their curves at their medians, as they define
# them: hut mortality, no background added.
# Data: unused arms with 72 h counts (24 h-only arms, squares, their 24 h counts); points at the posterior mean k of the
# arm's population (of the column's fit) with its 95% interval, vertical Jeffreys 95% interval of the raw proportion,
# size by mosquitoes, open = population without own bioassays; data under the ribbon, mean line on top. Pairs: a
# trial's dual-AI arm with its pyrethroid-only arms of the same pyrethroid (else all), pooled; row 1 at the dual-AI
# arm's k, vertical 95% Monte Carlo interval of the ratio (independent Jeffreys Beta draws of both proportions, 10^4),
# row 2 with Jeffreys intervals on both axes from the pooled counts.
#   Rscript analysis/hut_model/checks/plot_kform_panels_nash.R   writes figures/kform_panels_nash.png
suppressMessages({library(tidyverse); library(patchwork)})
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
source(file.path(HUT, "R/pyr_hazard.R"))   # spline_basis(), churcher_h(), nash_h()
rd <- function(...) read_csv(file.path(...), show_col_types = FALSE)
ch <- rd(HUT, "data/churcher_scenario.csv")
cols <- c(spline = KFORM_FITS[["spline"]], linear = KFORM_FITS[["linear"]], cfree = KFORM_FITS[["churcher_refit"]],
          nash = KFORM_FITS[["nash_logistic"]])
ml <- map_dfr(KFORM_FITS, ~ rd(HUT_OUT, "ml", paste0(.x, ".csv")) %>% mutate(model = .x))
ev <- filter(ml, model != KFORM_FITS[["nash_logistic"]]) %>% mutate(w = exp(log_ml - max(log_ml)) / sum(exp(log_ml - max(log_ml))))
wlab <- function(f) { w <- ev$w[ev$model == f]; if (w < 0.001) "w < 0.1%" else sprintf("w = %s%%", trimws(formatC(100 * w, format = "fg", digits = 2))) }
mllab <- function(f) sprintf("log ML %.1f", ml$log_ml[ml$model == f])
labels <- c(spline = paste0("Spline\n", wlab(cols[["spline"]])), linear = paste0("Linear\n", wlab(cols[["linear"]])),
            cfree = paste0("Churcher et al.\nrefitted: ", wlab(cols[["cfree"]]), "\nfixed (dashed): ", wlab(KFORM_FITS[["churcher_fixed"]]),
                           "\nNash et al. logistic (orange):\n", mllab(cols[["nash"]])))
green_line <- "#3D5A3A"; green_pale <- "#B7CDB0"   # all rows in one muted green
orange_line <- "#B0703A"; orange_pale <- "#E9CBAA"   # the Nash et al. logistic, behind
sd <- readRDS(file.path(HUT_OUT, "stan_data", paste0(cols[["spline"]], ".rds")))   # arm order and latents (identical in all k-form fits)
wts <- rd(HUT, "data/survey_product_weights.csv"); pidx <- rd(HUT, "data/product_index.csv")
k_grid <- seq(0.005, 1, by = 0.005); u_grid <- seq(0.005, 1, by = 0.005)

# model curves and each fit's k draws
fit_k <- list()
curves <- map_dfr(names(cols), function(m) {
  d <- readRDS(file.path(HUT_OUT, "fits", paste0(cols[[m]], ".rds")))$draws
  d <- map(d, ~ if (length(dim(.x)) == 1) as.vector(.x) else .x)
  fit_k[[m]] <<- d$k
  set.seed(11)
  i <- round(seq(1, length(d$alpha), length.out = 2000))
  chf <- m %in% c("cfree", "nash")
  bg <- if (chf) 0 else exp(d$alpha[i])   # Churcher et al., Nash et al.: no background on treated arms
  if (chf) {
    v <- function(x) as.vector(x)[i]
    h <- if (m == "cfree") churcher_h(cbind(v(d$chf_a), v(d$chf_b), v(d$chf_al1), v(d$chf_al2)), k_grid) else
      nash_h(cbind(v(d$nash_beta), v(d$nash_alpha), v(d$chf_al1), v(d$chf_al2)), k_grid)
  }
  hp <- switch(m, spline = exp(d$c_spl[i, ] %*% t(spline_basis(k_grid, ncol(d$c_spl)))),
               linear = d$eta0[i] + outer(d$eta1[i], k_grid),
               cfree = , nash = h$HP)
  hd <- if (chf) h$HD else hp + d$eta_chl[i]
  # product effects (spline, linear): survey-weighted average over each type's products; Churcher et al.: none
  nu_of <- function(type) {
    w <- filter(wts, type == .env$type)
    nu <- sapply(seq_len(nrow(w)), \(q) if (chf) rep(0, length(i)) else if (w$in_huts[q])
      as.vector(d$sigma_nu)[i] * d$z_nu[i, pidx$p[match(w$product[q], pidx$product)]] else as.vector(d$sigma_nu)[i] * rnorm(length(i)))
    list(nu = matrix(nu, nrow = length(i)), w = w$weight / sum(w$weight))
  }
  wk <- function(H, x) Reduce(`+`, lapply(seq_along(x$w), \(q) x$w[q] * -expm1(-(bg + H + expm1(x$nu[, q]) * H))))
  mp <- wk(hp, nu_of("Pyrethroid-only")); md <- wk(hd, nu_of("Dual-AI"))
  summ <- function(v, row) tibble(row = row, x = k_grid, mean = colMeans(v), lo = apply(v, 2, quantile, 0.025),
                                  hi = apply(v, 2, quantile, 0.975))
  md_u <- t(sapply(seq_along(i), function(j) approx(mp[j, ], md[j, ], xout = u_grid)$y))
  cover <- colMeans(!is.na(md_u)) >= 0.5
  paired <- tibble(row = "paired", x = u_grid, mean = colMeans(md_u, na.rm = TRUE),
                   lo = apply(md_u, 2, quantile, 0.025, na.rm = TRUE), hi = apply(md_u, 2, quantile, 0.975, na.rm = TRUE))[cover, ]
  bind_rows(summ(md / mp, "ratio"), paired, summ(md, "dual"), summ(mp, "pyr")) %>% mutate(model = m)
})
# Churcher et al.'s published curves at their medians, as they define them: no background added
P <- 1 / (1 + (k_grid / ch$churcher_b)^(-ch$churcher_a)); m_D <- plogis(ch$alpha_1 + ch$alpha_2 * P)
churcher <- bind_rows(tibble(row = "ratio", x = k_grid, y = m_D / P), tibble(row = "paired", x = P, y = m_D),
                      tibble(row = "dual", x = k_grid, y = m_D), tibble(row = "pyr", x = k_grid, y = P)) %>% mutate(model = "cfree")

# data
arms <- rd(HUT_OUT, "stan_data/tables/arms.csv")
stopifnot(nrow(arms) == sd$A)
# arms with 72 h counts use them; 24 h-only arms (squares) their 24 h counts, on the same axes (scales differ)
new <- arms %>% mutate(lat = sd$lat_a, has_bio = lat %in% sd$lat_b) %>%
  filter(age_years == 0, !is.na(d72) | !is.na(d24), type %in% c("pyrethroid", "dual")) %>%
  mutate(tp = if_else(is.na(d72), "24 h only", "72 h"), dd = coalesce(d72, d24))
pairs <- new %>% filter(type == "dual") %>% select(trial, lat, has_bio, tp, pyrethroid, n_d = n, d_d = dd) %>%
  inner_join(new %>% filter(type == "pyrethroid") %>% select(trial, tp, pyr = pyrethroid, n_p = n, d_p = dd),
             by = c("trial", "tp"), relationship = "many-to-many") %>%
  group_by(trial, lat, has_bio, tp, pyrethroid, n_d, d_d) %>%
  filter(if (any(pyr == pyrethroid)) pyr == pyrethroid else TRUE) %>%
  summarise(n_p = sum(n_p), d_p = sum(d_p), .groups = "drop") %>% mutate(n = n_d + n_p)
jlo <- function(x, n) qbeta(0.025, x + 0.5, n - x + 0.5); jhi <- function(x, n) qbeta(0.975, x + 0.5, n - x + 0.5)
# ratio intervals: Monte Carlo from independent Jeffreys posteriors of the dual-AI arm and its pooled pyrethroid-only arms
set.seed(7)
rq <- t(mapply(function(dd, nd, dp, np) quantile(rbeta(1e4, dd + 0.5, nd - dd + 0.5) / rbeta(1e4, dp + 0.5, np - dp + 0.5),
                                                 c(0.025, 0.975)), pairs$d_d, pairs$n_d, pairs$d_p, pairs$n_p))
pairs <- mutate(pairs, r_lo = rq[, 1], r_hi = rq[, 2])
cat("ratio intervals cut by the 0-6 limit:", sum(pairs$r_hi > 6), "of", nrow(pairs), "(points above 6:", sum(pairs$d_d / pairs$n_d / (pairs$d_p / pairs$n_p) > 6), ")\n")
points <- map_dfr(setdiff(names(cols), "nash"), function(m) {
  kd <- fit_k[[m]]; km <- colMeans(kd); klo <- apply(kd, 2, quantile, 0.025); khi <- apply(kd, 2, quantile, 0.975)
  bind_rows(
    pairs %>% transmute(row = "ratio", x = km[lat], xmin = klo[lat], xmax = khi[lat], y = (d_d / n_d) / (d_p / n_p),
                        ymin = r_lo, ymax = r_hi, n, has_bio, tp),
    pairs %>% transmute(row = "paired", x = d_p / n_p, xmin = jlo(d_p, n_p), xmax = jhi(d_p, n_p), y = d_d / n_d,
                        ymin = jlo(d_d, n_d), ymax = jhi(d_d, n_d), n, has_bio, tp),
    new %>% filter(type == "dual") %>% transmute(row = "dual", x = km[lat], xmin = klo[lat], xmax = khi[lat], y = dd / n,
                                                 ymin = jlo(dd, n), ymax = jhi(dd, n), n, has_bio, tp),
    new %>% filter(type == "pyrethroid") %>% transmute(row = "pyr", x = km[lat], xmin = klo[lat], xmax = khi[lat], y = dd / n,
                                                       ymin = jlo(dd, n), ymax = jhi(dd, n), n, has_bio, tp)) %>%
    mutate(sh = paste(tp, has_bio), model = m)
})
print(count(pairs, tp)); print(count(new, type, tp))

panel_row <- function(r, ylab, xlab, ylim, ref = NULL, top = FALSE) {
  lv <- function(x) mutate(x, model = factor(labels[model], levels = labels))
  cv <- lv(filter(curves, row == r, model != "nash")); pt <- lv(filter(points, row == r)); chl <- lv(filter(churcher, row == r))
  nv <- lv(filter(curves, row == r, model == "nash") %>% mutate(model = "cfree"))   # in the Churcher column
  p <- ggplot(cv, aes(x)) + ref +
    geom_linerange(data = pt, aes(y = y, xmin = xmin, xmax = xmax), colour = grey(0.8), linewidth = 0.25, inherit.aes = FALSE) +
    geom_linerange(data = filter(pt, !is.na(ymin)), aes(x = x, ymin = ymin, ymax = ymax), colour = grey(0.8), linewidth = 0.25,
                   inherit.aes = FALSE) +
    geom_point(data = pt, aes(x, y, size = n, shape = sh), colour = grey(0.6), fill = "white", stroke = 0.4,
               inherit.aes = FALSE) +
    geom_ribbon(data = nv, aes(ymin = lo, ymax = hi), fill = orange_pale, alpha = 0.6) +
    geom_line(data = nv, aes(y = mean), colour = orange_line, linewidth = 0.6) +
    geom_ribbon(aes(ymin = lo, ymax = hi), fill = green_pale, alpha = 0.6) +
    geom_line(data = chl, aes(x, y), linetype = "42", colour = grey(0.25), linewidth = 0.5) +
    geom_line(aes(y = mean), colour = green_line, linewidth = 0.7) +
    facet_wrap(~ model, nrow = 1) +
    scale_shape_manual(values = c(`72 h TRUE` = 16, `72 h FALSE` = 21, `24 h only TRUE` = 15, `24 h only FALSE` = 22),
                       breaks = c("72 h TRUE", "24 h only TRUE"), labels = c("72 h", "24 h only"), name = NULL) +
    scale_size_area(max_size = 3, name = "Mosquitoes", breaks = c(250, 1000, 4000), limits = c(0, max(points$n))) +
    scale_x_continuous(labels = scales::percent, breaks = c(0, 0.5, 1)) +
    coord_cartesian(xlim = c(0, 1), ylim = ylim, expand = FALSE) +
    labs(x = xlab, y = ylab) + theme_classic(base_size = 10) +
    theme(strip.background = element_blank(), strip.text = element_text(face = "bold", size = 9),
          panel.spacing.x = unit(1.4, "lines"))
  if (!top) p <- p + theme(strip.text = element_blank())
  p
}
pct_y <- scale_y_continuous(labels = scales::percent)
fig <- panel_row("ratio", "Relative killing effect\n(dual-AI / pyrethroid-only)", "Bioassay mortality", c(0, 6),
                 geom_hline(yintercept = 1, linetype = "11", colour = grey(0.65)), top = TRUE) /
  (panel_row("paired", "Dual-AI hut mortality", "Pyrethroid-only hut mortality", c(0, 1),
             geom_abline(slope = 1, intercept = 0, linetype = "11", colour = grey(0.65))) + pct_y) /
  (panel_row("dual", "Dual-AI hut mortality", "Bioassay mortality", c(0, 1)) + pct_y) /
  (panel_row("pyr", "Pyrethroid-only hut mortality", "Bioassay mortality", c(0, 1)) + pct_y) +
  plot_layout(guides = "collect") +
  plot_annotation(caption = paste0("Dashed: Churcher et al.'s published curves at their medians (no background added), the fixed model.\n",
                                   "Orange, behind: Nash et al.'s logistic pyrethroid-only curve in Churcher et al.'s model, refitted; log ML: its log marginal likelihood.\n",
                                   "w: posterior model probability (equal prior weights over the four models without the Nash et al. logistic).")) &
  theme(legend.position = "bottom")
ggsave(file.path(out_dir("figures"), "kform_panels_nash.png"), fig, width = 8.6, height = 11.8, dpi = 220, bg = "white")
cat("ratio points above 6:", sum(points$row == "ratio" & points$model == "spline" & points$y > 6, na.rm = TRUE), "\n")
