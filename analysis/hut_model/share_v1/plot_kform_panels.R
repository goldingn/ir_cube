# share_v1: k-form comparison panels (layout mock-up, 3 Dec 2026), after joint_v4/plot_scenario_panels.R, for the
# current model. Columns: the k forms spline (f3a_spl), power (f3a_pow) and linear (mock: s4a_lin, the older share
# model, as no F3a linear fit exists); column weights are placeholders ("w = xx%"); Churcher et al.'s chain is the
# fourth model of the comparison and its weight goes in the caption. Rows, unused nets at a typical trial (all trial,
# site and arm effects 0), background included, 72 h: (1) dual-AI / pyrethroid-only hut mortality against bioassay
# mortality k; (2) dual-AI against pyrethroid-only hut mortality (each draw's dual-AI mortality interpolated at fixed
# pyrethroid-only mortality over the draws covering it, shown where at least half do); (3) dual-AI and (4)
# pyrethroid-only hut mortality against k. Posterior mean and pointwise 95% interval (2000 draws). 72 h background:
# e^alpha (conditional-share fits), (1 + delta0) e^alpha (s4a_lin). Dashed: Churcher et al.'s chain at their medians
# (joint_v4/churcher_scenario.csv), the nets' own killing put on the data's scale with each column's posterior-mean
# background survival. Data in the main figure set's style C: unused arms with 72 h counts; points at the posterior
# mean k of the arm's population (of the column's fit) with its 95% interval, vertical Jeffreys 95% interval of the raw
# proportion, size by mosquitoes, open = population without own bioassays; data under the ribbon (alpha 0.7, fill
# colour-matched to render the net colour at alpha 0.25 over white), mean line on top. Pairs: a trial's dual-AI arm
# with its pyrethroid-only arms of the same pyrethroid (else all), pooled; row 1 at the dual-AI arm's k, vertical 95%
# Monte Carlo interval of the ratio (independent Jeffreys Beta draws of both proportions, 10^4), row 2 with Jeffreys intervals on both axes from the pooled counts.
#   Rscript plot_kform_panels.R      writes figures/kform_panels_mock.png
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
suppressMessages({library(tidyverse); library(patchwork)})
D <- HUT; SV <- file.path(D, "share_v1")
source(file.path(SV, "pyr_hazard.R"))   # spline_basis()
DATA <- file.path(D, "joint_v4/data_v6")
ch <- read_csv(file.path(D, "joint_v4/churcher_scenario.csv"), show_col_types = FALSE)
cols <- c(spline = "f3a_spl", power = "f3a_pow", linear = "s4a_lin")
labels <- c(spline = "Spline\nw = xx%", power = "Power\nw = xx%", linear = "Linear (mock: older share model)\nw = xx%")
dual_col <- "#AE017E"; pyr_col <- "#56B1F7"
a_top <- 0.7
top_col <- function(cl) { t <- 0.75 + 0.25 * col2rgb(cl)[, 1] / 255; rgb(t(pmin(pmax((t - (1 - a_top)) / a_top, 0), 1))) }
sd <- readRDS(file.path(SV_OUT, "runpod/data/f3a_spl.rds"))   # arm order and latents (identical in f3a_pow, s4a_lin)
k_grid <- seq(0.005, 1, by = 0.005); u_grid <- seq(0.005, 1, by = 0.005)

# model curves and each fit's k draws
fit_k <- list(); s_bg <- c()
curves <- map_dfr(names(cols), function(m) {
  d <- readRDS(file.path(SV_OUT, "fits", paste0(cols[[m]], ".rds")))$draws
  d <- map(d, ~ if (length(dim(.x)) == 1) as.vector(.x) else .x)
  fit_k[[m]] <<- d$k
  i <- round(seq(1, length(d$alpha), length.out = 2000))
  bg <- if (length(d$delta0)) (1 + d$delta0[i]) * exp(d$alpha[i]) else exp(d$alpha[i])
  s_bg[[m]] <<- mean(exp(-bg))
  hp <- switch(m, spline = exp(d$c_spl[i, ] %*% t(spline_basis(k_grid, ncol(d$c_spl)))),
               power = d$eta0[i] + d$eta1[i] * outer(as.vector(d$gamma_k)[i], k_grid, function(g, k) k^g),
               linear = d$eta0[i] + outer(d$eta1[i], k_grid))
  hd <- (if (length(d$ell_D)) d$ell_D[i] else 1) * hp + d$eta_chl[i]   # ell_D fixed at 1 where not a parameter
  mp <- 1 - exp(-bg - hp); md <- 1 - exp(-bg - hd)
  summ <- function(v, row) tibble(row = row, x = k_grid, mean = colMeans(v), lo = apply(v, 2, quantile, 0.025),
                                  hi = apply(v, 2, quantile, 0.975))
  md_u <- t(sapply(seq_along(i), function(j) approx(mp[j, ], md[j, ], xout = u_grid)$y))
  cover <- colMeans(!is.na(md_u)) >= 0.5
  paired <- tibble(row = "paired", x = u_grid, mean = colMeans(md_u, na.rm = TRUE),
                   lo = apply(md_u, 2, quantile, 0.025, na.rm = TRUE), hi = apply(md_u, 2, quantile, 0.975, na.rm = TRUE))[cover, ]
  bind_rows(summ(md / mp, "ratio"), paired, summ(md, "dual"), summ(mp, "pyr")) %>% mutate(model = m)
})
# Churcher et al.'s chain at their medians, with each column's background
churcher <- map_dfr(names(cols), function(m) {
  P <- 1 / (1 + (k_grid / ch$churcher_b)^(-ch$churcher_a))
  m_P <- 1 - s_bg[[m]] * (1 - P); m_D <- 1 - s_bg[[m]] * (1 - plogis(ch$alpha_1 + ch$alpha_2 * P))
  bind_rows(tibble(row = "ratio", x = k_grid, y = m_D / m_P), tibble(row = "paired", x = m_P, y = m_D),
            tibble(row = "dual", x = k_grid, y = m_D), tibble(row = "pyr", x = k_grid, y = m_P)) %>% mutate(model = m)
})

# data
arms <- read_csv(file.path(DATA, "arms.csv"), show_col_types = FALSE)
trials <- read_csv(file.path(DATA, "trials.csv"), show_col_types = FALSE)
stopifnot(nrow(arms) == sd$A)
new <- arms %>% mutate(lat = sd$lat_a, has_bio = lat %in% sd$lat_b) %>%
  filter(age_years == 0, !is.na(d72), type %in% c("pyrethroid", "dual"))
pairs <- new %>% filter(type == "dual") %>% select(trial, lat, has_bio, pyrethroid, n_d = n, d_d = d72) %>%
  inner_join(new %>% filter(type == "pyrethroid") %>% select(trial, pyr = pyrethroid, n_p = n, d_p = d72),
             by = "trial", relationship = "many-to-many") %>%
  group_by(trial, lat, has_bio, pyrethroid, n_d, d_d) %>%
  filter(if (any(pyr == pyrethroid)) pyr == pyrethroid else TRUE) %>%
  summarise(n_p = sum(n_p), d_p = sum(d_p), .groups = "drop") %>% mutate(n = n_d + n_p)
jlo <- function(x, n) qbeta(0.025, x + 0.5, n - x + 0.5); jhi <- function(x, n) qbeta(0.975, x + 0.5, n - x + 0.5)
# ratio intervals: Monte Carlo from independent Jeffreys posteriors of the dual-AI arm and its pooled pyrethroid-only arms
set.seed(7)
rq <- t(mapply(function(dd, nd, dp, np) quantile(rbeta(1e4, dd + 0.5, nd - dd + 0.5) / rbeta(1e4, dp + 0.5, np - dp + 0.5),
                                                 c(0.025, 0.975)), pairs$d_d, pairs$n_d, pairs$d_p, pairs$n_p))
pairs <- mutate(pairs, r_lo = rq[, 1], r_hi = rq[, 2])
cat("ratio intervals cut by the 0-6 limit:", sum(pairs$r_hi > 6), "of", nrow(pairs), "(points above 6:", sum(pairs$d_d / pairs$n_d / (pairs$d_p / pairs$n_p) > 6), ")\n")
points <- map_dfr(names(cols), function(m) {
  kd <- fit_k[[m]]; km <- colMeans(kd); klo <- apply(kd, 2, quantile, 0.025); khi <- apply(kd, 2, quantile, 0.975)
  bind_rows(
    pairs %>% transmute(row = "ratio", x = km[lat], xmin = klo[lat], xmax = khi[lat], y = (d_d / n_d) / (d_p / n_p),
                        ymin = r_lo, ymax = r_hi, n, has_bio),
    pairs %>% transmute(row = "paired", x = d_p / n_p, xmin = jlo(d_p, n_p), xmax = jhi(d_p, n_p), y = d_d / n_d,
                        ymin = jlo(d_d, n_d), ymax = jhi(d_d, n_d), n, has_bio),
    new %>% filter(type == "dual") %>% transmute(row = "dual", x = km[lat], xmin = klo[lat], xmax = khi[lat], y = d72 / n,
                                                 ymin = jlo(d72, n), ymax = jhi(d72, n), n, has_bio),
    new %>% filter(type == "pyrethroid") %>% transmute(row = "pyr", x = km[lat], xmin = klo[lat], xmax = khi[lat], y = d72 / n,
                                                       ymin = jlo(d72, n), ymax = jhi(d72, n), n, has_bio)) %>%
    mutate(model = m)
})
cat(nrow(pairs), "pairs;", sum(new$type == "dual"), "dual-AI arms;", sum(new$type == "pyrethroid"), "pyrethroid-only arms\n")

panel_row <- function(r, ylab, xlab, ylim, col, ref = NULL, top = FALSE) {
  lv <- function(x) mutate(x, model = factor(labels[model], levels = labels))
  cv <- lv(filter(curves, row == r)); pt <- lv(filter(points, row == r)); chl <- lv(filter(churcher, row == r))
  p <- ggplot(cv, aes(x)) + ref +
    geom_linerange(data = pt, aes(y = y, xmin = xmin, xmax = xmax), colour = grey(0.8), linewidth = 0.25, inherit.aes = FALSE) +
    geom_linerange(data = filter(pt, !is.na(ymin)), aes(x = x, ymin = ymin, ymax = ymax), colour = grey(0.8), linewidth = 0.25,
                   inherit.aes = FALSE) +
    geom_point(data = pt, aes(x, y, size = n, shape = has_bio), colour = grey(0.6), fill = "white", stroke = 0.4,
               inherit.aes = FALSE) +
    geom_ribbon(aes(ymin = lo, ymax = hi), fill = top_col(col), alpha = a_top) +
    geom_line(data = chl, aes(x, y), linetype = "42", colour = grey(0.25), linewidth = 0.5) +
    geom_line(aes(y = mean), colour = col, linewidth = 0.7) +
    facet_wrap(~ model, nrow = 1) +
    scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 21), guide = "none") +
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
fig <- panel_row("ratio", "Relative killing effect\n(dual-AI / pyrethroid-only)", "Bioassay mortality", c(0, 6), dual_col,
                 geom_hline(yintercept = 1, linetype = "11", colour = grey(0.65)), top = TRUE) /
  (panel_row("paired", "Dual-AI hut mortality", "Pyrethroid-only hut mortality", c(0, 1), dual_col,
             geom_abline(slope = 1, intercept = 0, linetype = "11", colour = grey(0.65))) + pct_y) /
  (panel_row("dual", "Dual-AI hut mortality", "Bioassay mortality", c(0, 1), dual_col) + pct_y) /
  (panel_row("pyr", "Pyrethroid-only hut mortality", "Bioassay mortality", c(0, 1), pyr_col) + pct_y) +
  plot_layout(guides = "collect") +
  plot_annotation(caption = "Dashed: Churcher et al.'s chain at their medians (its posterior weight goes in the caption).") &
  theme(legend.position = "bottom")
ggsave(file.path(SV_OUT, "figures", "kform_panels_mock.png"), fig, width = 8.6, height = 11.5, dpi = 220, bg = "white")
cat("background survival by column:", paste(names(s_bg), round(unlist(s_bg), 3)), "\n")
cat("ratio points above 6:", sum(points$row == "ratio" & points$model == "spline" & points$y > 6, na.rm = TRUE), "\n")
