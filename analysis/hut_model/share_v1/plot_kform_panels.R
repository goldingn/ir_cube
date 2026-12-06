# share_v1: k-form comparison panels (layout mock-up, 3 Dec 2026), after joint_v4/plot_scenario_panels.R, for the
# current model. Columns: the k forms spline (f3a_spl), power (f3a_pow) and linear (mock: s4a_lin, the older share
# model, as no F3a linear fit exists); column weights are placeholders ("w = xx%"); Churcher et al.'s chain is the
# fourth model of the comparison and its weight goes in the caption. Rows, unused nets at a typical trial (all trial,
# site and arm effects 0), background included, 72 h: (1) dual-AI / pyrethroid-only hut mortality against bioassay
# mortality k; (2) dual-AI against pyrethroid-only hut mortality (each draw's dual-AI mortality interpolated at fixed
# pyrethroid-only mortality over the draws covering it, shown where at least half do); (3) dual-AI and (4)
# pyrethroid-only hut mortality against k. Posterior mean and pointwise 95% interval (2000 draws). 72 h background:
# e^alpha (conditional-share fits), (1 + delta0) e^alpha (s4a_lin). Dashed: Churcher et al.'s chain at their medians
# (joint_v4/churcher_scenario.csv), as they define them: hut mortality, no background added (Nick, 4 Dec 2026). Data in the main figure set's style C: unused arms with 72 h counts; points at the posterior
# mean k of the arm's population (of the column's fit) with its 95% interval, vertical Jeffreys 95% interval of the raw
# proportion, size by mosquitoes, open = population without own bioassays; data under the ribbon (alpha 0.7, fill
# colour-matched to render the net colour at alpha 0.25 over white), mean line on top. Pairs: a trial's dual-AI arm
# with its pyrethroid-only arms of the same pyrethroid (else all), pooled; row 1 at the dual-AI arm's k, vertical 95%
# Monte Carlo interval of the ratio (independent Jeffreys Beta draws of both proportions, 10^4), row 2 with Jeffreys intervals on both axes from the pooled counts.
#   Rscript plot_kform_panels.R      writes figures/kform_panels_v7.png (columns: the four k-form evidence fits, data_v7, PBO arms excluded)
# KF_TAG (env, default v7): the set of k-form fits, kf_<form>_<tag>, and results/kform_evidence_<tag>.csv; fin: the
# final model's mortality terms (feeding/R/build_kf_fin.R; spline and linear curves for killing of the An. gambiae
# complex in West and Central Africa, psi = 1). Churcher columns: their curves as the model uses them (chf 1 at
# chf_v, chf 2 at each draw's a, b, alpha_1, alpha_2), treated arms without background.
suppressMessages({library(tidyverse); library(patchwork)})
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
D <- HUT; SV <- file.path(D, "share_v1")
source(file.path(SV, "pyr_hazard.R"))   # spline_basis()
source(file.path(SV, "fit_data.R")); fd <- fit_data("kf_spl_v7"); DATA <- fd$dir; KT <- Sys.getenv("KF_TAG", "v7")   # data_v7 (4 Dec: k-form evidence fits)
ch <- read_csv(file.path(D, "joint_v4/churcher_scenario.csv"), show_col_types = FALSE)
# three columns (Nick, 6 Dec 2026): spline, linear and Churcher et al. refitted, with their fixed curves (at their medians,
# the cfix model) dashed in that column only; weights over all four models, the Churcher column labelled with both
cols <- c(spline = "kf_spl", linear = "kf_lin", cfree = "kf_cfree"); cols[] <- paste0(cols, "_", KT)   # Nick 4 Dec: power dropped
ev <- read_csv(file.path(SV_OUT, paste0("results/kform_evidence_", KT, ".csv")), show_col_types = FALSE)
wlab <- function(f) { w <- ev$w[ev$model == f]; if (w < 0.001) "w < 0.1%" else sprintf("w = %s%%", trimws(formatC(100 * w, format = "fg", digits = 2))) }
labels <- c(spline = paste0("Spline\n", wlab(cols[["spline"]])), linear = paste0("Linear\n", wlab(cols[["linear"]])),
            cfree = paste0("Churcher et al.\nrefitted: ", wlab(cols[["cfree"]]), "\nfixed (dashed): ", wlab(paste0("kf_cfix_", KT))))
# all rows in the muted green of the earlier scenario panels (joint_v4/plot_scenario_panels.R)
green_line <- "#3D5A3A"; green_pale <- "#B7CDB0"
dual_col <- green_line; pyr_col <- green_line
a_top <- 0.7
top_col <- function(cl) { t <- 0.75 + 0.25 * col2rgb(cl)[, 1] / 255; rgb(t(pmin(pmax((t - (1 - a_top)) / a_top, 0), 1))) }
sd <- readRDS(file.path(SV_OUT, "runpod/data", paste0(cols[["spline"]], ".rds")))   # arm order and latents (identical in all four kf_*_v7)
wts <- read_csv(file.path(D, "procurement/survey_product_weights.csv"), show_col_types = FALSE)
pidx <- read_csv(fd$index, show_col_types = FALSE)
k_grid <- seq(0.005, 1, by = 0.005); u_grid <- seq(0.005, 1, by = 0.005)

# model curves and each fit's k draws
fit_k <- list(); s_bg <- c()
curves <- map_dfr(names(cols), function(m) {
  d <- readRDS(file.path(SV_OUT, "fits", paste0(cols[[m]], ".rds")))$draws
  d <- map(d, ~ if (length(dim(.x)) == 1) as.vector(.x) else .x)
  fit_k[[m]] <<- d$k
  sdf <- readRDS(file.path(SV_OUT, "runpod/data", paste0(cols[[m]], ".rds"))); set.seed(11)
  i <- round(seq(1, length(d$alpha), length.out = 2000))
  chf <- m %in% c("cfix", "cfree")
  bg <- if (chf) 0 else if (length(d$delta0)) (1 + d$delta0[i]) * exp(d$alpha[i]) else exp(d$alpha[i])   # chf: no background on treated arms
  cf <- if (m == "cfree") cbind(as.vector(d$chf_a)[i], as.vector(d$chf_b)[i], as.vector(d$chf_al1)[i], as.vector(d$chf_al2)[i]) else
    matrix(sdf$chf_v, length(i), 4, byrow = TRUE)
  Pk <- plogis(cf[, 1] * outer(-log(cf[, 2]), log(k_grid), "+"))       # 1 / (1 + (k / b)^-a)
  s_bg[[m]] <<- mean(exp(-bg))
  hp <- switch(m, spline = exp(d$c_spl[i, ] %*% t(spline_basis(k_grid, ncol(d$c_spl)))),
               power = d$eta0[i] + d$eta1[i] * outer(as.vector(d$gamma_k)[i], k_grid, function(g, k) k^g),
               linear = d$eta0[i] + outer(d$eta1[i], k_grid),
               cfix = , cfree = -log1p(-Pk))
  # fix_chain: dual-AI hazard b_C lambda_pyr + a_C (chain_v[5], chain_v[4]); else ell_D (1 where not a parameter) and eta_chl
  hd <- if (chf) -log1p(-plogis(cf[, 3] + cf[, 4] * Pk)) else if (isTRUE(sdf$fix_chain == 1)) sdf$chain_v[5] * hp + sdf$chain_v[4] else
    (if (length(d$ell_D)) d$ell_D[i] else 1) * hp + d$eta_chl[i]
  # product effect (product_eff): survey-weighted average over each type's products (as plot_ratio.R); else nu = 0
  nu_of <- function(type) {
    w <- filter(wts, type == .env$type)
    nu <- sapply(seq_len(nrow(w)), \(q) if (!isTRUE(sdf$product_eff == 1)) rep(0, length(i)) else if (w$in_huts[q])
      as.vector(d$sigma_nu)[i] * d$z_nu[i, pidx$p[match(w$product[q], pidx$product)]] else as.vector(d$sigma_nu)[i] * rnorm(length(i)))
    list(nu = matrix(nu, nrow = length(i)), w = w$weight / sum(w$weight))
  }
  wk <- function(H, S, x) Reduce(`+`, lapply(seq_along(x$w), \(q) x$w[q] * -expm1(-(bg + H + expm1(x$nu[, q]) * S))))
  S_dual <- if (isTRUE(sdf$prod_net == 1)) hd else (if (length(d$ell_D)) d$ell_D[i] else 1) * hp   # whole-net product effect
  mp <- wk(hp, hp, nu_of("Pyrethroid-only")); md <- wk(hd, S_dual, nu_of("Dual-AI"))
  summ <- function(v, row) tibble(row = row, x = k_grid, mean = colMeans(v), lo = apply(v, 2, quantile, 0.025),
                                  hi = apply(v, 2, quantile, 0.975))
  md_u <- t(sapply(seq_along(i), function(j) approx(mp[j, ], md[j, ], xout = u_grid)$y))
  cover <- colMeans(!is.na(md_u)) >= 0.5
  paired <- tibble(row = "paired", x = u_grid, mean = colMeans(md_u, na.rm = TRUE),
                   lo = apply(md_u, 2, quantile, 0.025, na.rm = TRUE), hi = apply(md_u, 2, quantile, 0.975, na.rm = TRUE))[cover, ]
  bind_rows(summ(md / mp, "ratio"), paired, summ(md, "dual"), summ(mp, "pyr")) %>% mutate(model = m)
})
# Churcher et al.'s chain at their medians, with each column's background
churcher <- map_dfr("cfree", function(m) {
  P <- 1 / (1 + (k_grid / ch$churcher_b)^(-ch$churcher_a))
  m_P <- P; m_D <- plogis(ch$alpha_1 + ch$alpha_2 * P)   # their curves as defined: no background added (Nick, 4 Dec)
  bind_rows(tibble(row = "ratio", x = k_grid, y = m_D / m_P), tibble(row = "paired", x = m_P, y = m_D),
            tibble(row = "dual", x = k_grid, y = m_D), tibble(row = "pyr", x = k_grid, y = m_P)) %>% mutate(model = m)
})

# data
arms <- read_csv(file.path(DATA, "arms.csv"), show_col_types = FALSE)
trials <- read_csv(file.path(DATA, "trials.csv"), show_col_types = FALSE)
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
points <- map_dfr(names(cols), function(m) {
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
    mutate(sh = paste(tp, has_bio)) %>%
    mutate(model = m)
})
print(count(pairs, tp)); print(count(new, type, tp))

panel_row <- function(r, ylab, xlab, ylim, col, ref = NULL, top = FALSE) {
  lv <- function(x) mutate(x, model = factor(labels[model], levels = labels))
  cv <- lv(filter(curves, row == r)); pt <- lv(filter(points, row == r)); chl <- lv(filter(churcher, row == r))
  p <- ggplot(cv, aes(x)) + ref +
    geom_linerange(data = pt, aes(y = y, xmin = xmin, xmax = xmax), colour = grey(0.8), linewidth = 0.25, inherit.aes = FALSE) +
    geom_linerange(data = filter(pt, !is.na(ymin)), aes(x = x, ymin = ymin, ymax = ymax), colour = grey(0.8), linewidth = 0.25,
                   inherit.aes = FALSE) +
    geom_point(data = pt, aes(x, y, size = n, shape = sh), colour = grey(0.6), fill = "white", stroke = 0.4,
               inherit.aes = FALSE) +
    geom_ribbon(aes(ymin = lo, ymax = hi), fill = green_pale, alpha = 0.6) +
    geom_line(data = chl, aes(x, y), linetype = "42", colour = grey(0.25), linewidth = 0.5) +
    geom_line(aes(y = mean), colour = col, linewidth = 0.7) +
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
fig <- panel_row("ratio", "Relative killing effect\n(dual-AI / pyrethroid-only)", "Bioassay mortality", c(0, 6), dual_col,
                 geom_hline(yintercept = 1, linetype = "11", colour = grey(0.65)), top = TRUE) /
  (panel_row("paired", "Dual-AI hut mortality", "Pyrethroid-only hut mortality", c(0, 1), dual_col,
             geom_abline(slope = 1, intercept = 0, linetype = "11", colour = grey(0.65))) + pct_y) /
  (panel_row("dual", "Dual-AI hut mortality", "Bioassay mortality", c(0, 1), dual_col) + pct_y) /
  (panel_row("pyr", "Pyrethroid-only hut mortality", "Bioassay mortality", c(0, 1), pyr_col) + pct_y) +
  plot_layout(guides = "collect") +
  plot_annotation(caption = "Dashed: Churcher et al.'s published curves at their medians (no background added), the fixed model.\nw: posterior model probability (equal prior weights over the four models).") &
  theme(legend.position = "bottom")
ggsave(file.path(SV_OUT, "figures", paste0("kform_panels_", KT, ".png")), fig, width = 8.6, height = 11.5, dpi = 220, bg = "white")
cat("background survival by column:", paste(names(s_bg), round(unlist(s_bg), 3)), "\n")
cat("ratio points above 6:", sum(points$row == "ratio" & points$model == "spline" & points$y > 6, na.rm = TRUE), "\n")
