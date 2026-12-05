# Probabilities that a new net kills, repels or allows feeding (malariasimulation's d_n0, r_n0, s_n0) against bioassay
# mortality, from the final hut model f3a_splPDENL_v7_feedpw3, as in doc/supp_hut_trial_model.md ("Probabilities that a
# net kills, repels or allows feeding"): East African huts, typical site and trial, p_succeed_no_net = 0.699,
# sequential split. Per draw, for a net with pyrethroid-part hazard Hp and chlorfenapyr hazard Hc (new net, t = 0):
#   p_enter = exp(-(lam_det Hp + lam_det_c Hc)), p_survive = exp(-(Hp + Hc)), p_feed = exp(-(lam_fed Hp^g + lam_fed_c Hc^g)),
#   p_succeed_untreated_net = exp(-exp(alpha_f[East])) exp(-exp(alpha)),
#   s_n0 = p_enter p_survive p_feed p_succeed_untreated_net / 0.699, d_n0 = p_enter (1 - p_survive), r_n0 = 1 - s_n0 - d_n0.
# Nets as the hut predictions (share_v1/plot_net_types_cond.R): pyrethroid-only Hp = lambda(k); PBO Hp = ell_B lambda(k)
# + phi (lambda(1) - lambda(k)) (phi West and Central, phi_E East); dual-AI Hp = ell_D lambda(k), Hc = eta_chl. Products:
# each product's whole net hazard times exp(nu_p) (prod_net), nu_p fitted for products in the hut data, a new draw
# N(0, sigma_nu^2) otherwise (same seed as the hut figures), and each probability averaged over the net type's survey
# products with their weights (procurement/survey_product_weights.csv).
# Rows (Nick, 5 Dec 2026; a partition of attempts, rows 2-4 sum to row 1): feeding prevented 1 - s_n0; entered and
# survived but blocked p_enter p_survive (1 - p_feed p_succeed_untreated_net / 0.699); entered but killed d_n0; repelled
# from entering 1 - p_enter (r_n0 = rows 2 + 4). Posterior mean and pointwise 95% interval over 1000 draws; behind,
# the stacked composition at the posterior mean. The untreated net is written to the CSV only.
#   Rscript plot_net_probabilities.R   writes share_v1/figures/net_probabilities_f3a_splPDENL_v7_feedpw3.{png,pdf} and
#   feeding/results/net_probabilities_f3a_splPDENL_v7_feedpw3.csv
suppressMessages({library(tidyverse); library(patchwork)})
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
SV <- file.path(HUT, "share_v1")
FD <- file.path(HUT, "feeding")
source(file.path(SV, "pyr_hazard.R")); source(file.path(SV, "fit_data.R"))
fit <- "f3a_splPDENL_v7_feedpw3"; K0 <- 0.699; hE <- 2   # alpha_f[2]: East African huts (Ifakara merged)
fd <- fit_data(fit)
d <- readRDS(file.path(SV_OUT, "fits", paste0(fit, ".rds")))$draws
d <- map(d, ~ if (length(dim(.x)) == 1) as.vector(.x) else .x)
i <- round(seq(1, length(d$alpha), length.out = 1000)); n_i <- length(i)
v <- function(x) as.vector(x)[i]
# product effects per draw (columns: the net type's survey products), as plot_net_types_cond.R
wts <- read_csv(file.path(SV, "../procurement/survey_product_weights.csv"), show_col_types = FALSE) %>%
  filter(type %in% c("Pyrethroid-only", "PBO", "Dual-AI")) %>%
  mutate(tk = c(`Pyrethroid-only` = "pyr", PBO = "pbo", `Dual-AI` = "dual")[type])
pidx <- read_csv(fd$index, show_col_types = FALSE)
W <- map(split(wts, wts$tk), \(w) w$weight / sum(w$weight))
set.seed(11)
NU <- map(split(wts, wts$tk), \(w) do.call(cbind, lapply(seq_len(nrow(w)), \(q)
  if (w$in_huts[q]) d$sigma_nu[i] * d$z_nu[i, pidx$p[match(w$product[q], pidx$product)]] else d$sigma_nu[i] * rnorm(n_i))))
# per-draw parameters
lam_det <- v(d$lam_det); lam_det_c <- v(d$lam_det_c); lam_fed <- v(d$lam_fed); lam_fed_c <- v(d$lam_fed_c); g <- v(d$gam_fed)
p_succ_u <- exp(-exp(d$alpha_f[i, hE])) * exp(-exp(v(d$alpha)))
cs <- d$c_spl[i, ]; lam1 <- exp(cs[, ncol(cs)])
k_grid <- seq(0, 1, by = 0.01)
lam <- exp(cs %*% t(spline_basis(k_grid, ncol(cs))))                 # draws x k: unused-net pyrethroid hazard
ell_B <- v(d$ell_B); ell_D <- if (length(d$ell_D)) v(d$ell_D) else rep(1, n_i); eta_chl <- v(d$eta_chl)
nets <- list(`Pyrethroid-only` = list(tk = "pyr", Hp = lam, Hc = 0 * lam),
             `PBO, West and Central` = list(tk = "pbo", Hp = ell_B * lam + v(d$phi) * (lam1 - lam), Hc = 0 * lam),
             `PBO, East` = list(tk = "pbo", Hp = ell_B * lam + v(d$phi_E) * (lam1 - lam), Hc = 0 * lam),
             `Dual-AI` = list(tk = "dual", Hp = ell_D * lam, Hc = eta_chl + 0 * lam))
# product-weighted probabilities (draws x k): the partition of feeding attempts under a net (rows 2-4 sum to row 1)
probs <- function(n) {
  out <- list(s = 0, b = 0, d = 0, e = 0); nu <- NU[[n$tk]]; w <- W[[n$tk]]
  for (q in seq_along(w)) {
    f <- exp(nu[, q]); Hp <- f * n$Hp; Hc <- f * n$Hc
    pe <- exp(-(lam_det * Hp + lam_det_c * Hc)); ps <- exp(-(Hp + Hc)); pf <- exp(-(lam_fed * Hp^g + lam_fed_c * Hc^g))
    out$s <- out$s + w[q] * pe * ps * pf * p_succ_u / K0
    out$b <- out$b + w[q] * pe * ps * (1 - pf * p_succ_u / K0)
    out$d <- out$d + w[q] * pe * (1 - ps)
    out$e <- out$e + w[q] * (1 - pe)
  }
  stopifnot(max(abs((1 - out$s) - (out$b + out$d + out$e))) < 1e-10)
  setNames(list(1 - out$s, out$b, out$d, out$e), rows)
}
rows <- c("Feeding prevented", "Entered and survived but blocked", "Entered but killed", "Repelled from entering")
qsum <- function(m) tibble(k = k_grid, median = apply(m, 2, median), lo = apply(m, 2, quantile, 0.025), hi = apply(m, 2, quantile, 0.975),
                            mean = colMeans(m))
summ <- imap_dfr(nets, function(n, nm) imap_dfr(probs(n), function(m, qn) qsum(m) %>% mutate(net = nm, quantity = qn)))
# untreated net (no insecticide: p_enter = p_survive = p_feed = 1): prevented = blocked = 1 - p_succeed_untreated_net / 0.699
u <- 1 - p_succ_u / K0; um <- matrix(u, n_i, length(k_grid))
untr <- imap_dfr(setNames(list(um, um, 0 * um, 0 * um), rows), function(m, qn) qsum(m) %>% mutate(net = "Untreated net", quantity = qn))
write_csv(bind_rows(summ, untr) %>% select(net, quantity, k, median, lo, hi, mean),
          file.path(FEED_OUT, "results", paste0("net_probabilities_", fit, ".csv")))
# figure: style of the hut-model figures (plot_net_types_cond.R): net colours, ribbon alpha 0.25, line 0.7, theme_fig.
# Columns: pyrethroid-only, PBO (East: line and band; West and Central: dashed mean, dotted 95% bounds), dual-AI.
# Lines are posterior means (row A's line is the top of the stack); the untreated net is in the CSV only
cols <- c("Pyrethroid-only", "PBO", "Dual-AI")
col_of <- c(`Pyrethroid-only` = "Pyrethroid-only", `PBO, West and Central` = "PBO", `PBO, East` = "PBO", `Dual-AI` = "Dual-AI")
summ <- summ %>% mutate(col = factor(col_of[net], cols), quantity = factor(quantity, rows))
col_cols <- c(`Pyrethroid-only` = "#56B1F7", PBO = "#8279BE", `Dual-AI` = "#AE017E")
# background: composition of attempts at the posterior mean (means add: the stack's top is row A's mean), for the
# column's net (PBO: East), bottom up repelled from entering, entered but killed, entered and survived but blocked;
# three solid tints of the column colour (blends with white), drawn behind everything
tint <- function(cl, a) { x <- col2rgb(cl)[, 1] / 255; rgb(t(1 - a * (1 - x))) }
layers <- c("Repelled from entering", "Entered but killed", "Entered and survived but blocked")
stack <- summ %>% filter(net != "PBO, West and Central", quantity %in% layers) %>%
  mutate(layer = factor(as.character(quantity), layers)) %>% arrange(col, k, layer) %>% group_by(col, k) %>%
  mutate(ymax = cumsum(mean), ymin = ymax - mean) %>% ungroup() %>%
  mutate(fill = map2_chr(as.character(col), as.integer(layer), \(cl, l) tint(col_cols[[cl]], c(0.22, 0.13, 0.06)[l]))) %>%
  select(col, k, layer, ymin, ymax, fill)
theme_fig <- theme_classic(base_size = 9) +
  theme(strip.background = element_blank(), strip.text = element_text(face = "bold", size = 9),
        panel.spacing.x = unit(2, "lines"), plot.tag = element_text(face = "bold"),
        plot.margin = margin(5.5, 12, 5.5, 5.5))   # room for the last 100% tick label
row_plot <- function(r, first, last) {
  main <- filter(summ, quantity == r, net != "PBO, West and Central"); west <- filter(summ, quantity == r, net == "PBO, West and Central")
  ggplot(main, aes(k)) +
    geom_ribbon(data = stack, aes(ymin = ymin, ymax = ymax, group = layer, fill = I(fill)), colour = NA) +
    geom_ribbon(aes(ymin = lo, ymax = hi, fill = col), alpha = 0.25) + geom_line(aes(y = mean, colour = col), linewidth = 0.7) +
    geom_line(data = west, aes(y = mean), colour = "black", linewidth = 0.6, linetype = "22") +
    geom_line(data = west, aes(y = lo), colour = "black", linewidth = 0.4, linetype = "11") +
    geom_line(data = west, aes(y = hi), colour = "black", linewidth = 0.4, linetype = "11") +
    facet_wrap(~ col, nrow = 1, drop = FALSE) + scale_colour_manual(values = col_cols, guide = "none") +
    scale_fill_manual(values = col_cols, guide = "none") +
    scale_y_continuous(labels = scales::percent, limits = c(0, 1), expand = c(0, 0), name = str_wrap(r, 22)) +
    scale_x_continuous(labels = scales::percent, expand = c(0, 0), name = "Bioassay mortality") + theme_fig +
    (if (!first) theme(strip.text = element_blank())) + (if (!last) theme(axis.title.x = element_blank(), axis.text.x = element_blank()))
}
fig <- wrap_plots(map(seq_along(rows), \(j) row_plot(rows[j], j == 1, j == length(rows))), ncol = 1) +
  plot_annotation(tag_levels = "A")
for (ext in c("png", "pdf")) ggsave(file.path(SV_OUT, "figures", paste0("net_probabilities_", fit, ".", ext)), fig,
                                    width = 1.5 + 1.9 * 3, height = 9.5, dpi = 300, bg = "white")
print(summ %>% filter(k %in% c(0.1, 0.5, 0.9)) %>% mutate(across(c(median, lo, hi), ~ round(.x, 3))) %>%
        select(net, quantity, k, median, lo, hi) %>% arrange(net, quantity, k), n = 60)
print(untr %>% filter(k == 0.5) %>% select(quantity, mean, median, lo, hi))   # untreated net (CSV only)
