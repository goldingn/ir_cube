# share_v1: ratio of the nets' own killing, dual-AI over pyrethroid-only, new nets, typical trial (all effects 0), no
# background, against bioassay mortality k, for conditional-share fits (one column per fit, same axes).
# 4 Dec: background included (hut mortality at a typical trial, 72 h background hazard e^alpha), as the k-form panels:
# (1 - exp(-B - H_dual)) / (1 - exp(-B - H_pyr)). H_pyr: pyrethroid hazard of the fit's
# k form (log hazard exp(a + b Phi^-1(k)), to k = 99%; power eta0 + eta1 k^gamma_k; spline exp(s(k))), H_dual =
# ell_D H_pyr + eta_chl. Posterior mean and pointwise 95% interval. Dashed: Churcher et al.'s (2024) chain at their
# medians, as joint_v4/plot_scenarios.R. Dotted: ratio 1.
# Fits with a product effect (product_eff): each net type's killing is the survey-weighted average over its products
# (procurement/survey_product_weights.csv), each product's net hazard times exp(nu_p) (prod_net = 1; without prod_net,
# the pyrethroid part only); products not in the hut data draw nu ~ N(0, sigma_nu^2). Era 0 (current trials).
# AGE=tan: nets of household-use age, averaged over the age density g(a) of nets in use on 0-3 years under a 3-year
# distribution cycle with Tan et al.'s (2026) MITN loss curve (median LLIN half-life 1.58 y, kappa = 20; mean age
# 0.99 y; net_age/age_density_0_3_tan_median.csv): each net type's hut mortality (with background) is averaged over
# a, the pyrethroid hazard halving every T_pyr years and chlorfenapyr every T_chl, then the ratio is taken per draw.
#   Rscript plot_ratio.R out_name fit1 [fit2 ...]   writes figures/<out_name>.png
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
suppressMessages(library(tidyverse))
D <- HUT; SV <- file.path(D, "share_v1")
args <- commandArgs(TRUE); out <- args[1]; fits <- args[-1]
source(file.path(SV, "pyr_hazard.R"))   # pyr_h(d, k): pyrethroid hazard draws at k for any k form
ch <- read_csv(file.path(D, "joint_v4/churcher_scenario.csv"), show_col_types = FALSE)
lab <- c(f3a_log = "Log hazard", f3a_pow = "Power", f3a_spl = "Spline", f3a_splPDEN = "Spline, era, products",
         f3a_splPDEN_v7 = "Spline, era, products", f3a_splPDENL_v7 = "Spline, era, products, ell_D = 1")
source(file.path(SV, "fit_data.R"))
wts <- read_csv(file.path(D, "procurement/survey_product_weights.csv"), show_col_types = FALSE)
AGES <- if (Sys.getenv("AGE") == "tan") {
  g <- read_csv(file.path(HUT_OUT, "net_age/age_density_0_3_tan_median.csv"), show_col_types = FALSE) %>% filter(kappa == 20)
  w <- g$g_per_year * c(diff(g$age_y) / 2, 0) + g$g_per_year * c(0, diff(g$age_y) / 2)   # trapezoid weights
  list(a = g$age_y, w = w / sum(w))
} else NULL
if (!is.null(AGES)) cat("mean age of nets in use:", round(sum(AGES$a * AGES$w), 3), "years\n")
vec <- function(d) { for (v in names(d)) if (length(dim(d[[v]])) == 1) d[[v]] <- as.vector(d[[v]]); d }
cur <- map_dfr(fits, function(f) {
  d <- vec(readRDS(file.path(SV_OUT, "fits", paste0(f, ".rds")))$draws)
  ell_D <- if (length(d$ell_D)) d$ell_D else 1
  kg <- if (is.null(d$a_probit)) seq(0.005, 1, by = 0.005) else seq(0.005, 0.99, by = 0.005)
  sdf <- readRDS(file.path(SV_OUT, "runpod/data", paste0(f, ".rds")))
  nd <- length(d$eta_chl); set.seed(11)
  nu_of <- function(type) {   # draws x products of the type's survey products, and their weights
    w <- filter(wts, type == .env$type); pidx <- read_csv(fit_data(f)$index, show_col_types = FALSE)
    nu <- sapply(seq_len(nrow(w)), \(q) if (!isTRUE(sdf$product_eff == 1)) rep(0, nd) else if (w$in_huts[q])
      as.vector(d$sigma_nu) * d$z_nu[, pidx$p[match(w$product[q], pidx$product)]] else as.vector(d$sigma_nu) * rnorm(nd))
    list(nu = matrix(nu, nrow = nd), w = w$weight / sum(w$weight))
  }
  P <- nu_of("Pyrethroid-only"); DA <- nu_of("Dual-AI"); whole <- isTRUE(sdf$prod_net == 1)
  B <- exp(d$alpha)   # 72 h background hazard at a typical trial
  wk <- function(H, S, x) Reduce(`+`, lapply(seq_along(x$w), \(q) x$w[q] * -expm1(-(B + H + expm1(x$nu[, q]) * S))))
  map_dfr(kg, function(k) {
    hp0 <- pyr_h(d, k)
    mort <- function(a) { hp <- hp0 * 2^(-a / d$T_half[, 1]); hd <- ell_D * hp + d$eta_chl * 2^(-a / d$T_half[, 3])
      cbind(wk(hd, if (whole) hd else ell_D * hp, DA), wk(hp, hp, P)) }
    m <- if (is.null(AGES)) mort(0) else Reduce(`+`, lapply(seq_along(AGES$a), \(q) AGES$w[q] * mort(AGES$a[q])))
    r72 <- m[, 1] / m[, 2]
    tibble(k = k, mean = mean(r72), lo = quantile(r72, 0.025), hi = quantile(r72, 0.975))
  }) %>% mutate(fit = lab[[f]])
}) %>% mutate(fit = factor(fit, lab[fits]))
k_grid <- seq(0.005, 1, by = 0.005)
# Churcher et al.'s curves as they define them: hut mortality fitted to raw treated-arm mortality, no background added
# (Nick, 4 Dec 2026); P(0) = 0, so their ratio rises without bound as k -> 0
churcher <- tibble(k = k_grid, P = 1 / (1 + (k_grid / ch$churcher_b)^(-ch$churcher_a))) %>%
  mutate(m_P = P, m_D = plogis(ch$alpha_1 + ch$alpha_2 * P), r = m_D / m_P)
g <- ggplot(cur, aes(k)) +
  geom_hline(yintercept = 1, linetype = "11", colour = grey(0.5)) +
  geom_ribbon(aes(ymin = lo, ymax = hi), fill = "#AE017E", alpha = 0.2) +
  geom_line(aes(y = mean), colour = "#AE017E", linewidth = 0.8) +
  geom_line(data = churcher, aes(k, r), linetype = "22", colour = grey(0.2)) +
  (if (length(fits) > 1) facet_grid(. ~ fit)) +   # one fit: no strip title
 coord_cartesian(ylim = c(0, 4), expand = FALSE) +
  scale_x_continuous(labels = scales::percent, limits = c(0, 1), expand = c(0, 0), name = "Bioassay mortality") +
  ylab("Dual-AI / pyrethroid-only hut mortality, 72 h") +
  theme_classic(base_size = 10) + theme(strip.background = element_blank(), strip.text = element_text(face = "bold"),
                                        panel.spacing = unit(1.5, "lines"), plot.margin = margin(8, 14, 5.5, 5.5))
ggsave(file.path(SV_OUT, "figures", paste0(out, ".png")), g, width = 2.2 + 2.8 * length(fits), height = 3.4, dpi = 250, bg = "white")
print(cur %>% filter(k %in% c(0.1, 0.5, 0.9, 0.99, 1)) %>% mutate(across(c(mean, lo, hi), ~ round(.x, 2))), n = 40)
print(churcher %>% filter(k %in% c(0.1, 0.5, 0.9, 0.99, 1)) %>% select(k, r) %>% mutate(r = round(r, 2)))
