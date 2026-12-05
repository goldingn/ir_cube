# tnet (4 Dec 2026, exploratory, NOT the main fit): the main fit f3a_splPDENL_v7 against the same model with one overall
# net decay, f3a_splPDENL_v7_tnet (joint_cond.stan net_decay = 1: whole net hazard H_a 2^(-A_a / T_net), T_net ~
# LogNormal(log 2, 1)). Writes into this folder:
#   tnet_parameters.csv   median and 95% interval of T_net, T_pyr, T_PBO, T_chl and, in the T_net fit, the combined
#                         half-life of each chemical's hazard (1 / T_x + 1 / T_net)^-1 (years)
#   tnet_curves.csv, tnet_curves.png   hut mortality at 72 h against net age 0-3 y, k = 10%, 50%, 90%, typical trial
#                         (site, trial, arm effects 0), era 0, background exp(alpha), each net type the survey-weighted
#                         average over its products of 1 - exp(-B - H(t) exp(nu_p)) (as plot_ratio.R and
#                         net_age/decay/decay.R; products not in the huts draw nu ~ N(0, sigma_nu^2), seed 11); median
#                         and pointwise 95% interval over 1000 draws
#   tnet_fit.csv          posterior mean hut log-likelihood (all arms, and by type), and aged arms' log-likelihood
#   tnet_diag.csv         divergences, max R-hat, min ESS, minutes, ESS per second; correlations of log T_net with log T_x
#   Rscript tnet/tnet_report.R
suppressMessages(library(tidyverse))
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
D <- HUT; SV <- file.path(D, "share_v1"); OUT <- file.path(SV_OUT, "tnet")
source(file.path(SV, "pyr_hazard.R")); source(file.path(SV, "fit_data.R"))
fits <- c(Main = "f3a_splPDENL_v7", `T_net` = "f3a_splPDENL_v7_tnet")
rd <- function(f) map(readRDS(file.path(SV_OUT, "fits", paste0(f, ".rds")))$draws, ~ if (length(dim(.x)) == 1 || (length(dim(.x)) == 2 && ncol(.x) == 1)) as.vector(.x) else .x)
dd <- map(fits, rd)
q3 <- function(x) sprintf("%.2f (%.2f-%.2f)", median(x), quantile(x, 0.025), quantile(x, 0.975))

# --- 1. half-lives --------------------------------------------------------------------------------------------------
par_tab <- imap_dfr(dd, function(d, lab) {
  x <- list(T_pyr = d$T_half[, 1], T_PBO = d$T_half[, 2], T_chl = d$T_half[, 3])
  if (!is.null(d$T_net)) {
    x$T_net <- d$T_net
    for (v in c("T_pyr", "T_PBO", "T_chl")) x[[paste0(v, "_combined")]] <- 1 / (1 / x[[v]] + 1 / d$T_net)
  }
  tibble(fit = lab, parameter = names(x), median = map_dbl(x, median), lo = map_dbl(x, quantile, 0.025),
         hi = map_dbl(x, quantile, 0.975))
})
prior <- qlnorm(c(0.5, 0.025, 0.975), log(2), 1)
par_tab <- bind_rows(par_tab, tibble(fit = "Prior", parameter = "T_net (and each T_x)", median = prior[1], lo = prior[2], hi = prior[3]))
write_csv(par_tab, file.path(OUT, "tnet_parameters.csv"))
cat("half-lives (years), median (2.5%, 97.5%):\n"); print(par_tab %>% mutate(across(where(is.numeric), ~ round(.x, 2))), n = 30)

# --- 2. hut mortality against net age -------------------------------------------------------------------------------
wts <- read_csv(file.path(D, "procurement/survey_product_weights.csv"), show_col_types = FALSE)
k_set <- c(0.1, 0.5, 0.9); t_y <- seq(0, 3, by = 0.05)
type_lab <- c(pyrethroid = "Pyrethroid-only", pbo_west = "PBO, West and Central", pbo_east = "PBO, East", dual = "Dual-AI")
curves <- imap_dfr(fits, function(f, lab) {
  d0 <- dd[[lab]]; i <- round(seq(1, length(d0$alpha), length.out = 1000)); nd <- length(i)
  d <- map(d0, ~ if (is.matrix(.x)) .x[i, , drop = FALSE] else .x[i])
  sdf <- readRDS(file.path(SV_OUT, "runpod/data", paste0(f, ".rds"))); stopifnot(sdf$prod_net == 1, sdf$product_eff == 1)
  pidx <- read_csv(fit_data(f)$index, show_col_types = FALSE)
  set.seed(11)
  nu_of <- function(type) { ww <- filter(wts, type == .env$type)
    list(nu = sapply(seq_len(nrow(ww)), \(q) if (ww$in_huts[q]) d$sigma_nu * d$z_nu[, pidx$p[match(ww$product[q], pidx$product)]]
                     else d$sigma_nu * rnorm(nd)), w = ww$weight / sum(ww$weight)) }
  NU <- list(pyr = nu_of("Pyrethroid-only"), pbo = nu_of("PBO"), dual = nu_of("Dual-AI"))
  B <- exp(d$alpha); ell_D <- if (length(d$ell_D)) d$ell_D else 1; Tn <- if (is.null(d$T_net)) rep(Inf, nd) else d$T_net
  map_dfr(k_set, function(k) {
    g <- pyr_h(d, k); pb <- pbo_h(d, k)
    map_dfr(t_y, function(t) {
      dn <- 2^(-t / Tn); hp <- g * 2^(-t / d$T_half[, 1])
      H <- list(pyrethroid = hp, pbo_west = d$ell_B * hp + d$phi * pb * 2^(-t / d$T_half[, 2]),
                pbo_east = d$ell_B * hp + d$phi_E * pb * 2^(-t / d$T_half[, 2]), dual = ell_D * hp + d$eta_chl * 2^(-t / d$T_half[, 3]))
      nu_type <- c(pyrethroid = "pyr", pbo_west = "pbo", pbo_east = "pbo", dual = "dual")
      imap_dfr(H, function(h, ty) { x <- NU[[nu_type[ty]]]
        m <- Reduce(`+`, lapply(seq_along(x$w), \(q) x$w[q] * -expm1(-B - dn * h * exp(x$nu[, q]))))
        tibble(fit = lab, k = k, t = t, net = type_lab[[ty]], median = median(m), lo = quantile(m, 0.025), hi = quantile(m, 0.975)) })
    })
  })
})
write_csv(curves, file.path(OUT, "tnet_curves.csv"))
cv <- curves %>% mutate(net = factor(net, type_lab), kl = factor(paste0(k * 100, "% bioassay mortality"), paste0(k_set * 100, "% bioassay mortality")),
                        fit = factor(if_else(fit == "Main", "Main fit", "With net decay"), c("Main fit", "With net decay")))
cols <- c(`Pyrethroid-only` = "#56B1F7", `PBO, West and Central` = "#8279BE", `PBO, East` = "#4B3F9E", `Dual-AI` = "#AE017E")
g <- ggplot(cv, aes(t, group = fit)) +
  geom_ribbon(aes(ymin = lo, ymax = hi, fill = net), alpha = 0.13) +
  geom_line(aes(y = median, colour = net, linetype = fit), linewidth = 0.7) +
  facet_grid(kl ~ net) +
  scale_colour_manual(values = cols, guide = "none") + scale_fill_manual(values = cols, guide = "none") +
  scale_linetype_manual(values = c(`Main fit` = "solid", `With net decay` = "22"), name = NULL) +
  scale_x_continuous(name = "Net age (years)", breaks = 0:3, expand = c(0, 0)) +
  scale_y_continuous(name = "Hut mortality, 72 h", labels = scales::percent, limits = c(0, 1), expand = c(0, 0)) +
  theme_classic(base_size = 10) +
  theme(strip.background = element_blank(), strip.text = element_text(face = "bold"), panel.spacing = unit(1, "lines"),
        legend.position = "bottom", plot.margin = margin(5.5, 12, 5.5, 5.5))
ggsave(file.path(OUT, "tnet_curves.png"), g, width = 10, height = 7, dpi = 250, bg = "white")
cat("\nhut mortality at 72 h (%), median (95% interval):\n")
print(curves %>% filter(t %in% c(0, 1, 2, 3)) %>% mutate(v = sprintf("%.0f (%.0f-%.0f)", 100 * median, 100 * lo, 100 * hi)) %>%
        select(fit, k, net, t, v) %>% pivot_wider(names_from = fit, values_from = v) %>% arrange(net, k, t), n = 60, width = 200)

# --- 3. log-likelihood ----------------------------------------------------------------------------------------------
# hut arm log-likelihood in R as joint_cond.stan's arm_ll (dm = 1, marg24 = 0), checked against the Stan type totals
lbb <- function(x, n, p, rho) { q <- pmin(pmax(p, 1e-12), 1 - 1e-12); phi <- (1 - rho) / rho; a <- q * phi; b <- (1 - q) * phi
  lchoose(n, x) + lbeta(x + a, n - x + b) - lbeta(a, b) }
arm_ll <- function(sd, a, L72, lf, rho_h) {
  m72 <- -expm1(-L72); f <- plogis(lf); rc <- 1 / (1 + (1 - rho_h) / rho_h * m72); n <- sd$n_a[a]
  if (sd$has24[a] && sd$has72[a]) lbb(sd$x72[a], n, exp(-L72), rho_h) + (if (n - sd$x72[a] > 0) lbb(n - sd$x24[a], n - sd$x72[a], f, rc) else 0)
  else if (sd$has24[a]) lbb(sd$x24[a], n, 1 - f * m72, rho_h) else lbb(sd$x72[a], n, exp(-L72), rho_h)
}
fit_tab <- imap_dfr(fits, function(f, lab) {
  d <- dd[[lab]]; sd <- readRDS(file.path(SV_OUT, "runpod/data", paste0(f, ".rds"))); stopifnot(sd$dm == 1, sd$marg24 == 0)
  LL <- sapply(seq_len(sd$A), \(a) arm_ll(sd, a, d$L72[, a], d$lf[, a], d$rho_h))
  tot <- d$ll_pyr + d$ll_pbo + d$ll_dual + d$ll_untr
  cat(lab, ": max |R - Stan| total hut log-likelihood over draws", signif(max(abs(rowSums(LL) - tot)), 3), "\n")
  aged <- which(sd$age_a > 0 & sd$type_a > 0)
  tibble(fit = lab, quantity = c("All hut arms", "Untreated", "Pyrethroid-only", "PBO", "Dual-AI",
                                 paste0("Aged arms (", length(aged), ")"), paste0("Aged arms, ", c("pyrethroid-only", "PBO", "dual-AI"))),
         mean_ll = c(mean(tot), mean(d$ll_untr), mean(d$ll_pyr), mean(d$ll_pbo), mean(d$ll_dual), mean(rowSums(LL[, aged])),
                     map_dbl(1:3, \(t) mean(rowSums(LL[, aged[sd$type_a[aged] == t], drop = FALSE])))))
})
write_csv(fit_tab, file.path(OUT, "tnet_fit.csv"))
cat("\nposterior mean log-likelihood (nats):\n")
print(fit_tab %>% pivot_wider(names_from = fit, values_from = mean_ll) %>% mutate(diff = T_net - Main) %>% mutate(across(where(is.numeric), ~ round(.x, 1))))

# --- 4. diagnostics and correlations ---------------------------------------------------------------------------------
diag <- imap_dfr(fits, function(f, lab) { x <- readRDS(file.path(SV_OUT, "fits", paste0(f, ".rds")))$diag
  x %>% mutate(fit = lab, ess_per_s = min_ess / (minutes * 60)) })
write_csv(diag, file.path(OUT, "tnet_diag.csv")); print(diag)
d <- dd[["T_net"]]
cr <- tibble(with = c("T_pyr", "T_PBO", "T_chl"), cor_log = map_dbl(1:3, \(j) cor(log(d$T_net), log(d$T_half[, j]))),
             cor = map_dbl(1:3, \(j) cor(d$T_net, d$T_half[, j])))
cat("\nposterior correlation of T_net with each chemical half-life (log scale and natural scale):\n"); print(cr %>% mutate(across(where(is.numeric), ~ round(.x, 2))))
cat("T_net posterior quantiles (years) 2.5/25/50/75/97.5%:", round(quantile(d$T_net, c(0.025, 0.25, 0.5, 0.75, 0.975)), 2),
    "\nprior LogNormal(log 2, 1) quantiles:", round(qlnorm(c(0.025, 0.25, 0.5, 0.75, 0.975), log(2), 1), 2),
    "\nsd of log T_net: posterior", round(sd(log(d$T_net)), 2), "prior 1\n")
write_csv(cr, file.path(OUT, "tnet_correlations.csv"))
