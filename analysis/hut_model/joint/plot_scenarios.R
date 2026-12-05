# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# The two datasets with each scenario's fit (joint model) and MINT's curves:
# top, Churcher's 51 trials (bioassay vs pyrethroid-only hut mortality) with
# the scenario's pyrethroid-only curve (median, pointwise 95% over draws);
# bottom, the 26 dual-AI trials (pyrethroid-only vs dual-AI hut mortality)
# with the scenario's within-site curve as resistance varies, at a site with
# no site effect: 40 posterior draws (thin) and the curve of the posterior
# medians at each bioassay mortality (thick), from 0.5% (open end) to 100%
# (filled point). MINT: Churcher's median log-logistic and their MINT-era
# dual-AI curve
suppressMessages({library(rstan); library(tidyverse)})
# Nash's functional form for the bioassay-hut curve: log-logistic (Churcher's)
# or logistic (Nash's Supplementary file 5); the joint fits, the Churcher
# column's bioassay-hut posterior and the output follow it
form <- if (length(commandArgs(TRUE)) > 0) commandArgs(TRUE)[1] else "loglogistic"
stopifnot(form %in% c("loglogistic", "logistic"))
fit_prefix <- if (form == "logistic") "fit_logistic_" else "fit_"
J <- "/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/joint"
N <- "/home/nick/ir_cube_checks/2026-11-30_epi_impact/nash_replicate"
owd <- setwd(file.path(N, "churcher2024_run"))
ex <- parse("R code/Part 1 log logistic fit.R"); for (i in 4:9) eval(ex[[i]])
setwd(owd)
nash <- tibble(k = 1 - data_list_MT$X_b / data_list_MT$N_b,
               m = 1 - data_list_MT$X_h / data_list_MT$N_h, n = data_list_MT$N_h)
dual <- read_csv(file.path(J, "../churcher2024_dual_ai_data_both_arms.csv"), show_col_types = FALSE) %>%
  transmute(x = d_pyr / n_pyr, y = d / n, n = n)
labels <- c(F = "F. General", B = "B. Full reversion", C = "C. Partial reversion",
            D = "D. Superior, unaffected", E = "E. Constant advantage",
            MINT = "Churcher's model\n(their bioassay-hut posterior,\nbeta-binomial dual-AI refit)")
k_grid <- c(0.005, seq(0.01, 1, by = 0.01))
# logit hut survival at bioassay mortality k, under the form
logit_g <- function(k, a, b) {
  if (form == "loglogistic") a * (log(b) - log(k)) else b * (a - k)
}
pyr <- function(k, a, b) 1 - plogis(logit_g(k, a, b))
curves <- map_dfr(c("F", "B", "C", "D", "E"), function(sc) {
  s <- lapply(rstan::extract(readRDS(file.path(J, paste0(fit_prefix, sc, ".rds"))))[c("a", "b", "theta_0", "lambda")], as.vector)
  M1 <- sapply(k_grid, function(k) pyr(k, s$a, s$b))
  M2 <- sapply(k_grid, function(k) {
    l1 <- logit_g(k, s$a, s$b)
    1 - plogis(l1 - (s$theta_0 + s$lambda * (l1 - logit_g(1, s$a, s$b))))
  })
  set.seed(1); pick <- sample(nrow(M1), 40)
  bind_rows(
    tibble(scenario = sc, kind = "median", draw = 0, k = k_grid,
           m1 = apply(M1, 2, median), m2 = apply(M2, 2, median),
           m1_lo = apply(M1, 2, quantile, 0.025), m1_hi = apply(M1, 2, quantile, 0.975),
           m2_lo = apply(M2, 2, quantile, 0.025), m2_hi = apply(M2, 2, quantile, 0.975),
           r = apply(M2 / M1, 2, median), r_lo = apply(M2 / M1, 2, quantile, 0.025),
           r_hi = apply(M2 / M1, 2, quantile, 0.975)),
    map_dfr(seq_along(pick), function(d) {
      tibble(scenario = sc, kind = "draw", draw = d, k = k_grid,
             m1 = M1[pick[d], ], m2 = M2[pick[d], ])
    }))
})
# Churcher's model: the bioassay-hut curve from their saved posterior, and
# their dual-AI logistic refitted with beta-binomial sampling (their
# binomial fit's residuals are 69 times overdispersed; ../fits/beta_binomial.rds)
# on the 26 recovered trials; draws paired at random. The line and band are the posterior's pointwise median and 95%
# their saved log-logistic posterior, or the logistic refit of their 51
# trials (variants v3: their model with Nash's logistic form, binomial)
ll <- if (form == "loglogistic") {
  rstan::extract(readRDS(file.path(N, "Mosq-Net-Efficacy/stan model outputs/log_logistic_fit.RDS")))
} else {
  rstan::extract(readRDS(file.path(N, "variants/fits/v3.rds"))$fit)
}
ll_mint <- rstan::extract(readRDS(file.path(N, "Mosq-Net-Efficacy/stan model outputs/log_logistic_fit.RDS")))
g2 <- rstan::extract(readRDS(file.path(N, "Mosq-Net-Efficacy/stan model outputs/ento_g2_benefit_Apr2022data.RDS")))
bn <- rstan::extract(readRDS(file.path(J, "../fits/beta_binomial.rds")))
bn <- list(alpha1 = as.vector(bn$alpha_1), alpha2 = as.vector(bn$alpha_2))
mint_pyr <- function(k, a, b) 1 / (1 + (k / b)^(-a))
set.seed(2)
n_draw <- 4000
i_ll <- sample(length(ll$a), n_draw, replace = TRUE)
i_bn <- sample(length(bn$alpha1), n_draw, replace = TRUE)
M1 <- sapply(k_grid, function(k) pyr(k, a = as.vector(ll$a)[i_ll], b = as.vector(ll$b)[i_ll]))
M2 <- plogis(as.vector(bn$alpha1)[i_bn] + as.vector(bn$alpha2)[i_bn] * M1)
# their dual-AI curve as a function of pyrethroid-only hut mortality, over
# all of [0, 1]
m1_axis <- seq(0, 1, by = 0.005)
M2_axis <- plogis(outer(as.vector(bn$alpha1), rep(1, length(m1_axis))) +
                    outer(as.vector(bn$alpha2), m1_axis))
mint_axis <- tibble(scenario = factor(labels[["MINT"]], levels = labels), m1 = m1_axis,
                    m2 = apply(M2_axis, 2, median),
                    lower = apply(M2_axis, 2, quantile, 0.025),
                    upper = apply(M2_axis, 2, quantile, 0.975))
# MINT's medians (their saved fits' posterior medians, as MINT's parameters
# used them), dashed in every panel for context
mint_ref_m1 <- mint_pyr(k_grid, a = median(ll_mint$a), b = median(ll_mint$b))
ref_k <- tibble(k = k_grid, m1 = mint_ref_m1,
                m2 = plogis(median(g2$alpha1) + median(g2$alpha2) * mint_ref_m1)) %>%
  mutate(r = m2 / m1)
ref_axis <- tibble(m1 = m1_axis, m2 = plogis(median(g2$alpha1) + median(g2$alpha2) * m1_axis))
curves <- bind_rows(curves,
  tibble(scenario = "MINT", kind = "median", draw = 0, k = k_grid,
         m1 = apply(M1, 2, median), m2 = apply(M2, 2, median),
         m1_lo = apply(M1, 2, quantile, 0.025), m1_hi = apply(M1, 2, quantile, 0.975),
         m2_lo = apply(M2, 2, quantile, 0.025), m2_hi = apply(M2, 2, quantile, 0.975),
         r = apply(M2 / M1, 2, median), r_lo = apply(M2 / M1, 2, quantile, 0.025),
         r_hi = apply(M2 / M1, 2, quantile, 0.975))) %>%
  mutate(scenario = factor(labels[scenario], levels = labels))
green <- "#1B7837"
panel <- function(data_layer, x, y, xlab, ylab, top, dual_k = FALSE) {
  med <- filter(curves, kind == "median")
  ends <- med %>% group_by(scenario) %>% filter(k %in% c(min(k), max(k)))
  p <- ggplot() + data_layer
  if (dual_k) {
    p <- p +
      geom_line(data = ref_k, aes(k, m2), linetype = 2, colour = grey(0.35), linewidth = 0.5) +
      geom_ribbon(data = med, aes(x = k, ymin = m2_lo, ymax = m2_hi),
                  fill = green, alpha = 0.3) +
      geom_line(data = med, aes(k, m2), colour = green, linewidth = 0.9)
  } else if (top) {
    p <- p +
      geom_line(data = ref_k, aes(k, m1), linetype = 2, colour = grey(0.35), linewidth = 0.5) +
      geom_ribbon(data = med, aes(x = k, ymin = m1_lo, ymax = m1_hi),
                  fill = green, alpha = 0.3) +
      geom_line(data = med, aes(k, m1), colour = green, linewidth = 0.9)
  } else {
    traced <- filter(curves, scenario != labels[["MINT"]])
    p <- p +
      geom_abline(slope = 1, intercept = 0, linetype = 3) +
      geom_line(data = ref_axis, aes(m1, m2), linetype = 2, colour = grey(0.35), linewidth = 0.5) +
      geom_ribbon(data = mint_axis, aes(x = m1, ymin = lower, ymax = upper),
                  fill = green, alpha = 0.3) +
      geom_line(data = mint_axis, aes(m1, m2), colour = green, linewidth = 0.9) +
      geom_path(data = filter(traced, kind == "draw"),
                aes(m1, m2, group = draw), colour = green, alpha = 0.15,
                linewidth = 0.3) +
      geom_path(data = filter(traced, kind == "median"), aes(m1, m2),
                colour = green, linewidth = 0.9) +
      geom_point(data = ends, aes(m1, m2, shape = k == 1), colour = green,
                 fill = green, size = 1.8, stroke = 0.8, show.legend = FALSE) +
      scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1))
  }
  p +
    facet_wrap(~ scenario, nrow = 1, drop = FALSE) +
    scale_size_area(max_size = 5, name = "Mosquitoes\nin the hut") +
    scale_x_continuous(labels = function(v) 100 * v, limits = c(0, 1),
                       breaks = seq(0, 1, 0.25), name = xlab) +
    scale_y_continuous(labels = function(v) 100 * v, limits = c(0, 1),
                       breaks = seq(0, 1, 0.25), name = ylab) +
    coord_equal() +
    theme_classic(base_size = 10) +
    theme(strip.background = element_blank(), panel.spacing = unit(1, "lines"))
}
top <- panel(geom_point(data = nash, aes(k, m, size = n), colour = grey(0.3), alpha = 0.5),
             "k", "m", "Bioassay mortality (%)", "Pyrethroid-only hut\nmortality (%)", TRUE)
bottom <- panel(geom_point(data = dual, aes(x, y, size = n), colour = grey(0.3), alpha = 0.5),
                "x", "y", "Pyrethroid-only hut mortality (%)", "Dual-AI hut\nmortality (%)", FALSE)
# third row: the inferred dual-AI hut mortality against bioassay mortality,
# at a site with no site effect (median, pointwise 95% over draws); no data
# (the dual-AI trials have no bioassays)
third <- panel(NULL, "k", "m2", "Bioassay mortality (%)", "Dual-AI hut\nmortality (%)",
               FALSE, dual_k = TRUE)
# fourth row: the dual-AI net's killing relative to the pyrethroid-only net's
# (hut mortality ratio) against bioassay mortality, same site; 1 = no added
# killing. Log scale: the ratio grows without bound as pyrethroid-only
# mortality falls to 0
fourth <- ggplot() +
  geom_hline(yintercept = 1, colour = grey(0.3)) +
  geom_line(data = ref_k, aes(k, r), linetype = 2, colour = grey(0.35), linewidth = 0.5) +
  geom_ribbon(data = filter(curves, kind == "median"),
              aes(x = k, ymin = r_lo, ymax = r_hi), fill = green, alpha = 0.3) +
  geom_line(data = filter(curves, kind == "median"), aes(k, r), colour = green,
            linewidth = 0.9) +
  facet_wrap(~ scenario, nrow = 1, drop = FALSE) +
  scale_x_continuous(labels = function(v) 100 * v, limits = c(0, 1),
                     breaks = seq(0, 1, 0.25), name = "Bioassay mortality (%)") +
  scale_y_log10(breaks = c(1, 1.5, 2, 3, 5, 10, 20), name = "Dual-AI / pyrethroid-only\nhut mortality") +
  coord_cartesian(ylim = c(0.9, 20)) +
  theme_classic(base_size = 10) +
  theme(strip.background = element_blank(), panel.spacing = unit(1, "lines"),
        aspect.ratio = 1)
suppressMessages(library(patchwork))
fig <- bottom / top / third / fourth +
  plot_annotation(subtitle = paste0("Bioassay-hut curve: ", if (form == "logistic") "Nash's logistic form" else "log-logistic (Churcher's)", ". Dashed grey in every panel: MINT's medians (the curves MINT's simulations used). Top: the 26 dual-AI trials; curves trace a site with no site effect as bioassay mortality\n",
    "runs from 0.5% (open) to 100% (filled); MINT's curve is a function of pyrethroid-only mortality, the points where MINT reads it marked.\n",
    "Middle: Churcher et al.'s 51 trials.\n",
    "Third row: the inferred dual-AI hut mortality against bioassay mortality, same site. ",
    "Bottom: dual-AI over pyrethroid-only hut mortality (log scale; 1 = no added killing)"))
ggsave(file.path(J, if (form == "logistic") "scenarios_datasets_logistic.png" else "scenarios_datasets.png"),
       fig, width = 16, height = 13, dpi = 250, bg = "white")
