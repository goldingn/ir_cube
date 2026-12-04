# Effectiveness curves and break-even susceptibility from one simulator's
# emulator (emulator.R), for posterior draws of hut mortality against
# bioassay mortality k, read from one file with columns draw, k, m_pyr
# (pyrethroid-only nets), m_dual (dual-AI nets), so the draws can be swapped
# without rerunning simulations or the emulator. Draw sets (argument 2):
#   hazard          the additive-hazard hut-trial model (dual_ai/joint_v4), its
#                   model chosen by the scenario evidence: 72 h mortality of
#                   unused nets at a typical trial, background included
#                   (dual_ai/joint_v4/draws_main.csv, make_draws.R); the
#                   main set, used for Fig. 5
#   hazard_no_pbo   the same model fitted without the PBO arms
#                   (dual_ai/joint_v4/draws_no_pbo.csv), a sensitivity set
#   hazard_reversion, hazard_superiority, hazard_churcher
#                   the same model under one dual-AI scenario each: no
#                   advantage when susceptible, advantage irrespective of
#                   resistance, Churcher et al.'s chain (draws_reversion.csv,
#                   draws_superiority.csv, draws_churcher.csv), sensitivity sets
#   hazard_bma      the free, reversion-only and superiority-only draws mixed
#                   by their evidence (draws_bma.csv, make_draws_bma.R)
#   bma_both_forms  a model average of the joint model's scenarios across
#                   both of Nash's forms, logistic and log-logistic
#                   (dual_ai/joint/draws_bma_both_forms.csv), the earlier
#                   joint model; the main set of the Fig. 5 test
#   bma_logistic    a model average of the logistic scenarios only
#                   (dual_ai/joint/draws_bma_logistic.csv)
#   F               the logistic general scenario F at the typical site
#                   (results/draws_logistic_F.csv, make_draws_F.R)
# A set with more than n_curve_draws draws is thinned to n_curve_draws,
# evenly; each draw's m is interpolated onto k = 0, 0.01, ..., 1 (linear,
# constant beyond the file's k range: the model-average files start at
# k = 0.005, so k = 0 takes the value at 0.005).
# Hut mortality above m_max (0.95, the design's top) is set to m_max: the
# emulator is not extrapolated.
# At each MINT prevalence level, read as PfPR2-10 (annual mean in the year
# before distribution; or another measure, argument 3), each stratum's log
# EIR giving it (the inverse of its prevalence smooth), and there the
# fraction of cases averted A(m) = 1 - exp(y(m)):
#   e(k)   = A(m_pyr(k)) / A(m_pyr(1))      pyrethroid-only nets
#   e_d(k) = A(m_dual(k)) / A(m_pyr(1))     dual-AI nets
# both relative to pyrethroid-only nets against susceptible mosquitoes, on
# k = 0, 0.01, ..., 1; the 8 strata averaged with equal weight, as Fig. 5;
# then the break-even k*, where e(k) = e* e_d(k) (break_even_susceptibility()
# of R/net_effectiveness.R: 1 = none, dual-AI nets the better buy at every k).
# MINT's curves and e* are read from the epi-impact worktree's
# R/net_effectiveness.R (read-only).
# Writes results/<simulator>/curves<suffix>.rds and k_star<suffix>.csv, and
# figures/curves_<simulator><suffix>.png; suffix "" for hazard at
# the main measure, else _<draw set> and/or _<measure>.
# Usage: Rscript curves.R <simulator>
#          [hazard | hazard_no_pbo | hazard_reversion | hazard_superiority |
#           hazard_churcher | hazard_bma | bma_both_forms | bma_logistic | F]
#          [prevalence column]
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
suppressMessages({
  library(tidyverse)
  library(mgcv)
})
source(file.path(HUT, "mint_sim/common.R"))
source(file.path(HUT, "mint_sim", "load_runs.R"))
args <- commandArgs(trailingOnly = TRUE)
simulator <- args[1]
draw_set <- if (length(args) > 1) args[2] else "hazard"
measure <- if (length(args) > 2) args[3] else "pfpr_2_10_mean365"
draw_files <- c(
  hazard = file.path(checks_dir, "dual_ai/joint_v4/draws_main.csv"),
  hazard_no_pbo = file.path(checks_dir, "dual_ai/joint_v4/draws_no_pbo.csv"),
  hazard_reversion = file.path(checks_dir, "dual_ai/joint_v4/draws_reversion.csv"),
  hazard_superiority = file.path(checks_dir,
                                 "dual_ai/joint_v4/draws_superiority.csv"),
  hazard_churcher = file.path(checks_dir, "dual_ai/joint_v4/draws_churcher.csv"),
  hazard_bma = file.path(checks_dir, "dual_ai/joint_v4/draws_bma.csv"),
  bma_logistic = file.path(checks_dir, "dual_ai/joint/draws_bma_logistic.csv"),
  F = file.path(mint_sim_dir, "results", "draws_logistic_F.csv"),
  bma_both_forms = file.path(checks_dir,
                             "dual_ai/joint/draws_bma_both_forms.csv"),
  share_spl = file.path(checks_dir, "dual_ai/share_v1/draws_f3a_spl.csv"))
stopifnot(measure %in% prevalence_columns, draw_set %in% names(draw_files))
suffix <- paste0(if (draw_set == "hazard") "" else
                   paste0("_", draw_set),
                 if (measure == "pfpr_2_10_mean365") "" else
                   paste0("_", measure))
emulator <- readRDS(file.path(results_dir(simulator), "emulator.rds"))

# MINT's curves, e* and k* (R/net_effectiveness.R, run in the epi-impact
# worktree, which it reads but does not write)
mint <- local({
  owd <- setwd(epi_worktree)
  on.exit(setwd(owd))
  env <- new.env()
  sys.source("R/net_effectiveness.R", envir = env)
  env
})
break_even <- mint$break_even

# posterior draws of the hut mortality curves, on k_grid
hut <- read_csv(draw_files[[draw_set]], show_col_types = FALSE)
stopifnot(all(c("draw", "k", "m_pyr", "m_dual") %in% names(hut)))
draw_ids <- sort(unique(hut$draw))
if (length(draw_ids) > n_curve_draws) {
  draw_ids <- draw_ids[round(seq(1, length(draw_ids),
                                 length.out = n_curve_draws))]
}
hut <- hut %>%
  filter(draw %in% draw_ids) %>%
  group_by(draw) %>%
  reframe(m1 = approx(k, m_pyr, xout = k_grid, rule = 2)$y,
          m2 = approx(k, m_dual, xout = k_grid, rule = 2)$y,
          k = k_grid) %>%
  group_by(draw) %>%
  mutate(m1_ref = m1[k == 1], draw = cur_group_id()) %>%
  ungroup()
n_draws_used <- n_distinct(hut$draw)
clamped <- c(m1 = mean(hut$m1 > m_max), m2 = mean(hut$m2 > m_max))

# each stratum's log EIR at each prevalence level
inverse_prevalence <- function(fit, range, p) {
  f <- function(x) predict(fit, data.frame(log_eir = x)) - qlogis(p)
  if (f(range[1]) > 0 || f(range[2]) < 0) {
    return(NA_real_)
  }
  uniroot(f, range, tol = 1e-8)$root
}
levels <- expand_grid(stratum = strata$stratum,
                      prevalence = prevalence_levels) %>%
  mutate(log_eir = map2_dbl(stratum, prevalence, function(s, p) {
    inverse_prevalence(emulator[[s]]$prevalence[[measure]],
                       emulator[[s]]$log_eir_range, p)
  }))
if (anyNA(levels$log_eir)) {
  warning("prevalence levels outside the design: ",
          paste(with(filter(levels, is.na(log_eir)),
                     paste0(stratum, ":", prevalence)), collapse = ", "))
}

# A(m) on a fine grid of m at each stratum and level, interpolated at each
# draw's m1(k), m2(k), m1(1)
m_fine <- seq(0, m_max, by = 0.001)
clamp <- function(m) pmin(pmax(m, 0), m_max)
stratum_curves <- levels %>%
  filter(!is.na(log_eir)) %>%
  pmap_dfr(function(stratum, prevalence, log_eir) {
    y <- predict(emulator[[stratum]]$effect,
                 data.frame(log_eir = log_eir, m = m_fine))
    averted <- function(m) approx(m_fine, 1 - exp(y), clamp(m))$y
    hut %>%
      transmute(stratum = stratum, prevalence = prevalence, draw, k,
                e = averted(m1) / averted(m1_ref),
                e_d = averted(m2) / averted(m1_ref))
  })

# the strata averaged, and k*
curves <- stratum_curves %>%
  group_by(draw, prevalence, k) %>%
  summarise(e = mean(e), e_d = mean(e_d), strata = n(), .groups = "drop") %>%
  mutate(threshold = break_even * e_d)
if (any(curves$strata < nrow(strata))) {
  warning("some levels average fewer than ", nrow(strata), " strata: ",
          paste(unique(curves$prevalence[curves$strata < nrow(strata)]),
                collapse = ", "))
}
k_star <- curves %>%
  group_by(draw, prevalence) %>%
  summarise(k_star = mint$break_even_susceptibility(k, e - threshold),
            .groups = "drop")

saveRDS(list(simulator = simulator, draw_set = draw_set,
             draw_file = draw_files[[draw_set]], measure = measure,
             levels = levels, clamped = clamped,
             stratum_curves = stratum_curves,
             curves = curves, k_star = k_star, break_even = break_even),
        file.path(results_dir(simulator), paste0("curves", suffix, ".rds")))

# k* by prevalence: posterior median and 95% interval (1 = none), and MINT's
pct <- function(x) if_else(x >= 1, "none", sprintf("%.1f", 100 * x))
k_table <- k_star %>%
  group_by(prevalence) %>%
  summarise(median = median(k_star),
            lower = quantile(k_star, 0.025, type = 1),
            upper = quantile(k_star, 0.975, type = 1),
            p_none = mean(k_star >= 1),
            .groups = "drop") %>%
  left_join(transmute(mint$prevalence_break_even, prevalence,
                      mint = k_star), by = "prevalence") %>%
  mutate(text = sprintf("%2.0f%%: %s [%s, %s], P(none) %.2f; MINT %s",
                        100 * prevalence, pct(median), pct(lower),
                        pct(upper), p_none, pct(mint)))
write_csv(select(k_table, -text),
          file.path(results_dir(simulator),
                    paste0("k_star", suffix, ".csv")))
cat(sprintf(paste0("\n%s, draws %s (%s), prevalence %s: e* = %.4f; %d draws;",
                   " m clamped at %.2f in"),
            simulator, draw_set, draw_files[[draw_set]], measure, break_even,
            n_draws_used, m_max),
    sprintf("%.1f%% of m1, %.1f%% of m2 values\n", 100 * clamped[["m1"]],
            100 * clamped[["m2"]]))
cat("log EIR at each level (rows strata, columns prevalence):\n")
print(round(xtabs(log_eir ~ stratum + prevalence, levels), 2))
cat("\nBreak-even k* (bioassay mortality, %) by PfPR: posterior median",
    "[95% interval], P(none = dual-AI better at every k); MINT's (PfPR0-5):\n")
cat(k_table$text, sep = "\n")

# the figure: e(k) and e* e_d(k) by prevalence, pointwise 95% bands of the
# draws, beside MINT's smoothed band means (dashed)
bands <- curves %>%
  pivot_longer(c(e, threshold), names_to = "curve") %>%
  group_by(prevalence, k, curve) %>%
  summarise(median = median(value),
            lower = quantile(value, 0.025),
            upper = quantile(value, 0.975), .groups = "drop")
mint_lines <- mint$mint_prevalence_curves %>%
  transmute(prevalence, k = susceptibility, e = effectiveness, threshold) %>%
  pivot_longer(c(e, threshold), names_to = "curve")
curve_cols <- c(e = "#2B7BC4", threshold = "#AE017E")
curve_labels <- c(e = "Pyrethroid-only e(k)",
                  threshold = "Break-even e* e_d(k)")
facet_labels <- setNames(
  sprintf("PfPR %.0f%%\nk* %s", 100 * k_table$prevalence,
          if_else(k_table$median >= 1, "none",
                  sprintf("%.0f%% [%s, %s]", 100 * k_table$median,
                          pct(k_table$lower), pct(k_table$upper)))),
  k_table$prevalence)
fig <- ggplot(bands, aes(k, colour = curve, fill = curve)) +
  geom_ribbon(aes(ymin = lower, ymax = upper), colour = NA, alpha = 0.25) +
  geom_line(aes(y = median), linewidth = 0.5) +
  geom_line(data = mint_lines, aes(y = value), linetype = 2,
            linewidth = 0.4) +
  facet_wrap(~ prevalence, nrow = 2,
             labeller = labeller(prevalence = facet_labels)) +
  scale_colour_manual(values = curve_cols, labels = curve_labels,
                      name = NULL) +
  scale_fill_manual(values = curve_cols, labels = curve_labels, name = NULL) +
  scale_x_continuous(labels = scales::percent, breaks = c(0, 0.5, 1)) +
  scale_y_continuous(labels = scales::percent) +
  labs(x = "Bioassay mortality k",
       y = "Cases averted, relative to pyrethroid-only nets at k = 1",
       title = sprintf("Effectiveness curves, %s; hut mortality draws %s",
                       simulator, draw_set),
       subtitle = paste0("Solid: posterior median and 95% pointwise band (",
                         n_draws_used, " draws). Dashed: MINT's smoothed",
                         " band means (R/net_effectiveness.R; prevalence",
                         " there is PfPR0-5).\nPrevalence here: ", measure,
                         "; 8 strata averaged equally. k*: posterior",
                         " median [95% interval], %")) +
  theme_minimal(base_size = 9) +
  theme(legend.position = "bottom", panel.grid.minor = element_blank())
file <- file.path(mint_sim_dir, "figures",
                  paste0("curves_", simulator, suffix, ".png"))
ggsave(file, fig, width = 9, height = 6, dpi = 200, bg = "white")
cat("wrote", file, "\n")
