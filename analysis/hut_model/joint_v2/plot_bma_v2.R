# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# As joint/bma_both_forms.R, from the joint_v2 fits: model averages of scenarios B-E within each form and
# across both, weighted by the full marginal likelihood (ml/weights_v2.csv), equal prior odds; curves at a
# typical site (no site effect). The earlier run's both-forms average (joint/draws_bma_both_forms.csv) is
# drawn for comparison. Bands are pointwise 2.5-97.5% quantiles of the draws
suppressMessages({library(tidyverse); library(patchwork)})
V <- "/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/joint_v2"
J <- "/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/joint"
wt <- read_csv(file.path(V, "ml/weights_v2.csv"), show_col_types = FALSE)
k_grid <- c(0.005, seq(0.01, 1, by = 0.01))
logit_g <- function(k, a, b, form) if (form == "loglogistic") a * (log(b) - log(k)) else b * (a - k)
curves <- function(form, sc, n = 1000) {
  s <- readRDS(file.path(V, "fits", paste0("draws_", form, "_", sc, "_base.rds")))[c("a", "b", "theta_0", "lambda")]
  s <- lapply(s, as.vector)
  set.seed(match(sc, LETTERS) + 10 * (form == "logistic")); i <- sample(length(s$a), n, replace = TRUE)
  map_dfr(seq_len(n), function(d) {
    l1 <- logit_g(k_grid, s$a[i[d]], s$b[i[d]], form); l0 <- logit_g(1, s$a[i[d]], s$b[i[d]], form)
    tibble(form = form, scenario = sc, draw = d, k = k_grid, m_pyr = 1 - plogis(l1),
           m_dual = 1 - plogis(l1 - (s$theta_0[i[d]] + s$lambda[i[d]] * (l1 - l0))))
  })
}
all <- map_dfr(seq_len(nrow(wt)), function(r) curves(wt$form[r], wt$scenario[r]))
mix <- function(rows, label, n = 4000) {
  w <- rows$weight / sum(rows$weight)
  set.seed(42)
  pick <- sample(seq_len(nrow(rows)), n, replace = TRUE, prob = w)
  tibble(draw_new = seq_len(n), form = rows$form[pick], scenario = rows$scenario[pick], draw = sample(1000, n, replace = TRUE)) %>%
    inner_join(all, by = c("form", "scenario", "draw"), relationship = "many-to-many") %>%
    transmute(model = label, draw = draw_new, k, m_pyr, m_dual)
}
avg <- bind_rows(mix(filter(wt, form == "logistic"), "New: logistic scenarios"),
                 mix(filter(wt, form == "loglogistic"), "New: log-logistic scenarios"),
                 mix(wt, "New: both forms"),
                 read_csv(file.path(J, "draws_bma_both_forms.csv"), show_col_types = FALSE) %>% mutate(model = "Earlier run: both forms"))
write_csv(filter(avg, model == "New: both forms") %>% select(draw, k, m_pyr, m_dual), file.path(V, "draws_bma_both_forms_v2.csv"))
summ <- avg %>% mutate(ratio = m_dual / m_pyr) %>% group_by(model, k) %>%
  summarise(across(c(m_pyr, m_dual, ratio), list(med = median, lo = ~ quantile(.x, 0.025), hi = ~ quantile(.x, 0.975))), .groups = "drop")
write_csv(summ, file.path(V, "bma_both_forms_v2_summary.csv"))
print(summ %>% filter(k %in% c(0.005, 0.2, 0.5, 1)) %>% select(model, k, starts_with("m_dual"), starts_with("ratio")) %>%
        mutate(across(where(is.double), ~ round(.x, 2))), width = 200)
levs <- c("New: both forms", "New: logistic scenarios", "New: log-logistic scenarios", "Earlier run: both forms")
cols <- c("New: both forms" = "#E08214", "New: logistic scenarios" = "#1B7837", "New: log-logistic scenarios" = "#762A83",
          "Earlier run: both forms" = "#636363")
ltys <- c("New: both forms" = "solid", "New: logistic scenarios" = "solid", "New: log-logistic scenarios" = "solid",
          "Earlier run: both forms" = "22")
# draw order: the per-form averages first (thinner), the both-forms averages on top; legend order levs
summ <- summ %>% mutate(model = factor(model, levels = c("New: logistic scenarios", "New: log-logistic scenarios",
                                                         "Earlier run: both forms", "New: both forms")))
lwd <- c("New: both forms" = 1, "New: logistic scenarios" = 0.55, "New: log-logistic scenarios" = 0.55, "Earlier run: both forms" = 0.8)
banded <- c("New: both forms", "Earlier run: both forms")
band <- function(v, ylab, log_y = FALSE) {
  p <- ggplot(summ, aes(k, colour = model, fill = model, linetype = model)) +
    geom_ribbon(data = filter(summ, model %in% banded), aes(ymin = .data[[paste0(v, "_lo")]], ymax = .data[[paste0(v, "_hi")]]),
                alpha = 0.16, colour = NA) +
    geom_line(aes(y = .data[[paste0(v, "_med")]], linewidth = model)) +
    scale_x_continuous(labels = function(x) 100 * x, name = "Bioassay mortality (%)")
  if (log_y) p + geom_hline(yintercept = 1, colour = grey(0.3)) +
    scale_y_log10(breaks = c(1, 1.5, 2, 3, 5, 10, 20), name = ylab) + coord_cartesian(ylim = c(0.9, 25))
  else p + scale_y_continuous(labels = function(x) 100 * x, limits = c(0, 1), name = ylab)
}
fig <- (band("m_pyr", "Pyrethroid-only hut mortality (%)") | band("m_dual", "Dual-AI hut mortality (%)") |
          band("ratio", "Dual-AI / pyrethroid-only", TRUE)) + plot_layout(guides = "collect") &
  scale_colour_manual(values = cols, name = NULL, breaks = levs) & scale_fill_manual(values = cols, name = NULL, breaks = levs) &
  scale_linetype_manual(values = ltys, name = NULL, breaks = levs) & scale_linewidth_manual(values = lwd, name = NULL, breaks = levs) &
  theme_classic(base_size = 11) & theme(legend.position = "bottom", legend.key.width = unit(1.6, "lines"))
ggsave(file.path(V, "bma_both_forms_v2.png"), fig, width = 13, height = 4.8, dpi = 250, bg = "white")
