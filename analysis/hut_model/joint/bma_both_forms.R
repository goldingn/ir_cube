# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# Model averages of the scenarios (B-E) within each Nash form and across
# both: weights from the full marginal likelihood p(y2, y1, Nash) = the
# form's p(y1, Nash) (ml/ml_forms.csv, use_y1 1, base priors) times the
# scenario's conditional p(y2 | y1, Nash) (ml/bayes_factors_vs_churcher.csv),
# equal prior odds. Curves at a typical site (no site effect)
suppressMessages({library(rstan); library(tidyverse)})
J <- "/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/joint"
den <- read_csv(file.path(J, "ml/ml_forms.csv"), show_col_types = FALSE) %>%
  filter(use_y1 == 1, ab_scale == 1) %>% select(form, log_den = logml)
ml <- read_csv(file.path(J, "ml/bayes_factors_vs_churcher.csv"), show_col_types = FALSE) %>%
  filter(prior == "base", form != "independent", scenario %in% c("B", "C", "D", "E")) %>%
  left_join(den, by = "form") %>% mutate(log_ml = log_den + cond)
k_grid <- c(0.005, seq(0.01, 1, by = 0.01))
logit_g <- function(k, a, b, form) if (form == "loglogistic") a * (log(b) - log(k)) else b * (a - k)
curves <- function(form, sc, n = 1000) {
  file <- file.path(J, paste0("fit_", if (form == "logistic") "logistic_" else "", sc, ".rds"))
  s <- lapply(rstan::extract(readRDS(file))[c("a", "b", "theta_0", "lambda")], as.vector)
  set.seed(match(sc, LETTERS) + 10 * (form == "logistic")); i <- sample(length(s$a), n, replace = TRUE)
  map_dfr(seq_len(n), function(d) {
    l1 <- logit_g(k_grid, s$a[i[d]], s$b[i[d]], form); l0 <- logit_g(1, s$a[i[d]], s$b[i[d]], form)
    tibble(form = form, scenario = sc, draw = d, k = k_grid, m_pyr = 1 - plogis(l1),
           m_dual = 1 - plogis(l1 - (s$theta_0[i[d]] + s$lambda[i[d]] * (l1 - l0))))
  })
}
all <- map_dfr(seq_len(nrow(ml)), function(r) curves(ml$form[r], ml$scenario[r]))
mix <- function(rows, label, n = 4000) {
  w <- exp(rows$log_ml - max(rows$log_ml)); w <- w / sum(w)
  cat(label, ":", paste(sprintf("%s %s %.3f", rows$form, rows$scenario, w), collapse = "; "), "\n")
  set.seed(42)
  pick <- sample(seq_len(nrow(rows)), n, replace = TRUE, prob = w)
  picks <- tibble(draw_new = seq_len(n), form = rows$form[pick], scenario = rows$scenario[pick],
                  draw = sample(1000, n, replace = TRUE))
  picks %>% inner_join(all, by = c("form", "scenario", "draw"), relationship = "many-to-many") %>%
    transmute(model = label, draw = draw_new, k, m_pyr, m_dual)
}
avg <- bind_rows(mix(filter(ml, form == "logistic"), "Logistic scenarios"),
                 mix(filter(ml, form == "loglogistic"), "Log-logistic scenarios"),
                 mix(ml, "Both forms"))
write_csv(filter(avg, model == "Both forms") %>% select(draw, k, m_pyr, m_dual),
          file.path(J, "draws_bma_both_forms.csv"))
summ <- avg %>% mutate(ratio = m_dual / m_pyr) %>% group_by(model, k) %>%
  summarise(across(c(m_pyr, m_dual, ratio), list(med = median, lo = ~ quantile(.x, 0.025), hi = ~ quantile(.x, 0.975))),
            .groups = "drop")
print(summ %>% filter(k %in% c(0.005, 0.2, 0.5, 1)) %>% select(model, k, starts_with("m_dual"), starts_with("ratio")) %>%
        mutate(across(where(is.double), ~ round(.x, 2))), width = 200)
cols <- c("Logistic scenarios" = "#1B7837", "Log-logistic scenarios" = "#762A83", "Both forms" = "#E08214")
band <- function(v, ylab, log_y = FALSE) {
  p <- ggplot(summ, aes(k, fill = model, colour = model)) +
    geom_ribbon(aes(ymin = .data[[paste0(v, "_lo")]], ymax = .data[[paste0(v, "_hi")]]), alpha = 0.18, colour = NA) +
    geom_line(aes(y = .data[[paste0(v, "_med")]]), linewidth = 0.8) +
    scale_x_continuous(labels = function(x) 100 * x, name = "Bioassay mortality (%)")
  if (log_y) p + geom_hline(yintercept = 1, colour = grey(0.3)) +
    scale_y_log10(breaks = c(1, 1.5, 2, 3, 5, 10, 20), name = ylab) + coord_cartesian(ylim = c(0.9, 25))
  else p + scale_y_continuous(labels = function(x) 100 * x, limits = c(0, 1), name = ylab)
}
suppressMessages(library(patchwork))
fig <- (band("m_pyr", "Pyrethroid-only hut mortality (%)") | band("m_dual", "Dual-AI hut mortality (%)") |
          band("ratio", "Dual-AI / pyrethroid-only", TRUE)) + plot_layout(guides = "collect") &
  scale_colour_manual(values = cols, name = NULL) & scale_fill_manual(values = cols, name = NULL) &
  theme_classic(base_size = 11) & theme(legend.position = "bottom")
ggsave(file.path(J, "bma_both_forms.png"), fig, width = 13, height = 4.6, dpi = 250, bg = "white")
