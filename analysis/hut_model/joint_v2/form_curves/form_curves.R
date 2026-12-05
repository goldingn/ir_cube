# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# Model averages of scenarios B-E within each Nash form, for the earlier run (Churcher et al.'s data) and the
# new run (with the newer trials). Weights: new run, stepping stone (ml/weights_v2.csv, within_form); earlier
# run, Savage-Dickey density ratios from its saved fits (joint/ml/savage_dickey_v1.csv), since its bridge
# sampling estimates were off by up to 2 log units. B's Savage-Dickey value is the mean of its two routes
# (via C and via D). Curves at a typical site (no site effect); bands are pointwise 2.5-97.5% quantiles.
# Points: the data (with their site effects); filled in both runs, open in the new run only
suppressMessages({library(tidyverse); library(patchwork)})
V <- "/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/joint_v2"
J <- "/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/joint"
k_grid <- c(0.005, seq(0.01, 1, by = 0.01))
logit_g <- function(k, a, b, form) if (form == "loglogistic") a * (log(b) - log(k)) else b * (a - k)

sd1 <- read_csv(file.path(J, "ml/savage_dickey_v1.csv"), show_col_types = FALSE)
w_old <- map_dfr(c("loglogistic", "logistic"), function(f) {
  s <- deframe(sd1 %>% filter(form == f) %>% select(comparison, savage_dickey))
  rel <- c(B = mean(c(s[["C vs F"]] + s[["B vs C"]], s[["D vs F"]] + s[["B vs D"]])), C = s[["C vs F"]],
           D = s[["D vs F"]], E = s[["E vs F"]])
  tibble(form = f, scenario = names(rel), weight = exp(rel - max(rel)) / sum(exp(rel - max(rel))))
})
w_new <- read_csv(file.path(V, "ml/weights_v2.csv"), show_col_types = FALSE) %>%
  select(form, scenario, weight = within_form)
weights <- bind_rows(w_old %>% mutate(run = "earlier"), w_new %>% mutate(run = "new"))
print(weights %>% pivot_wider(names_from = run, values_from = weight) %>% mutate(across(where(is.double), ~ round(.x, 2))))

draws_of <- function(run, form, sc) {
  if (run == "new") {
    s <- readRDS(file.path(V, "fits", paste0("draws_", form, "_", sc, "_base.rds")))[c("a", "b", "theta_0", "lambda")]
  } else {
    s <- rstan::extract(readRDS(file.path(J, paste0("fit_", if (form == "logistic") "logistic_" else "", sc, ".rds"))),
                        pars = c("a", "b", "theta_0", "lambda"))
  }
  lapply(s, as.vector)
}
curves <- function(run, form, n) {
  w <- weights %>% filter(run == !!run, form == !!form)
  set.seed(1)
  pick <- sample(w$scenario, n, replace = TRUE, prob = w$weight)
  map_dfr(unique(pick), function(sc) {
    s <- draws_of(run, form, sc)
    i <- sample(length(s$a), sum(pick == sc), replace = TRUE)
    map_dfr(i, function(d) {
      l1 <- logit_g(k_grid, s$a[d], s$b[d], form); l0 <- logit_g(1, s$a[d], s$b[d], form)
      m_pyr <- 1 - plogis(l1)
      m_dual <- 1 - plogis(l1 - (s$theta_0[d] + s$lambda[d] * (l1 - l0)))
      tibble(k = k_grid, m_pyr, m_dual, ratio = m_dual / m_pyr)
    })
  }) %>% mutate(run = run, form = form)
}
all <- map_dfr(c("earlier", "new"), function(r) map_dfr(c("loglogistic", "logistic"), function(f) curves(r, f, 4000)))
summ <- all %>% group_by(run, form, k) %>%
  summarise(across(c(m_pyr, m_dual, ratio), list(med = median, lo = ~ quantile(.x, 0.025), hi = ~ quantile(.x, 0.975))),
            .groups = "drop")
write_csv(summ, file.path(V, "form_curves/form_curves_summary.csv"))
print(summ %>% filter(k %in% c(0.01, 0.2, 0.5, 1)) %>% mutate(across(where(is.double), ~ round(.x, 2))) %>%
        select(run, form, k, m_pyr_med, m_dual_med, ratio_med, ratio_lo, ratio_hi), n = Inf)

# data
pyr <- read_csv(file.path(V, "data_pyr.csv"), show_col_types = FALSE) %>% filter(source != "source") %>%
  transmute(k = D_b / N_b, m = D_h / N_h, data = if_else(source == "Churcher 51", "Churcher et al.", "Newer trials"),
            arm = "Pyrethroid-only trials (24 h)")
# a trial linked to one of the pyrethroid-only rows takes that row's bioassay
pyr_k <- read_csv(file.path(V, "data_pyr.csv"), show_col_types = FALSE) %>% filter(source != "source") %>%
  pull(D_b) / read_csv(file.path(V, "data_pyr.csv"), show_col_types = FALSE) %>% filter(source != "source") %>% pull(N_b)
trials <- read_csv(file.path(V, "data_dual_trials.csv"), show_col_types = FALSE) %>%
  transmute(j, k = if_else(link > 0, pyr_k[pmax(link, 1)], D_b / N_b), m = d1 / n1,
            data = if_else(source == "Churcher 26", "Churcher et al.", "Newer trials"))
arms <- read_csv(file.path(V, "data_dual_arms.csv"), show_col_types = FALSE) %>%
  transmute(j, m = d2 / n2) %>% inner_join(trials %>% select(j, k, data), by = "j")
pyr_points <- bind_rows(pyr, trials %>% select(-j) %>% mutate(arm = "Dual-AI trials' pyrethroid-only arms (72 h)")) %>%
  filter(!is.na(k))
dual_points <- arms %>% filter(!is.na(k))
cat("points: pyrethroid-only", nrow(pyr_points), "dual-AI", nrow(dual_points), "\n")

form_labels <- c(loglogistic = "Log-logistic", logistic = "Logistic")
summ <- summ %>% mutate(form = factor(form_labels[form], levels = form_labels),
                        run = factor(run, levels = c("earlier", "new"), labels = c("Churcher et al.'s data", "With newer trials")))
expand_forms <- function(d) crossing(d, form = factor(form_labels, levels = form_labels))
cols <- c("Churcher et al.'s data" = "#636363", "With newer trials" = "#E08214")
column <- function(v, ylab, points = NULL, log_y = FALSE) {
  p <- ggplot(summ, aes(k)) +
    geom_ribbon(aes(ymin = .data[[paste0(v, "_lo")]], ymax = .data[[paste0(v, "_hi")]], fill = run), alpha = 0.18) +
    geom_line(aes(y = .data[[paste0(v, "_med")]], colour = run, linetype = run), linewidth = 0.8) +
    facet_wrap(~ form, ncol = 1) +
    scale_x_continuous(labels = function(x) 100 * x, name = "Bioassay mortality (%)")
  if (!is.null(points)) {
    p <- p + geom_point(data = expand_forms(points), aes(y = m, shape = interaction(data, arm, sep = ": ")),
                        size = 1.4, colour = grey(0.25), stroke = 0.4, alpha = 0.8, show.legend = TRUE) +
      guides(colour = "none", fill = "none", linetype = "none", shape = guide_legend(ncol = 2, order = 2))
  } else {
    p <- p + guides(colour = guide_legend(order = 1), fill = guide_legend(order = 1), linetype = guide_legend(order = 1))
  }
  if (log_y) {
    p + geom_hline(yintercept = 1, colour = grey(0.3)) +
      scale_y_log10(breaks = c(1, 1.5, 2, 3, 5, 10, 20), name = ylab) + coord_cartesian(ylim = c(0.9, 25))
  } else {
    p + scale_y_continuous(labels = function(x) 100 * x, name = ylab) + coord_cartesian(ylim = c(0, 1))
  }
}
dual_points <- dual_points %>% mutate(arm = "Dual-AI arms (72 h)")
shapes <- c("Churcher et al.: Pyrethroid-only trials (24 h)" = 16,
            "Churcher et al.: Dual-AI trials' pyrethroid-only arms (72 h)" = 17,
            "Churcher et al.: Dual-AI arms (72 h)" = 15,
            "Newer trials: Pyrethroid-only trials (24 h)" = 1,
            "Newer trials: Dual-AI trials' pyrethroid-only arms (72 h)" = 2,
            "Newer trials: Dual-AI arms (72 h)" = 0)
fig <- (column("m_pyr", "Pyrethroid-only hut mortality (%)", pyr_points) |
          column("m_dual", "Dual-AI hut mortality (%)", dual_points) |
          column("ratio", "Dual-AI / pyrethroid-only", log_y = TRUE)) +
  plot_layout(guides = "collect") &
  scale_colour_manual(values = cols, name = NULL) & scale_fill_manual(values = cols, name = NULL) &
  scale_linetype_manual(values = c("Churcher et al.'s data" = "22", "With newer trials" = "solid"), name = NULL) &
  scale_shape_manual(values = shapes, limits = names(shapes), drop = FALSE, name = NULL) &
  theme_classic(base_size = 11) &
  theme(legend.position = "bottom", legend.box = "vertical", strip.background = element_blank(),
        strip.text = element_text(size = 11, face = "bold"), legend.key.width = unit(1.6, "lines"))
ggsave(file.path(V, "form_curves/form_curves.png"), fig, width = 13, height = 8.5, dpi = 220, bg = "white")
