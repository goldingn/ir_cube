# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# The dual-AI trials' observed effect against their site bioassay mortality: per dual-AI arm, the
# difference in logit hut mortality, dual-AI minus pyrethroid-only (0.5 added to every count), against the
# trial's bioassay mortality (raw counts; for linked trials, the Churcher row's). Curves: the model's
# effect theta_0 + lambda Delta at a typical site, Delta = logit g(1 - k) - logit g(0): scenario F's
# posterior median and pointwise 95% band, and the medians under B (reversion, theta_0 = 0, lambda = 1)
# and E (superiority, lambda = 0). zeta (per-arm variation) is left out of the curves
suppressMessages(library(tidyverse))
V <- "/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/joint_v2"
tr <- read_csv(file.path(V, "data_dual_trials.csv"), show_col_types = FALSE)
pyr <- read_csv(file.path(V, "data_pyr.csv"), show_col_types = FALSE)
arms <- read_csv(file.path(V, "data_dual_arms.csv"), show_col_types = FALSE)
lg <- function(d, n) qlogis((d + 0.5) / (n + 1))
pts <- arms %>% left_join(tr %>% select(j, link, b_ok, N_b, D_b), by = "j") %>%
  mutate(N_b = if_else(link > 0, pyr$N_b[pmax(link, 1)], N_b), D_b = if_else(link > 0, pyr$D_b[pmax(link, 1)], D_b),
         k = D_b / N_b, effect = lg(d2, n2) - lg(d1, n1), n = pmin(n1, n2),
         data = if_else(source == "new", "New comparison", "Churcher's 26 row (published or public counts)")) %>% filter(!is.na(k))
cat("dual-AI arms with a bioassay:", nrow(pts), "of", nrow(arms), "\n")
kk <- c(0.005, seq(0.01, 1, by = 0.01))
logit_g <- function(k, a, b, form) if (form == "loglogistic") a * (log(b) - log(k)) else b * (a - k)
cur <- map_dfr(c("loglogistic", "logistic"), function(f) map_dfr(c("F", "B", "E"), function(sc) {
  s <- readRDS(file.path(V, "fits", paste0("draws_", f, "_", sc, "_base.rds")))
  i <- seq(1, length(s$a), length.out = 2000)
  m <- sapply(i, function(d) s$theta_0[d] + s$lambda[d] * (logit_g(kk, s$a[d], s$b[d], f) - logit_g(1, s$a[d], s$b[d], f)))
  tibble(form = f, scenario = sc, k = kk, med = apply(m, 1, median), lo = apply(m, 1, quantile, 0.025), hi = apply(m, 1, quantile, 0.975))
}))
cur <- cur %>% mutate(form = recode(form, loglogistic = "Log-logistic form", logistic = "Logistic form"),
                      scenario = recode(scenario, F = "F: both free", B = "B: reversion (theta_0 = 0, lambda = 1)", E = "E: superiority (lambda = 0)"))
cols <- c("F: both free" = "#E08214", "B: reversion (theta_0 = 0, lambda = 1)" = "#2166AC", "E: superiority (lambda = 0)" = "#B2182B")
p <- ggplot() +
  geom_hline(yintercept = 0, colour = grey(0.6)) +
  geom_ribbon(data = filter(cur, scenario == "F: both free"), aes(k, ymin = lo, ymax = hi), fill = "#E08214", alpha = 0.15) +
  geom_line(data = cur, aes(k, med, colour = scenario), linewidth = 0.8) +
  geom_point(data = crossing(pts, form = c("Log-logistic form", "Logistic form")), aes(k, effect, size = n, shape = data),
             colour = grey(0.2), alpha = 0.7) +
  facet_wrap(~ form) +
  scale_colour_manual(values = cols, name = NULL) + scale_shape_manual(values = c(16, 1), name = NULL) +
  scale_size_area(max_size = 5, breaks = c(10, 100, 1000), name = "Smaller arm n") +
  scale_x_continuous(labels = function(x) 100 * x, name = "Site bioassay mortality (%)") +
  scale_y_continuous(name = "Dual-AI effect: logit mortality difference") + coord_cartesian(ylim = c(-1, 6)) +
  theme_classic(base_size = 11) + theme(legend.position = "bottom", legend.box = "vertical", legend.spacing.y = unit(0, "pt"), legend.margin = margin(0, 0, 0, 0), legend.title = element_text(size = 10))
ggsave(file.path(V, "effect_vs_bioassay_v2.png"), p, width = 10, height = 5.6, dpi = 220, bg = "white")
