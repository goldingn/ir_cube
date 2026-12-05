# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# Logistic-form scenario fits B-F (binomial likelihoods, as fitted) on Churcher et al.'s data (joint/) and
# with the newer trials (joint_v2/): theta_0 and lambda, and dual-AI hut mortality against bioassay mortality
# at a typical site (posterior median, 95% pointwise band)
suppressMessages({library(tidyverse)})
V <- "/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/joint_v2"
J <- "/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/joint"
k_grid <- c(0.005, seq(0.01, 1, by = 0.01))
logit_g <- function(k, a, b) b * (a - k)
draws_of <- function(run, sc) {
  s <- if (run == "new") readRDS(file.path(V, "fits", paste0("draws_logistic_", sc, "_base.rds")))[c("a", "b", "theta_0", "lambda")] else
    rstan::extract(readRDS(file.path(J, paste0("fit_logistic_", sc, ".rds"))), pars = c("a", "b", "theta_0", "lambda"))
  map(s, as.vector)
}
set.seed(1)
res <- crossing(run = c("earlier", "new"), scenario = c("B", "C", "D", "E", "F")) %>% pmap(function(run, scenario) {
  s <- draws_of(run, scenario)
  i <- sample(length(s$a), 2000)
  curves <- map_dfr(i, function(d) {
    l1 <- logit_g(k_grid, s$a[d], s$b[d]); l0 <- logit_g(1, s$a[d], s$b[d])
    tibble(k = k_grid, m_pyr = 1 - plogis(l1), m_dual = 1 - plogis(l1 - (s$theta_0[d] + s$lambda[d] * (l1 - l0))))
  })
  list(pars = tibble(run, scenario, par = c("theta_0", "lambda"),
                     med = c(median(s$theta_0), median(s$lambda)),
                     lo = c(quantile(s$theta_0, 0.025), quantile(s$lambda, 0.025)),
                     hi = c(quantile(s$theta_0, 0.975), quantile(s$lambda, 0.975))),
       curves = curves %>% group_by(k) %>% summarise(across(c(m_pyr, m_dual), list(med = median, lo = ~ quantile(.x, 0.025), hi = ~ quantile(.x, 0.975))), .groups = "drop") %>%
         mutate(run = run, scenario = scenario))
})
pars <- map_dfr(res, "pars"); curves <- map_dfr(res, "curves")
print(pars %>% mutate(across(where(is.double), ~ round(.x, 2))), n = Inf)
print(curves %>% filter(k %in% c(0.01, 0.5, 1)) %>% select(run, scenario, k, m_dual_med, m_dual_lo, m_dual_hi) %>%
        mutate(across(where(is.double), ~ round(.x, 2))) %>% arrange(run, k, scenario), n = Inf)
run_labels <- c(earlier = "Churcher et al.'s data", new = "With newer trials")
cols <- c(B = "#2166AC", C = "#67A9CF", D = "#B2182B", E = "#EF8A62", F = "#4D4D4D")
labels <- c(B = "B: full reversion", C = "C: partial reversion", D = "D: superior, fully reverting", E = "E: constant advantage",
            F = "F: general")
fig <- curves %>% mutate(run = factor(run_labels[run], levels = run_labels)) %>%
  ggplot(aes(k, colour = scenario, fill = scenario)) +
  geom_ribbon(aes(ymin = m_dual_lo, ymax = m_dual_hi), alpha = 0.08, colour = NA) +
  geom_line(aes(y = m_dual_med, linetype = scenario == "F"), linewidth = 0.8) +
  geom_line(data = curves %>% filter(scenario == "F") %>% mutate(run = factor(run_labels[run], levels = run_labels)),
            aes(k, m_pyr_med), colour = grey(0.55), linetype = "22", inherit.aes = FALSE) +
  facet_wrap(~ run) +
  scale_colour_manual(values = cols, labels = labels, name = NULL) + scale_fill_manual(values = cols, labels = labels, name = NULL) +
  scale_linetype_manual(values = c(`FALSE` = "solid", `TRUE` = "22"), guide = "none") +
  scale_x_continuous(labels = function(x) 100 * x, name = "Bioassay mortality (%)") +
  scale_y_continuous(labels = function(x) 100 * x, name = "Dual-AI hut mortality (%)", limits = c(0, 1)) +
  theme_classic(base_size = 11) +
  theme(legend.position = "bottom", strip.background = element_blank(), strip.text = element_text(face = "bold", size = 11)) +
  guides(colour = guide_legend(nrow = 2), fill = guide_legend(nrow = 2))
ggsave(file.path(V, "scenario_compare/scenario_curves_logistic.png"), fig, width = 10, height = 5, dpi = 220, bg = "white")
