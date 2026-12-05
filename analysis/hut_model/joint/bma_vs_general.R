# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# Does the general logistic model (F) stand in for a model average of the
# logistic scenarios? Draws of pyrethroid-only and dual-AI hut mortality at
# a typical site (no site effect) against bioassay mortality k, from each
# scenario's posterior (fit_logistic_*.rds), and the model average weighted by
# the conditional marginal likelihoods p(y2 | y1, Nash) at the base priors
# (ml/bayes_factors_vs_churcher.csv), equal prior odds; over B-E, and B-F
suppressMessages({library(rstan); library(tidyverse)})
J <- "/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/joint"
bf <- read_csv(file.path(J, "ml/bayes_factors_vs_churcher.csv"), show_col_types = FALSE) %>%
  filter(form == "logistic", prior == "base")
k_grid <- c(0.005, seq(0.01, 1, by = 0.01))
curves <- function(sc, n = 4000) {
  s <- lapply(rstan::extract(readRDS(file.path(J, paste0("fit_logistic_", sc, ".rds"))))[c("a", "b", "theta_0", "lambda")], as.vector)
  set.seed(match(sc, LETTERS)); i <- sample(length(s$a), n, replace = TRUE)
  map_dfr(seq_len(n), function(d) {
    l1 <- s$b[i[d]] * (s$a[i[d]] - k_grid); l0 <- s$b[i[d]] * (s$a[i[d]] - 1)
    tibble(scenario = sc, draw = d, k = k_grid, m_pyr = 1 - plogis(l1),
           m_dual = 1 - plogis(l1 - (s$theta_0[i[d]] + s$lambda[i[d]] * (l1 - l0))))
  })
}
all <- map_dfr(c("B", "C", "D", "E", "F"), curves, n = 1000)
weights <- function(set) {
  w <- bf %>% filter(scenario %in% set) %>% mutate(w = exp(log_bf - max(log_bf)), w = w / sum(w))
  setNames(w$w, w$scenario)
}
w_be <- weights(c("B", "C", "D", "E")); w_bf <- weights(c("B", "C", "D", "E", "F"))
cat("model-average weights, B-E:", round(w_be, 3), "\n  B-F:", round(w_bf, 3), "\n")
# a model average: n whole curves, each from a scenario picked with its
# weight and a draw picked from that scenario (duplicates kept as separate
# curves, so the weights hold)
mix <- function(w, label, n = 4000) {
  set.seed(42)
  picks <- tibble(draw_new = seq_len(n),
                  scenario = sample(names(w), n, replace = TRUE, prob = w),
                  draw = sample(1000, n, replace = TRUE))
  picks %>%
    inner_join(all, by = c("scenario", "draw"), relationship = "many-to-many") %>%
    transmute(source = scenario, scenario = label, draw = draw_new, k, m_pyr, m_dual)
}
bma <- mix(w_be, "Model average (B-E)")
bma_all <- mix(w_bf, "Model average (B-F)")
f_only <- all %>% filter(scenario == "F") %>% mutate(scenario = "General (F)")
# the model-average draws for the simulation pipeline
bma_out <- bma %>% select(draw, k, m_pyr, m_dual)
stopifnot(n_distinct(bma_out$draw) == 4000, nrow(bma_out) == 4000 * length(k_grid))
cat("model-average draws by scenario:\n"); print(table(distinct(bma, draw, source)$source))
write_csv(bma_out, file.path(J, "draws_bma_logistic.csv"))
summ <- bind_rows(f_only, bma, bma_all) %>%
  mutate(ratio = m_dual / m_pyr) %>%
  group_by(scenario, k) %>%
  summarise(across(c(m_dual, ratio), list(med = median, lo = ~ quantile(.x, 0.025), hi = ~ quantile(.x, 0.975))),
            .groups = "drop")
print(summ %>% filter(k %in% c(0.005, 0.2, 0.5, 1)) %>% mutate(across(where(is.double), ~ round(.x, 2))), width = 200)
cols <- c("General (F)" = "#1B7837", "Model average (B-E)" = "#762A83", "Model average (B-F)" = "#E08214")
p1 <- ggplot(summ, aes(k, fill = scenario, colour = scenario)) +
  geom_ribbon(aes(ymin = m_dual_lo, ymax = m_dual_hi), alpha = 0.2, colour = NA) +
  geom_line(aes(y = m_dual_med), linewidth = 0.8) +
  scale_x_continuous(labels = function(v) 100 * v, name = "Bioassay mortality (%)") +
  scale_y_continuous(labels = function(v) 100 * v, limits = c(0, 1), name = "Dual-AI hut mortality (%)")
p2 <- ggplot(summ, aes(k, fill = scenario, colour = scenario)) +
  geom_hline(yintercept = 1, colour = grey(0.3)) +
  geom_ribbon(aes(ymin = ratio_lo, ymax = ratio_hi), alpha = 0.2, colour = NA) +
  geom_line(aes(y = ratio_med), linewidth = 0.8) +
  scale_x_continuous(labels = function(v) 100 * v, name = "Bioassay mortality (%)") +
  scale_y_log10(breaks = c(1, 1.5, 2, 3, 5), name = "Dual-AI / pyrethroid-only\nhut mortality")
suppressMessages(library(patchwork))
fig <- (p1 | p2) + plot_layout(guides = "collect") &
  scale_colour_manual(values = cols, name = NULL) & scale_fill_manual(values = cols, name = NULL) &
  theme_classic(base_size = 11) & theme(legend.position = "bottom")
ggsave(file.path(J, "bma_vs_general_logistic.png"), fig, width = 10, height = 4.6, dpi = 250, bg = "white")
