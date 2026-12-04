# The dual-AI scenarios side by side, for the supplement and talks (2 Dec 2026): fits WITHOUT the PBO arms (the clean
# dual-AI vs pyrethroid-only comparison) of reversion only, advantage only, and reversion and advantage (free), with
# Churcher et al.'s (2024) chain at their posterior medians dashed in every panel: their curves are the nets' own
# killing (churcher_scenario.R), so the line adds our typical-trial background mortality (posterior mean background
# survival of the free fit) to put it on the data's scale. Rows: the relative killing effect (dual-AI / pyrethroid-only 72 h hut mortality) against
# bioassay mortality; dual-AI against pyrethroid-only hut mortality (paired, as Churcher et al.'s logistic model);
# dual-AI hut mortality; pyrethroid-only hut mortality, against bioassay mortality. Model: posterior mean (line) and
# pointwise 95% interval (ribbon), unused nets at a typical trial, background included. Row 2's curves: each draw's
# dual-AI mortality interpolated at fixed pyrethroid-only mortality, over the draws covering it, shown where at least
# half the draws do. Data (points, size by mosquitoes): unused (age 0) arms with 72 h mortality; bioassay mortality
# the population's pooled tests of the net's pyrethroid (else of all its pyrethroids); pairs = a trial's dual-AI arm
# with its pyrethroid-only arms of the same pyrethroid (else all), pooled. Column weights: stepping-stone posterior
# probabilities of the first three scenarios with equal prior odds (ml/evidence.csv, without PBO arms, theta_D prior
# scale 1.5; Churcher's chain is the third scenario, about 0.01%). Writes figures/scenario_panels.png.
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
source(file.path(HUT, "joint_v4/common.R"))
suppressMessages(library(patchwork))
ch <- read_csv(file.path(V4, "churcher_scenario.csv"), show_col_types = FALSE)
models <- c(churcher = "Churcher et al.", `reversion-only` = "Reversion only", `superiority-only` = "Advantage only",
            free = "Reversion and advantage")
ev <- read_csv(file.path(V4, "ml", "evidence.csv"), show_col_types = FALSE) %>%
  filter(data == "Without PBO arms", theta_scale == 1.5, dual %in% names(models)[1:3], is.na(comparison))
w <- with(ev, setNames(exp(log_ml_mean - max(log_ml_mean)) / sum(exp(log_ml_mean - max(log_ml_mean))), dual))
pct <- function(p) if (p < 0.001) sprintf("%.2f%%", 100 * p) else sprintf("%.0f%%", 100 * p)
print(w)
# the columns: the three fitted scenarios (Churcher's chain is the dashed line)
models <- models[-1]
labels <- setNames(c(sprintf("%s (%s)", models[1:2], sapply(w[names(models)[1:2]], pct)), models[[3]]), names(models))

# model curves, 2000 draws a model
k_grid <- seq(0.005, 1, by = 0.005)
u_grid <- seq(0.005, 1, by = 0.005)
curves <- map_dfr(names(models), function(dual) {
  d <- readRDS(file.path(V4, "fits", paste0("pbo_free_dual_", dual, "_psi0_free_drop_pbo1.rds")))$draws
  d <- map(d, ~ if (length(dim(.x)) == 1) as.vector(.x) else .x)   # rstan 1-d arrays to vectors
  i <- round(seq(1, length(d$alpha), length.out = 2000))
  bg <- (1 + d$delta0[i]) * exp(d$alpha[i])
  gam <- if (is.null(d[["gamma"]])) rep(1, length(i)) else as.vector(d$gamma)[i]
  g <- outer(gam, k_grid, function(gm, k) k^gm)
  hp <- d$psi0[i] + d$psi1[i] * g
  hd <- if (dual == "churcher") ch$a_C + (ch$b_C - 1) * hp else d$theta[i, 2] + d$lambda[i, 2] * d$psi1[i] * (1 - g)
  mp <- 1 - exp(-bg - hp); md <- 1 - exp(-bg - hp - hd)
  summ <- function(m, row) tibble(row = row, x = k_grid, mean = colMeans(m), lo = apply(m, 2, quantile, 0.025),
                                  hi = apply(m, 2, quantile, 0.975))
  # dual-AI at fixed pyrethroid-only mortality, each draw over its own range
  md_u <- t(sapply(seq_along(i), function(j) approx(mp[j, ], md[j, ], xout = u_grid)$y))
  cover <- colMeans(!is.na(md_u)) >= 0.5
  paired <- tibble(row = "paired", x = u_grid, mean = colMeans(md_u, na.rm = TRUE),
                   lo = apply(md_u, 2, quantile, 0.025, na.rm = TRUE),
                   hi = apply(md_u, 2, quantile, 0.975, na.rm = TRUE))[cover, ]
  bind_rows(summ(md / mp, "ratio"), paired, summ(md, "dual"), summ(mp, "pyr")) %>% mutate(model = dual)
})

# Churcher et al.'s chain at their medians, with our background (the free fit's posterior mean background survival)
free_draws <- readRDS(file.path(V4, "fits", "pbo_free_dual_free_psi0_free_drop_pbo1.rds"))$draws
s_bg <- mean(exp(-(1 + as.vector(free_draws$delta0)) * exp(as.vector(free_draws$alpha))))
m_P <- 1 - s_bg * (1 - 1 / (1 + (k_grid / ch$churcher_b)^(-ch$churcher_a)))
m_D <- 1 - s_bg * (1 - plogis(ch$alpha_1 + ch$alpha_2 * (1 / (1 + (k_grid / ch$churcher_b)^(-ch$churcher_a)))))
churcher <- bind_rows(tibble(row = "ratio", x = k_grid, y = m_D / m_P), tibble(row = "paired", x = m_P, y = m_D),
                      tibble(row = "dual", x = k_grid, y = m_D), tibble(row = "pyr", x = k_grid, y = m_P)) %>%
  crossing(model = names(models))

# data
arms <- read_csv(file.path(DATA, "arms.csv"), show_col_types = FALSE)
trials <- read_csv(file.path(DATA, "trials.csv"), show_col_types = FALSE)
bio <- read_csv(file.path(DATA, "bioassays.csv"), show_col_types = FALSE) %>%
  mutate(population = trials$population[match(trial, trials$trial)])
k_same <- bio %>% group_by(population, insecticide) %>% summarise(k = sum(D) / sum(N), .groups = "drop")
k_any <- bio %>% group_by(population) %>% summarise(k_any = sum(D) / sum(N), .groups = "drop")
new <- arms %>% filter(age_years == 0, !is.na(d72), type %in% c("pyrethroid", "dual")) %>%
  mutate(population = trials$population[match(trial, trials$trial)], m = d72 / n) %>%
  left_join(k_same, by = c("population", "pyrethroid" = "insecticide")) %>%
  left_join(k_any, by = "population") %>% mutate(k = coalesce(k, k_any))
pairs <- new %>% filter(type == "dual") %>%
  select(trial, k, pyrethroid, n_d = n, d_d = d72) %>%
  inner_join(new %>% filter(type == "pyrethroid") %>% select(trial, pyr = pyrethroid, n_p = n, d_p = d72),
             by = "trial", relationship = "many-to-many") %>%
  group_by(trial, k, pyrethroid, n_d, d_d) %>%
  filter(if (any(pyr == pyrethroid)) pyr == pyrethroid else TRUE) %>%
  summarise(n_p = sum(n_p), d_p = sum(d_p), .groups = "drop") %>%
  mutate(m_d = d_d / n_d, m_p = d_p / n_p, n = n_d + n_p)
cat(nrow(pairs), "pairs;", sum(!is.na(pairs$k)), "with bioassays;", sum(new$type == "dual"), "dual-AI arms;",
    sum(new$type == "pyrethroid"), "pyrethroid-only arms\n")
points <- bind_rows(
  pairs %>% filter(!is.na(k)) %>% transmute(row = "ratio", x = k, y = m_d / m_p, n),
  pairs %>% transmute(row = "paired", x = m_p, y = m_d, n),
  new %>% filter(type == "dual", !is.na(k)) %>% transmute(row = "dual", x = k, y = m, n),
  new %>% filter(type == "pyrethroid", !is.na(k)) %>% transmute(row = "pyr", x = k, y = m, n))
points <- crossing(points, model = names(models))
print(summary(points$y[points$row == "ratio"]))

green_pale <- "#B7CDB0"; green_line <- "#3D5A3A"
panel_row <- function(r, ylab, xlab, ylim, ref = NULL, top = FALSE) {
  cv <- filter(curves, row == r) %>% mutate(model = factor(labels[model], levels = labels))
  pt <- filter(points, row == r) %>% mutate(model = factor(labels[model], levels = labels))
  chl <- filter(churcher, row == r) %>% mutate(model = factor(labels[model], levels = labels))
  p <- ggplot(cv, aes(x)) +
    geom_point(data = pt, aes(x, y, size = n), colour = green_pale, alpha = 0.7, stroke = 0) +
    ref +
    geom_ribbon(aes(ymin = lo, ymax = hi), fill = green_pale, alpha = 0.6) +
    geom_line(data = chl, aes(x, y), linetype = "42", colour = grey(0.25), linewidth = 0.5) +
    geom_line(aes(y = mean), colour = green_line, linewidth = 0.7) +
    facet_wrap(~ model, nrow = 1) +
    # one size scale for all rows, so one legend
    scale_size_area(max_size = 4.5, name = "Mosquitoes", breaks = c(250, 1000, 4000),
                    limits = c(0, max(points$n))) +
    scale_x_continuous(labels = scales::percent, breaks = c(0, 0.5, 1)) +
    coord_cartesian(xlim = c(0, 1), ylim = ylim) +
    labs(x = xlab, y = ylab) + theme_classic(base_size = 10) +
    theme(strip.background = element_blank(), strip.text = element_text(face = "bold", size = 10),
          panel.spacing.x = unit(1, "lines"))
  if (!top) p <- p + theme(strip.text = element_blank())
  p
}
pct_y <- scale_y_continuous(labels = scales::percent)
fig <- panel_row("ratio", "Relative killing effect\n(dual-AI / pyrethroid-only)", "Bioassay mortality", c(0, 6),
                 geom_hline(yintercept = 1, linetype = "11", colour = grey(0.65)), top = TRUE) /
  (panel_row("paired", "Dual-AI hut mortality", "Pyrethroid-only hut mortality", c(0, 1),
             geom_abline(slope = 1, intercept = 0, linetype = "11", colour = grey(0.65))) + pct_y) /
  (panel_row("dual", "Dual-AI hut mortality", "Bioassay mortality", c(0, 1)) + pct_y) /
  (panel_row("pyr", "Pyrethroid-only hut mortality", "Bioassay mortality", c(0, 1)) + pct_y) +
  plot_layout(guides = "collect") & theme(legend.position = "bottom")
ggsave(file.path(V4, "figures", "scenario_panels.png"), fig, width = 8.6, height = 11.5, dpi = 220, bg = "white")
cat("background survival", round(s_bg, 3), "\n")
