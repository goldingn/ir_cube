# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# Deaths between 24 and 72 h (1 Dec 2026): do treated arms' late deaths scale with their 24 h insecticide kill, as the
# joint model assumes (late insecticide hazard = delta x 24 h insecticide hazard)? Arms with both timepoints, in trials
# whose untreated arms also have both. Descriptive: nothing here changes the joint model.
# Late hazard of an arm: -log of the share of its 24 h survivors alive at 72 h. Excess (24 h or late) hazard of a
# treated arm: its hazard minus that of its trial's untreated arms (pooled).
# Small additive-hazard fits of the late deaths (beta-binomial, rho_h fixed at the joint model's 0.025): late hazard =
# b_j (trial, every arm) + for treated arms eta_t + delta_t x excess 24 h hazard, with eta, delta common or by net type.
suppressMessages({library(tidyverse); library(patchwork)})
V4 <- "/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/joint_v4"
OUT <- file.path(V4, "delayed")
arms <- read_csv(file.path(V4, "arms.csv"), show_col_types = FALSE) %>%
  filter(!is.na(d24), !is.na(d72)) %>%
  mutate(H24 = -log1p(-d24 / n), Hlate = log(n - d24) - log(n - d72))
ref <- arms %>% filter(type == "untreated") %>% group_by(trial) %>%
  summarise(H24_u = -log1p(-sum(d24) / sum(n)), Hlate_u = log(sum(n - d24)) - log(sum(n - d72)), .groups = "drop")
x <- arms %>% filter(trial %in% ref$trial) %>% left_join(ref, by = "trial") %>%
  mutate(excess24 = H24 - H24_u, excess_late = Hlate - Hlate_u,
         net = factor(c(untreated = "Untreated", pyrethroid = "Pyrethroid-only", pbo = "PBO", dual = "Dual-AI")[type],
                      levels = c("Untreated", "Pyrethroid-only", "PBO", "Dual-AI")),
         aged = age_years > 0)
cat("trials:", n_distinct(x$trial), " treated arms:", sum(x$type != "untreated"), " untreated arms:",
    sum(x$type == "untreated"), "\n")
cat("treated arms with more late deaths (hazard) than their trial's untreated arms:",
    sum(x$excess_late > 0 & x$type != "untreated"), "of", sum(x$type != "untreated"), "\n")
# small fits
rho <- 0.025
lbb <- function(y, n, p) {
  phi <- (1 - rho) / rho
  lchoose(n, y) + lbeta(y + p * phi, n - y + (1 - p) * phi) - lbeta(p * phi, (1 - p) * phi)
}
x <- x %>% mutate(j = match(trial, unique(trial)), t = match(type, c("pyrethroid", "pbo", "dual")),
                  treated = type != "untreated", e24 = pmax(excess24, 0), y = d72 - d24, m = n - d24)
J <- max(x$j)
fit_late <- function(eta_by, delta_by) {
  n_eta <- c(none = 0, common = 1, type = 3)[eta_by]; n_delta <- c(none = 0, common = 1, type = 3)[delta_by]
  idx <- function(by) if (by == "type") x$t else rep(1, nrow(x))
  nll <- function(par) {
    b <- exp(par[1:J])
    eta <- if (n_eta > 0) exp(par[J + seq_len(n_eta)])[idx(eta_by)] else 0
    delta <- if (n_delta > 0) exp(par[J + n_eta + seq_len(n_delta)])[idx(delta_by)] else 0
    H <- b[x$j] + ifelse(x$treated, eta + delta * x$e24, 0)
    -sum(lbb(x$y, x$m, 1 - exp(-H)))
  }
  init <- c(rep(log(0.03), J), rep(log(0.05), n_eta), rep(log(0.2), n_delta))
  o <- optim(init, nll, method = "BFGS", control = list(maxit = 2000))
  est <- exp(o$par[-(1:J)])
  names(est) <- c(if (n_eta == 1) "eta" else if (n_eta == 3) paste0("eta_", c("P", "B", "D")),
                  if (n_delta == 1) "delta" else if (n_delta == 3) paste0("delta_", c("P", "B", "D")))
  tibble(model = paste0("eta ", eta_by, ", delta ", delta_by), k = length(o$par), loglik = -o$value,
         aic = 2 * o$value + 2 * length(o$par), estimates = paste(names(est), signif(est, 2), sep = " ", collapse = "; "))
}
fits <- bind_rows(fit_late("none", "common"), fit_late("common", "none"), fit_late("common", "common"),
                  fit_late("none", "type"), fit_late("type", "none"), fit_late("common", "type"),
                  fit_late("type", "type")) %>%
  mutate(d_aic = aic - min(aic)) %>% arrange(d_aic)
options(width = 200)
print(fits %>% mutate(across(c(loglik, aic, d_aic), ~ round(.x, 1))))
write_csv(fits, file.path(OUT, "late_fits.csv"))
# by-trial view
tab <- x %>% filter(type != "untreated") %>% group_by(trial) %>%
  summarise(arms = n(), late_u = round(first(1 - exp(-Hlate_u)), 3), late_treated = round(median(1 - exp(-Hlate)), 3),
            excess24 = round(median(excess24), 2), excess_late = round(median(excess_late), 3), .groups = "drop")
print(tab)
# figure
cols <- c(Untreated = grey(0.6), `Pyrethroid-only` = "#6BAED6", PBO = "#08519C", `Dual-AI` = "#E6550D")
order <- x %>% filter(type == "untreated") %>% group_by(trial) %>% summarise(u = first(Hlate_u)) %>% arrange(u) %>% pull(trial)
p1 <- ggplot(x, aes(1 - exp(-Hlate), factor(trial, levels = order), colour = net, shape = aged)) +
  geom_point(aes(size = n - d24), alpha = 0.8) +
  scale_x_sqrt(labels = scales::percent, breaks = c(0, 0.01, 0.05, 0.1, 0.2, 0.4)) +
  scale_colour_manual(values = cols, name = NULL) +
  scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 1), labels = c("Unused", "Field-aged"), name = NULL) +
  scale_size_area(max_size = 4, guide = "none") +
  labs(x = "Died 24-72 h, share of 24 h survivors", y = NULL) +
  theme_classic(base_size = 11)
delta_fit <- as.numeric(str_extract(fits$estimates[fits$model == "eta none, delta common"], "[0-9.e-]+$"))
p2 <- ggplot(filter(x, type != "untreated"), aes(excess24, excess_late, colour = net, shape = aged)) +
  geom_hline(yintercept = 0, colour = grey(0.8)) + geom_vline(xintercept = 0, colour = grey(0.8)) +
  geom_abline(slope = 0.124, linetype = "22", colour = grey(0.3)) +
  geom_point(aes(size = n - d24), alpha = 0.8) +
  scale_colour_manual(values = cols, guide = "none") +
  scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 1), guide = "none") +
  scale_size_area(max_size = 4, guide = "none") +
  labs(x = "Excess 24 h hazard over untreated", y = "Excess 24-72 h hazard over untreated") +
  theme_classic(base_size = 11)
ggsave(file.path(OUT, "late_deaths.png"), p1 + p2 + plot_layout(widths = c(1, 1.1), guides = "collect") &
         theme(legend.position = "bottom"), width = 11, height = 5, dpi = 220, bg = "white")
