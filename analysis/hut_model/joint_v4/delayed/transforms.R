# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# Can a simple transform of the 24 h hazard explain the deaths between 24 and 72 h? (1 Dec 2026; descriptive)
# Arms with both timepoints. Late hazard of an arm: -log of the share of its 24 h survivors alive at 72 h; excess
# (24 h, late or 72 h) hazard of a treated arm: its hazard minus its trial's untreated arms' (pooled).
# A: late deaths against 24 h mortality, treated vs untreated arms (any single transform of the 24 h hazard predicts
#    one curve for both). B: within trials, excess late against excess 24 h hazard, with transforms of the 24 h
#    insecticide hazard fitted to the late deaths: proportional (the current model), power, saturating, a
#    constant for reference, and the pulse-exposure model (a pulse H kills 1 - exp(-H) by 72 h, the share
#    H / (H + kappa) of these by 24 h; the excess 24 h hazard is -log(1 - pi F), the excess late hazard the rest of H),
#    with kappa from this fit (solid) and from the joint model (dashed, where fitted). Points: arms (size: 24 h survivors); black: pooled bins (B: equal-count bins of the
#    excess 24 h hazard) with 95% intervals from resampling arms.
# Fits: beta-binomial late deaths (rho_h 0.025, the joint model's), late hazard = b_j (trial) + g(excess 24 h hazard)
# for treated arms.
suppressMessages({library(tidyverse); library(patchwork)})
V4 <- "/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/joint_v4"
OUT <- file.path(V4, "delayed")
set.seed(2026)
arms <- read_csv(file.path(V4, "arms.csv"), show_col_types = FALSE) %>%
  filter(!is.na(d24), !is.na(d72)) %>%
  mutate(treated = type != "untreated", s24 = n - d24, H24 = -log1p(-d24 / n),
         Hlate = log(n - d24) - log(n - d72), m24 = d24 / n, late = (d72 - d24) / s24)
ref <- arms %>% filter(!treated) %>% group_by(trial) %>%
  summarise(H24_u = -log1p(-sum(d24) / sum(n)), Hlate_u = log(sum(n - d24)) - log(sum(n - d72)), .groups = "drop")
x <- arms %>% filter(treated, trial %in% ref$trial) %>% left_join(ref, by = "trial") %>%
  mutate(e24 = H24 - H24_u, elate = Hlate - Hlate_u, e72 = e24 + elate)
# ---- fits of g(excess 24 h hazard)
rho <- 0.025
lbb <- function(y, n, p) {
  phi <- (1 - rho) / rho
  lchoose(n, y) + lbeta(y + p * phi, n - y + (1 - p) * phi) - lbeta(p * phi, (1 - p) * phi)
}
dat <- arms %>% filter(trial %in% ref$trial) %>% left_join(ref, by = "trial") %>%
  mutate(j = match(trial, unique(trial)), e = pmax(H24 - H24_u, 0), y = d72 - d24)
J <- max(dat$j)
h24 <- function(H, kappa) -log1p(-H / (H + kappa) * -expm1(-H))
H_of <- function(e, kappa) vapply(e, function(v) if (v <= 0) 0 else
  uniroot(function(H) h24(H, kappa) - v, c(0, 10), extendInt = "upX", tol = 1e-10)$root, 0)
families <- list(
  proportional = list(g = function(e, p) p[1] * e, init = log(0.2)),
  power = list(g = function(e, p) p[1] * e^p[2], init = log(c(0.1, 0.5))),
  saturating = list(g = function(e, p) p[1] * (1 - exp(-e / p[2])), init = log(c(0.05, 0.05))),
  constant = list(g = function(e, p) rep(p[1], length(e)), init = log(0.04)),
  pulse = list(g = function(e, p) H_of(e, p[1]) - e, init = log(0.05)))
fit_g <- function(f, d = dat) {
  nll <- function(par) {
    H <- exp(par[d$j]) + ifelse(d$treated, f$g(d$e, exp(par[-(1:J)])), 0)
    -sum(lbb(d$y, d$s24, 1 - exp(-H)))
  }
  o <- optim(c(rep(log(0.03), J), f$init), nll, method = "BFGS", control = list(maxit = 5000))
  list(p = exp(o$par[-(1:J)]), loglik = -o$value, k = length(o$par))
}
fits <- map(families, fit_g)
big <- dat %>% filter(s24 >= 100) %>% mutate(j = match(trial, unique(trial)))
J_all <- J; J <- max(big$j)
fits_big <- map(families, fit_g, d = big)
J <- J_all
summ <- imap_dfr(fits, ~ tibble(family = .y, params = paste(signif(.x$p, 2), collapse = ", "),
                                aic = -2 * .x$loglik + 2 * .x$k)) %>%
  mutate(d_aic = round(aic - min(aic), 1),
         d_aic_big = round({a <- map_dbl(fits_big, ~ -2 * .x$loglik + 2 * .x$k); a - min(a)}, 1))
print(summ)
write_csv(summ, file.path(OUT, "transform_fits.csv"))
# ---- pooled bins with resampled-arm intervals
boot_bins <- function(d, bin, stat, B = 2000) {
  d %>% group_by(bin = {{ bin }}) %>% group_modify(function(g, k) {
    est <- stat(g)
    bs <- replicate(B, stat(g[sample.int(nrow(g), replace = TRUE), ]))
    tibble(arms = nrow(g), x = est[1], y = est[2], lo = quantile(bs[2, ], 0.025), hi = quantile(bs[2, ], 0.975))
  }) %>% ungroup()
}
cuts_a <- c(0, 0.05, 0.1, 0.2, 0.4, 1)
a_bins <- boot_bins(arms %>% mutate(grp = if_else(treated, "Treated", "Untreated"),
                                    b = paste(grp, cut(m24, cuts_a, include.lowest = TRUE))),
                    b, function(g) c(sum(g$d24) / sum(g$n), 1 - sum(g$n - g$d72) / sum(g$s24))) %>%
  mutate(grp = str_extract(bin, "^\\w+")) %>% filter(arms >= 3)
q5 <- function(v) cut(v, unique(quantile(v, 0:5 / 5)), include.lowest = TRUE)
b_bins <- boot_bins(x %>% mutate(b = q5(e24)), b,
                    function(g) c(weighted.mean(g$e24, g$s24), weighted.mean(g$elate, g$s24)))
print(b_bins)
# ---- figure
fam_cols <- c(proportional = "#08519C", power = "#6BAED6", saturating = "#E6550D", constant = grey(0.45),
              pulse = "#238B45")
joint_fit <- "/tmp/claude-1000/-home-nick-Dropbox-github-ir-cube/3758563e-5d26-42fd-a78a-181608595268/scratchpad/late/impulse_prop.rds"
kappa_joint <- if (file.exists(joint_fit)) median(readRDS(joint_fit)$draws$kappa) else NA
cat("kappa: this fit", signif(fits$pulse$p, 2), " joint model", signif(kappa_joint, 2), "\n")
grid <- tibble(e = seq(0, 1, by = 0.005))
curves <- imap_dfr(families, ~ tibble(family = .y, e = grid$e, g = .x$g(grid$e, fits[[.y]]$p))) %>%
  mutate(family = factor(family, levels = names(families)))
pa <- ggplot(arms, aes(m24, late)) +
  geom_point(aes(colour = if_else(treated, "Treated", "Untreated"), size = s24), alpha = 0.35) +
  geom_pointrange(data = a_bins, aes(x, y, ymin = lo, ymax = hi, colour = grp), size = 0.4, linewidth = 0.7) +
  scale_colour_manual(values = c(Treated = "#08519C", Untreated = grey(0.55)), name = NULL) +
  scale_x_sqrt(labels = scales::percent, breaks = c(0, 0.05, 0.1, 0.2, 0.4, 0.6)) +
  scale_y_sqrt(labels = scales::percent, breaks = c(0, 0.01, 0.05, 0.1, 0.2, 0.4)) +
  scale_size_area(max_size = 3, guide = "none") +
  labs(x = "Mortality by 24 h", y = "Died 24-72 h, share of survivors", title = "All arms") +
  theme_classic(base_size = 11) + theme(legend.position = c(0.25, 0.9), plot.title = element_text(size = 11, face = "bold"))
pb <- ggplot(x, aes(e24, elate)) +
  geom_hline(yintercept = 0, colour = grey(0.85)) +
  geom_point(aes(size = s24), colour = grey(0.6), alpha = 0.4) +
  geom_line(data = curves, aes(e, g, colour = family), linewidth = 0.8) +
  {if (!is.na(kappa_joint)) geom_line(data = tibble(e = grid$e, g = H_of(grid$e, kappa_joint) - grid$e), aes(e, g),
                                     colour = fam_cols[["pulse"]], linetype = "22", linewidth = 0.8)} +
  geom_pointrange(data = b_bins, aes(x, y, ymin = lo, ymax = hi), size = 0.35, linewidth = 0.7) +
  scale_colour_manual(values = fam_cols, name = NULL) +
  scale_size_area(max_size = 3, guide = "none") +
  coord_cartesian(xlim = c(-0.05, 1), ylim = c(-0.05, 0.3)) +
  labs(x = "Excess 24 h hazard", y = "Excess 24-72 h hazard", title = "Within trials") +
  theme_classic(base_size = 11) + theme(legend.position = c(0.75, 0.85), plot.title = element_text(size = 11, face = "bold"))
ggsave(file.path(OUT, "late_transforms.png"), pa + pb, width = 10, height = 4.8, dpi = 220, bg = "white")
