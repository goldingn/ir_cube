# share_v1: arm-level mid-p quantile residuals of the 24 h and 72 h death counts by hut design, for conditional-share
# fits. Predictions at the typical trial: site, trial, background, exposure, dual-AI arm and share trial effects all 0,
# each arm at its own fitted k (posterior draws) and net age; 500 draws. Marginal counts: d24 ~ BB(n, f m72, rho_h),
# d72 ~ BB(n, m72, rho_h), m72 = 1 - exp(-(e^alpha + H)), f = plogis(beta_t + gamma_t age). Residual
# z = Phi^-1(mid-p), mid-p = (P(D < d) + P(D <= d)) / 2 averaged over draws (z capped at +-6); split as in
# share_resid/resid_m0.R into the trial mean (between) and the deviation from it (within), per time point.
#   Rscript resid_hut.R f3a_log f3a_pow [f3a_spl]
# Writes results/resid_hut_<fit>.csv, results/resid_hut_summary.csv, results/hut_design_counts.csv,
# figures/resid_hut_<fit>.png.
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
suppressMessages({library(tidyverse); library(patchwork)})
D <- HUT; SV <- file.path(D, "share_v1")
source(file.path(SV, "pyr_hazard.R"))
fits <- commandArgs(TRUE)
arms <- read_csv(file.path(D, "joint_v4/data_v6/arms.csv"), show_col_types = FALSE)
hd <- read_csv(file.path(SV_OUT, "results/hut_design_trials.csv"), show_col_types = FALSE)
sd <- readRDS(file.path(SV_OUT, "runpod/data/f3a_log.rds"))
tlab <- c("Untreated", "Pyrethroid-only", "PBO", "Dual-AI")
design_lv <- c("West African", "East African", "Ifakara", "Not known")
info <- arms %>% mutate(a = row_number(), type_lab = factor(tlab[sd$type_a + 1], tlab), age = sd$age_a,
                        east = sd$east_s[sd$site_t[sd$trial_a]] == 1,
                        hut = factor(coalesce(hd$hut_design[match(trial, hd$trial)], "Not known"), design_lv))
vec <- function(d) { for (v in names(d)) if (length(dim(d[[v]])) == 1) d[[v]] <- as.vector(d[[v]]); d }
# pyrethroid hazard of an unused net with k varying by draw (vector, one per draw)
pyr_vec <- function(d, k) {
  if (!is.null(d$c_spl)) return(exp(rowSums(d$c_spl * spline_basis(k, ncol(d$c_spl)))))
  if (!is.null(d$gamma_k)) return(d$eta0 + d$eta1 * k^d$gamma_k)
  exp(d$a_probit + d$b_probit * qnorm(k))
}
pbo_vec <- function(d, k) {
  if (!is.null(d$c_spl)) return(exp(d$c_spl[, ncol(d$c_spl)]) - pyr_vec(d, k))
  if (!is.null(d$gamma_k)) return(d$eta1 * (1 - k^d$gamma_k))
  d$eta1 * (1 - k)
}
pbb <- function(x, n, p, rho) {   # P(D <= x), D ~ BB(n, p, rho), per draw
  if (x < 0) return(rep(0, length(p)))
  phi <- (1 - rho) / rho; p <- pmin(pmax(p, 1e-9), 1 - 1e-9)
  sapply(seq_along(p), function(q) sum(exp(lchoose(n, 0:x) + lbeta(0:x + p[q] * phi[q], n - 0:x + (1 - p[q]) * phi[q]) -
                                             lbeta(p[q] * phi[q], (1 - p[q]) * phi[q]))))
}
midz <- function(x, n, p, rho) pmax(pmin(qnorm(mean(0.5 * (pbb(x - 1, n, p, rho) + pbb(x, n, p, rho)))), 6), -6)
set.seed(11)
res <- map_dfr(fits, function(f) {
  d <- vec(readRDS(file.path(SV_OUT, "fits", paste0(f, ".rds")))$draws)
  i <- sample(length(d$alpha), 500); d <- map(d, ~ if (is.matrix(.x)) .x[i, , drop = FALSE] else .x[i])
  ell_D <- if (length(d$ell_D)) d$ell_D else 1
  map_dfr(seq_len(nrow(info)), function(a) {
    t <- sd$type_a[a]; A <- info$age[a]; H <- 0
    if (t > 0) {
      k <- d$k[, sd$lat_a[a]]; pyr <- pyr_vec(d, k) * 2^(-A / d$T_half[, 1])
      phi_a <- if (info$east[a] && length(d$phi_E)) d$phi_E else d$phi
      H <- switch(t, pyr, d$ell_B * pyr + phi_a * pbo_vec(d, k) * 2^(-A / d$T_half[, 2]),
                  ell_D * pyr + d$eta_chl * 2^(-A / d$T_half[, 3]))
    }
    m72 <- -expm1(-(exp(d$alpha) + H))
    fsh <- plogis(d$beta_f[, t + 1] + (if (t > 0 && A > 0) d$gamma_f[, t] * A else 0))
    n <- info$n[a]
    bind_rows(if (!is.na(info$d24[a])) tibble(time = "24 h", z = midz(info$d24[a], n, fsh * m72, d$rho_h)),
              if (!is.na(info$d72[a])) tibble(time = "72 h", z = midz(info$d72[a], n, m72, d$rho_h))) %>%
      mutate(a = a)
  }) %>% mutate(fit = f)
}) %>% left_join(info %>% select(a, arm_id, trial, type_lab, age, hut, n), by = "a") %>%
  group_by(fit, time, trial) %>% mutate(z_trial = mean(z), n_trial = n(), z_within = z - z_trial) %>% ungroup()
for (f in fits) write_csv(filter(res, fit == f) %>% mutate(across(where(is.double), ~ round(., 3))),
                          file.path(SV_OUT, "results", paste0("resid_hut_", f, ".csv")))
# summaries: arm mean residual by hut design (95% interval from the between-trial spread: trial means, t interval),
# within-trial mean square, between-trial (trial mean) mean and its interval
ci <- function(x) if (length(x) > 1) mean(x) + c(-1, 1) * qt(0.975, length(x) - 1) * sd(x) / sqrt(length(x)) else c(NA, NA)
summ <- res %>% group_by(fit, time, hut) %>%
  summarise(arms = n(), trials = n_distinct(trial), mean_z = mean(z),
            trial_mean = mean(z_trial[!duplicated(trial)]), lo = ci(z_trial[!duplicated(trial)])[1],
            hi = ci(z_trial[!duplicated(trial)])[2], ms_within = mean(z_within[n_trial > 1]^2), .groups = "drop") %>%
  mutate(across(where(is.double), ~ round(., 2)))
write_csv(summ, file.path(SV_OUT, "results", "resid_hut_summary.csv")); print(summ, n = 60, width = 200)
# figures: identical axes for every fit
cols <- c(`West African` = "#3182BD", `East African` = "#E6550D", Ifakara = "#31A354", `Not known` = grey(0.55))
yl <- range(c(res$z, res$z_within, -3, 3))
th <- theme_classic(base_size = 9) + theme(strip.background = element_blank(), strip.text = element_text(face = "bold"),
                                           legend.position = "bottom")
band <- list(geom_hline(yintercept = 0, colour = grey(0.6)), geom_hline(yintercept = c(-2, 2), colour = grey(0.85), linetype = "22"))
for (f in fits) {
  x <- filter(res, fit == f)
  p_w <- ggplot(filter(x, n_trial > 1), aes(hut, z_within, colour = hut)) + band +
    geom_jitter(aes(size = n), width = 0.2, height = 0, alpha = 0.6) + facet_grid(time ~ type_lab) +
    labs(x = NULL, y = "Residual, within trial", title = "Within trial") + coord_cartesian(ylim = yl)
  p_b <- ggplot(distinct(x, time, trial, .keep_all = TRUE), aes(hut, z_trial, colour = hut)) + band +
    geom_jitter(aes(size = n_trial), width = 0.2, height = 0, alpha = 0.6) + facet_grid(time ~ .) +
    labs(x = NULL, y = "Trial mean residual", title = "Between trials") + coord_cartesian(ylim = yl)
  g <- (p_w + p_b + plot_layout(widths = c(4, 1.2))) & scale_colour_manual(values = cols, guide = "none") &
    scale_size_area(max_size = 2.5, guide = "none") & th & theme(axis.text.x = element_text(angle = 35, hjust = 1))
  ggsave(file.path(SV_OUT, "figures", paste0("resid_hut_", f, ".png")), g, width = 11, height = 5.5, dpi = 200, bg = "white")
}
# counts of trials and arms by hut design x net type x k range (posterior mean k of the arm's population, first fit;
# untreated arms: k of their trial's pyrethroid-only population is not defined, so they count under "untreated")
d1 <- vec(readRDS(file.path(SV_OUT, "fits", paste0(fits[1], ".rds")))$draws)
kbar <- ifelse(sd$lat_a > 0, colMeans(d1$k)[pmax(sd$lat_a, 1)], NA)   # untreated arms: lat_a 0
cnt <- info %>% mutate(k = kbar,
                       k_range = cut(k, c(0, 0.25, 0.5, 0.75, 0.9, 1), include.lowest = TRUE)) %>%
  group_by(hut, type = type_lab, k_range) %>% summarise(arms = n(), trials = n_distinct(trial), .groups = "drop")
write_csv(cnt, file.path(SV_OUT, "results", "hut_design_counts.csv")); print(cnt, n = 80)
