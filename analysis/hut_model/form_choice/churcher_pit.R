# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# Calibration test of Churcher et al.'s (2024) saved log-logistic fit against pyrethroid-only hut arms, by bioassay
# mortality and especially near 0% (1 Dec 2026). Controls: their saved logistic fit (same model, logistic curve) and
# our model (joint_v4, working fit), on the same arms with the same test.
# Arms: unused pyrethroid-only arms of joint_v4 with a 24 h count and a bioassay of the net's own pyrethroid in the
# trial (pooled), as Churcher's rows pair each 24 h hut arm with its net's pyrethroid.
# Saved fits (Mosq-Net-Efficacy 'stan model outputs/'; Nash 2021 A1 Stan code), predictive at a new site: bioassay
# survival theta ~ U(0, 1) and a new bioassay site effect r_b ~ N(0, sigma_b), weighted by the trial's bioassay
# (binomial, importance resampling) and shared by the trial's arms; logit hut survival = logit(curve(theta)) + r_h
# (new site effect, N(0, sigma_h), shared by the trial's arms) + N(0, sigma) per arm; binomial 24 h survivors.
# Our model: predict.R's new population at a new site given its bioassays, at 24 h.
# Test: randomised PIT of 24 h mortality; KS distance per band of observed bioassay mortality; null from whole
# replicate datasets drawn from each model's predictive (within-trial correlation kept); Westfall-Young single-step
# min-p over the bands.
source("/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/joint_v4/predict.R")
set.seed(2026)
OUT <- "/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/form_choice"
SAVED <- "/home/nick/ir_cube_checks/2026-11-30_epi_impact/nash_replicate/Mosq-Net-Efficacy/stan model outputs"
B <- 2000
bands <- c("Bioassay mortality < 10%", "Bioassay mortality 10-20%", "Bioassay mortality 20-50%",
           "Bioassay mortality >= 50%")
x <- arms %>% mutate(row = row_number()) %>%
  filter(type == "pyrethroid", age_years == 0, !is.na(d24)) %>%
  inner_join(bio %>% group_by(population, pyrethroid = insecticide) %>% summarise(N_b = sum(N), D_b = sum(D), .groups = "drop"),
             by = c("population", "pyrethroid")) %>%
  mutate(k = D_b / N_b, s_obs = n - d24, in_churcher = str_detect(sources, "Churcher 51"),
         band = factor(bands[findInterval(k, c(0.1, 0.2, 0.5)) + 1], levels = bands))
# predictive 24 h survivors of the test arms under a saved Churcher fit
predict_saved <- function(file, curve) {
  f <- readRDS(file)
  e <- rstan::extract(f)
  i <- sample(length(e$sigma), n_draws)
  g <- function(v) as.vector(v)[i]
  X <- matrix(NA_integer_, n_draws, nrow(x))
  for (tr in unique(x$trial)) {
    rows <- which(x$trial == tr)
    for (py in unique(x$pyrethroid[rows])) {
      r <- rows[x$pyrethroid[rows] == py]
      th <- matrix(runif(n_draws * M), n_draws)
      rb <- matrix(rnorm(n_draws * M, 0, g(e$sigma_b)), n_draws)
      lw <- dbinom(x$N_b[r[1]] - x$D_b[r[1]], x$N_b[r[1]], plogis(qlogis(th) + rb), log = TRUE)
      pick <- apply(exp(lw - apply(lw, 1, max)), 1, function(w) sample.int(M, 1, prob = w))
      theta <- th[cbind(seq_len(n_draws), pick)]
      rh <- rnorm(n_draws, 0, g(e$sigma_h))
      for (a in r) {
        X[, a] <- rbinom(n_draws, x$n[a], plogis(qlogis(curve(theta, e, i)) + rh + rnorm(n_draws, 0, g(e$sigma))))
      }
    }
  }
  X
}
log_logistic <- function(theta, e, i) 1 - 1 / (1 + ((1 - theta) / e$b[i])^(-e$a[i]))
logistic <- function(theta, e, i) 1 / (1 + exp(-(theta - e$c[i]) * e$a[i]))
pit_of <- function(X, v, skip = NULL) {
  vapply(seq_along(v), function(a) {
    xs <- X[, a]; if (!is.null(skip)) xs <- xs[-skip]
    (sum(xs > v[a]) + runif(1) * sum(xs == v[a])) / length(xs)
  }, 0)
}
ks_bands <- function(pit) vapply(bands, function(k) suppressWarnings(ks.test(pit[x$band == k], "punif")$statistic), 0)
test <- function(X, label) {
  pit <- pit_of(X, x$s_obs)
  ks_obs <- ks_bands(pit)
  ks_rep <- t(vapply(sample(n_draws, B, replace = TRUE), function(s) ks_bands(pit_of(X, X[s, ], skip = s)), ks_obs))
  p_obs <- colMeans(sweep(ks_rep, 2, ks_obs, ">="))
  p_rep <- apply(ks_rep, 2, function(v) vapply(v, function(q) mean(v >= q), 0))
  min_p <- apply(p_rep, 1, min)
  list(pits = tibble(model = label, arm_id = x$arm_id, band = x$band, in_churcher = x$in_churcher, k = x$k, pit = pit),
       tests = tibble(model = label, band = factor(bands, levels = bands), arms = as.vector(table(x$band)),
                      mean_pit = as.vector(tapply(pit, x$band, mean)), ks = ks_obs, p_dependence = p_obs,
                      p_familywise = vapply(p_obs, function(q) mean(min_p <= q), 0)))
}
ours <- readRDS(file.path(V4, "fits", "pbo_free_dual_free_psi0_free.rds"))$draws
res <- list(test(predict_saved(file.path(SAVED, "log_logistic_fit.RDS"), log_logistic), "Churcher log-logistic"),
            test(predict_saved(file.path(SAVED, "logistic_fit.rds"), logistic), "Churcher logistic"),
            test(predict_arms(ours, at24 = TRUE)[, x$row], "Our model"))
tests <- map_dfr(res, "tests"); pits <- map_dfr(res, "pits")
options(width = 200)
print(tests %>% mutate(across(where(is.double), ~ round(.x, 3))), n = 20)
write_csv(tests, file.path(OUT, "churcher_pit_tests.csv")); write_csv(pits, file.path(OUT, "churcher_pit.csv"))
pits <- pits %>% mutate(model = factor(model, levels = c("Churcher log-logistic", "Churcher logistic", "Our model")),
                        source = if_else(in_churcher, "In Churcher's fit", "Newer arms"))
n_per <- pits %>% count(model, band)
fig <- ggplot(pits, aes(pit, fill = source)) +
  geom_histogram(breaks = seq(0, 1, by = 0.1), colour = "white", linewidth = 0.3) +
  geom_hline(data = n_per, aes(yintercept = n / 10), linetype = "22", colour = grey(0.3)) +
  facet_grid(model ~ band) +
  scale_fill_manual(values = c("In Churcher's fit" = "#9ECAE1", "Newer arms" = "#08519C"), name = NULL) +
  scale_x_continuous(breaks = c(0, 0.5, 1), name = "PIT of 24 h hut mortality") + ylab("Pyrethroid-only arms") +
  theme_classic(base_size = 11) +
  theme(strip.background = element_blank(), strip.text = element_text(face = "bold", size = 10.5), legend.position = "bottom")
ggsave(file.path(OUT, "churcher_pit.png"), fig, width = 9.5, height = 6.5, dpi = 220, bg = "white")
