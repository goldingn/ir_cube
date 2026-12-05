# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# Posterior predictive check of the pyrethroid-only hut data under each Nash form (general model F, as fitted:
# binomial likelihoods), for the new run (joint_v2 data and fits) and the earlier run (Churcher's 51 rows, joint/
# fits). For each observation with a bioassay, and each posterior draw: a new trial with that bioassay result, at
# a new site, with one hut site effect per site shared by its observations. The latent bioassay survival and
# bioassay site effect are drawn from their population and weighted by the observed bioassay (importance
# resampling with the model's binomial bioassay likelihood); then the hut residual and binomial hut counts of the
# observed size. Reports per-observation 95% predictive intervals and, draw by draw, summary statistics of the
# observations with bioassay mortality < 20% and >= 90%.
suppressMessages({library(tidyverse)})
V <- "/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/joint_v2"
J <- "/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/joint"
set.seed(2026)
n_draws <- 2000; M <- 400
pars <- c("a", "b", "sigma", "sigma_h", "sigma_b", "mu_v", "sigma_v", "delta")
logit_g <- function(k, a, b, form) if (form == "loglogistic") a * (log(b) - log(k)) else b * (a - k)

pyr <- read_csv(file.path(V, "data_pyr.csv"), show_col_types = FALSE) %>% filter(source != "source")
trials <- read_csv(file.path(V, "data_dual_trials.csv"), show_col_types = FALSE)
obs_all <- bind_rows(
  pyr %>% transmute(label = trial, site = site_label, N_b, X_b = N_b - D_b, N_h, X_h = N_h - D_h, dual_trial = FALSE,
                    data = if_else(source == "Churcher 51", "Churcher et al.", "Newer trials"), arm = "Pyrethroid-only trial (24 h)"),
  trials %>% mutate(N_b = if_else(link > 0, pyr$N_b[pmax(link, 1)], N_b), D_b = if_else(link > 0, pyr$D_b[pmax(link, 1)], D_b)) %>%
    filter(!is.na(N_b)) %>%
    transmute(label = trial_id, site = site_label, N_b, X_b = N_b - D_b, N_h = n1, X_h = n1 - d1, dual_trial = TRUE,
              data = if_else(source == "Churcher 26", "Churcher et al.", "Newer trials"),
              arm = "Dual-AI trial's pyrethroid-only arm (72 h)")) %>%
  mutate(k_obs = 1 - X_b / N_b, m_obs = 1 - X_h / N_h)

draws_of <- function(run, form) {
  s <- if (run == "new") readRDS(file.path(V, "fits", paste0("draws_", form, "_F_base.rds")))[pars] else
    rstan::extract(readRDS(file.path(J, paste0("fit_", if (form == "logistic") "logistic_" else "", "F.rds"))), pars = pars)
  i <- sample(length(s$a), n_draws)
  map(s, ~ as.vector(.x)[i])
}
run_ppc <- function(run, form, obs) {
  p <- draws_of(run, form)
  sites <- unique(obs$site)
  r_h <- matrix(rnorm(n_draws * length(sites), 0, p$sigma_h), n_draws)   # one new hut site effect per site
  m_rep <- sapply(seq_len(nrow(obs)), function(r) {
    o <- obs[r, ]
    mu <- p$mu_v + if (o$dual_trial) p$delta else 0
    lv <- matrix(rnorm(n_draws * M, mu, p$sigma_v), n_draws)
    rb <- matrix(rnorm(n_draws * M, 0, p$sigma_b), n_draws)
    lw <- dbinom(o$X_b, o$N_b, plogis(lv + rb), log = TRUE)
    w <- exp(lw - apply(lw, 1, max))
    v <- plogis(lv[cbind(seq_len(n_draws), apply(w, 1, function(x) sample.int(M, 1, prob = x)))])
    eta <- logit_g(1 - v, p$a, p$b, form) + rnorm(n_draws, 0, p$sigma) + r_h[, match(o$site, sites)]
    1 - rbinom(n_draws, o$N_h, plogis(eta)) / o$N_h
  })
  # randomised PIT of the observed hut mortality (the counts are discrete)
  pit <- sapply(seq_len(nrow(obs)), function(r) mean(m_rep[, r] < obs$m_obs[r]) + runif(1) * mean(m_rep[, r] == obs$m_obs[r]))
  list(rows = obs %>% mutate(run = run, form = form, m_lo = apply(m_rep, 2, quantile, 0.025),
                             m_hi = apply(m_rep, 2, quantile, 0.975), pit = pit),
       m_rep = m_rep)
}
stats <- function(m, k) c(mean_low = mean(m[k < 0.2]), mean_high = mean(m[k >= 0.9]),
                          sd_low = sd(m[k < 0.2]), sd_high = sd(m[k >= 0.9]))
res <- list(); st <- list()
for (run in c("earlier", "new")) {
  obs <- if (run == "new") obs_all else filter(obs_all, !dual_trial, data == "Churcher et al.")
  for (form in c("loglogistic", "logistic")) {
    x <- run_ppc(run, form, obs)
    res[[paste(run, form)]] <- x$rows
    observed <- stats(obs$m_obs, obs$k_obs)
    r <- t(apply(x$m_rep, 1, stats, k = obs$k_obs))
    st[[paste(run, form)]] <- tibble(run, form, stat = names(observed), n_low = sum(obs$k_obs < 0.2),
                                     n_high = sum(obs$k_obs >= 0.9), observed,
                                     rep_lo = apply(r, 2, quantile, 0.025), rep_med = apply(r, 2, median),
                                     rep_hi = apply(r, 2, quantile, 0.975),
                                     p_upper = colMeans(r >= rep(observed, each = nrow(r))))
  }
}
rows <- bind_rows(res) %>% mutate(outside = m_obs < m_lo | m_obs > m_hi)
st <- bind_rows(st)
write_csv(rows, file.path(V, "ppc/ppc_pyr.csv")); write_csv(st, file.path(V, "ppc/ppc_pyr_stats.csv"))
print(rows %>% group_by(run, form) %>% summarise(n = n(), outside = sum(outside), .groups = "drop"))
print(st %>% mutate(across(where(is.double), ~ round(.x, 3))), n = Inf, width = 200)

# PIT histograms: run x form, stacked by observed bioassay mortality; KS test of uniformity
ks <- rows %>% group_by(run, form) %>% summarise(ks_p = ks.test(pit, "punif")$p.value, n = n(), .groups = "drop")
print(ks %>% mutate(ks_p = round(ks_p, 3)))
print(rows %>% mutate(band = cut(k_obs, c(-0.01, 0.2, 0.9, 1.01), labels = c("<20%", "20-90%", ">=90%"))) %>%
        group_by(run, form, band) %>% summarise(n = n(), mean_pit = round(mean(pit), 2), .groups = "drop"))
form_labels <- c(loglogistic = "Log-logistic", logistic = "Logistic")
run_labels <- c(earlier = "Churcher et al.'s data", new = "With newer trials")
fig <- rows %>%
  mutate(form = factor(form_labels[form], levels = form_labels), run = factor(run_labels[run], levels = run_labels),
         band = cut(k_obs, c(-0.01, 0.2, 0.9, 1.01), labels = c("Below 20%", "20-90%", "90% and above"))) %>%
  ggplot(aes(pit, fill = band)) +
  geom_histogram(breaks = seq(0, 1, by = 0.1), colour = "white", linewidth = 0.3) +
  geom_hline(data = ks %>% mutate(form = factor(form_labels[form], levels = form_labels),
                                  run = factor(run_labels[run], levels = run_labels)),
             aes(yintercept = n / 10), linetype = "22", colour = grey(0.3)) +
  facet_grid(run ~ form) +
  scale_fill_manual(values = c("Below 20%" = "#C6DBEF", "20-90%" = "#6BAED6", "90% and above" = "#08519C"),
                    name = "Bioassay mortality") +
  scale_x_continuous(breaks = c(0, 0.5, 1), name = "PIT") + ylab("Observations") +
  theme_classic(base_size = 11) +
  theme(strip.background = element_blank(), strip.text = element_text(face = "bold", size = 11), legend.position = "bottom")
ggsave(file.path(V, "ppc/ppc_pit.png"), fig, width = 8, height = 6.5, dpi = 220, bg = "white")
