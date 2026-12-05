# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# Posterior predictive check of the pyrethroid-only hut arms under one or more joint_v3 fits (randomised PIT).
# For each pyrethroid-only arm and posterior draw: a new trial, with that trial's year and bioassay results, at a
# new site. Its latent bioassay survivals (shared and pyrethroid-specific parts) and bioassay site effect are drawn
# from their populations and weighted by its bioassays' beta-binomial likelihood (fixed rho; importance
# resampling); then a hut site effect shared by the site's arms, the arm residual, and beta-binomial hut counts
# (rho_h) of the arm's size, at its 24 h count where printed, else its 72 h count. Arguments: fit names.
source("/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/joint_v3/common.R")
fits <- commandArgs(TRUE)
set.seed(2026)
n_draws <- 2000; M <- 400
logit_g <- function(v, a, b, form) if (form == "loglogistic") a * (log(b) - log1p(-v)) else b * (a - (1 - v))
lbb <- function(x, n, p, rho) {
  phi <- (1 - rho) / rho
  lchoose(n, x) + lbeta(x + p * phi, n - x + (1 - p) * phi) - lbeta(p * phi, (1 - p) * phi)
}
rbb <- function(n_sim, n, p, rho) { phi <- (1 - rho) / rho; rbinom(n_sim, n, rbeta(n_sim, p * phi, (1 - p) * phi)) }
arms <- read_csv(file.path(V3, "arms.csv"), show_col_types = FALSE)
bio <- read_csv(file.path(V3, "bioassays.csv"), show_col_types = FALSE)
trials <- read_csv(file.path(V3, "trials.csv"), show_col_types = FALSE)
pa <- arms %>% filter(type == "pyrethroid") %>% left_join(trials, by = "trial") %>%
  mutate(tp = if_else(!is.na(d24), 24, 72), x_obs = n - if_else(tp == 24, d24, d72))
band_of <- bio %>% group_by(trial) %>% summarise(k_bio = sum(D) / sum(N), .groups = "drop")
pa <- pa %>% left_join(band_of, by = "trial")
res <- map_dfr(fits, function(name) {
  form <- str_extract(name, "^[a-z]+")
  p <- readRDS(file.path(V3, "fits", paste0(name, ".rds")))$draws
  i <- sample(length(p$a), n_draws)
  g <- function(x) if (is.matrix(x)) x[i, , drop = FALSE] else as.vector(x)[i]
  p <- map(p[c("a", "b", "mu", "beta_year", "sigma_c", "sigma_e", "sigma_b", "sigma_h", "sigma", "omega", "rho_h")], g)
  sites <- unique(pa$site)
  r_h <- matrix(rnorm(n_draws * length(sites), 0, p$sigma_h), n_draws)
  # one latent draw per trial (shared by its arms), weighted by the trial's bioassays
  v_arm <- numeric(0)
  lat <- list()
  for (tr in unique(pa$trial)) {
    b_tr <- filter(bio, trial == tr)
    need <- union(unique(pa$pyrethroid[pa$trial == tr]), b_tr$insecticide)
    yc <- (trials$year[trials$trial == tr] - 2015) / 10
    cc <- matrix(rnorm(n_draws * M, 0, p$sigma_c), n_draws)
    rb <- matrix(rnorm(n_draws * M, 0, p$sigma_b), n_draws)
    u <- map(set_names(need), function(py) p$mu[, match(py, pyrethroids)] + p$beta_year * yc + cc +
               matrix(rnorm(n_draws * M, 0, p$sigma_e), n_draws))
    lw <- matrix(0, n_draws, M)
    for (o in seq_len(nrow(b_tr))) {
      lw <- lw + lbb(b_tr$N[o] - b_tr$D[o], b_tr$N[o], plogis(u[[b_tr$insecticide[o]]] + rb), b_tr$rho[o])
    }
    pick <- apply(exp(lw - apply(lw, 1, max)), 1, function(w) sample.int(M, 1, prob = w))
    lat[[tr]] <- map(u, ~ .x[cbind(seq_len(n_draws), pick)])
  }
  map_dfr(seq_len(nrow(pa)), function(r) {
    o <- pa[r, ]
    v <- plogis(lat[[o$trial]][[o$pyrethroid]])
    eta <- logit_g(v, p$a, p$b, form) + rnorm(n_draws, 0, p$sigma) + r_h[, match(o$site, sites)] -
      if (o$tp == 72) p$omega else 0
    x_rep <- rbb(n_draws, o$n, plogis(eta), p$rho_h)
    m_rep <- 1 - x_rep / o$n; m_obs <- 1 - o$x_obs / o$n
    tibble(fit = name, arm_id = o$arm_id, trial = o$trial, k_bio = o$k_bio, m_obs,
           pit = mean(m_rep < m_obs) + runif(1) * mean(m_rep == m_obs))
  })
})
dir.create(file.path(V3, "ppc"), showWarnings = FALSE)
write_csv(res, file.path(V3, "ppc", "pit.csv"), append = file.exists(file.path(V3, "ppc", "pit.csv")))
print(res %>% group_by(fit) %>% summarise(n = n(), ks_p = ks.test(pit, "punif")$p.value,
                                          mean_pit_high = mean(pit[which(k_bio >= 0.9)]),
                                          mean_pit_low = mean(pit[which(k_bio < 0.2)]), .groups = "drop"))
