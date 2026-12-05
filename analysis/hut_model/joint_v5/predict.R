# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# Posterior predictive draws of the hut arms under a joint_v5 fit (linear form of k) for the residual checks
# (residuals.R), as joint_v4/predict.R, 2 Dec 2026. Each population (trials sharing a bioassay test; usually one trial) is
# predicted as a new population at a new site, given its bioassays: its latent resistance (population effect) and
# bioassay site effect are drawn from their populations and importance-resampled on its bioassays' beta-binomial
# likelihood (fixed rho; M candidates per posterior draw); background and exposure site effects are drawn once per
# population (its trials share a site), trial effects once per trial, and dual-AI arm effects once per arm. One joint
# draw per posterior draw, so a row of the result is one joint draw of every arm's counts.
source("/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/joint_v5/common.R")
# data of the fit named by the script's first argument (residuals.R): data_v6 for a "_d6" fit, else data_v5
use_data_of_fit(c(commandArgs(TRUE), "")[1])
n_draws <- 2000; M <- 400
lbb <- function(x, n, p, rho) {
  phi <- (1 - rho) / rho
  lchoose(n, x) + lbeta(x + p * phi, n - x + (1 - p) * phi) - lbeta(p * phi, (1 - p) * phi)
}
rbb <- function(n, p, rho) {
  phi <- (1 - rho) / rho
  p <- pmin(pmax(p, 1e-12), 1 - 1e-12)
  rbinom(length(p), n, rbeta(length(p), p * phi, (1 - p) * phi))
}
arms <- read_csv(file.path(DATA, "arms.csv"), show_col_types = FALSE)
bio <- read_csv(file.path(DATA, "bioassays.csv"), show_col_types = FALSE)
trials <- read_csv(file.path(DATA, "trials.csv"), show_col_types = FALSE)
if (!"population" %in% names(trials)) trials$population <- trials$trial
arms$population <- trials$population[match(arms$trial, trials$trial)]
bio$population <- trials$population[match(bio$trial, trials$trial)]
sdat <- stan_data()
east_s <- east_sites()
net_types <- c("pyrethroid", "pbo", "dual")
panels <- c("Untreated", "Pyrethroid-only", "PBO", "Dual-AI", "Field-aged")
panel <- factor(if_else(arms$age_years > 0, "Field-aged",
                        c(untreated = "Untreated", pyrethroid = "Pyrethroid-only", pbo = "PBO", dual = "Dual-AI")[arms$type]),
                levels = panels)
x_obs <- arms$n - coalesce(arms$d72, arms$d24)       # survivors at the last printed timepoint
x_obs24 <- arms$n - arms$d24                         # survivors at 24 h (NA where not printed)
# survivors of every arm (draws x arms), at the last printed timepoint or, with at24, at 24 h where printed. fixed:
# components set to their fitted values instead of new draws: "k" (resistance), "bg" (background), "ex" (site and
# trial exposure), "xi" (arm effect). New draws are made whatever is fixed, so calls share the random stream.
predict_arms <- function(d, at24 = FALSE, fixed = character(0)) {
  i <- sample(length(d$alpha), n_draws)
  p <- map(d, ~ if (is.matrix(.x)) .x[i, , drop = FALSE] else as.vector(.x)[i])
  X <- matrix(NA_integer_, n_draws, nrow(arms))
  for (pop in unique(arms$population)) {
    b_pop <- filter(bio, population == pop)
    yc <- mean(trials$year[trials$population == pop] - 2015) / 10
    need <- union(na.omit(arms$pyrethroid[arms$population == pop]), b_pop$insecticide)
    cc <- matrix(rnorm(n_draws * M, 0, p$sigma_c), n_draws)
    rb <- matrix(rnorm(n_draws * M, 0, p$sigma_b), n_draws)
    u <- map(set_names(need), function(py) p$mu_bar + p$m[, match(py, pyrethroids)] + p$beta_year * yc + cc)
    lw <- matrix(0, n_draws, M)
    for (o in seq_len(nrow(b_pop))) {
      lw <- lw + lbb(b_pop$N[o] - b_pop$D[o], b_pop$N[o], plogis(u[[b_pop$insecticide[o]]] + rb), b_pop$rho[o])
    }
    pick <- apply(exp(lw - apply(lw, 1, max)), 1, function(w) sample.int(M, 1, prob = w))
    k_new <- map(u, ~ 1 - plogis(.x[cbind(seq_len(n_draws), pick)]))
    r0 <- rnorm(n_draws, 0, p$sigma_0); rx <- rnorm(n_draws, 0, p$sigma_x)   # new site
    for (tr in unique(arms$trial[arms$population == pop])) {
      j <- match(tr, trials$trial); s <- sdat$site_t[j]
      bg <- if ("bg" %in% fixed) exp(p$alpha + p$sigma_0 * p$z_r0[, s] + p$sigma_eps0 * p$z_eps0[, j]) else
        exp(p$alpha + r0 + rnorm(n_draws, 0, p$sigma_eps0))
      ex_new <- rx + rnorm(n_draws, 0, p$sigma_epsx)
      ex <- if ("ex" %in% fixed) p$sigma_x * p$z_rx[, s] + p$sigma_epsx * p$z_epsx[, j] else ex_new
      for (a in which(arms$trial == tr)) {
        o <- arms[a, ]
        L24 <- bg
        L72 <- (1 + p$delta0) * bg
        if (o$type != "untreated") {
          t <- match(o$type, net_types)
          k <- if ("k" %in% fixed) p$k[, sdat$lat_a[a]] else k_new[[o$pyrethroid]]
          pyr <- (p$eta0 + p$eta1 * k) * 2^(-o$age_years / p$T_half[, 1])
          phi_s <- if (!is.null(p$phi_E) && east_s[s]) p$phi_E else p$phi   # regional PBO share, if fitted
          ins <- switch(o$type, pyrethroid = pyr,
                        pbo = p$ell_B * pyr + phi_s * p$eta1 * (1 - k) * 2^(-o$age_years / p$T_half[, 2]),
                        dual = p$ell_D * pyr + p$eta_chl * 2^(-o$age_years / p$T_half[, 3]))
          xi <- 0
          if (o$type == "dual") {
            xi_new <- rnorm(n_draws, 0, p$sigma_xi)
            xi <- if ("xi" %in% fixed) p$sigma_xi * p$z_xi[, sdat$xi_a[a]] else xi_new
          }
          H <- exp(ex + xi) * ins
          L24 <- L24 - log1p(-H / (H + p$kappa) * -expm1(-H))
          L72 <- L72 + H
        }
        if (!is.na(o$d24)) {
          x <- rbb(o$n, exp(-L24), p$rho_h)
          if (!is.na(o$d72) && !at24) x <- rbb(x, exp(-(L72 - L24)), p$rho_h)
        } else {
          x <- rbb(o$n, exp(-L72), p$rho_h)
        }
        X[, a] <- x
      }
    }
  }
  X
}
# randomised PIT of mortality for values v (one per arm) against the predictive draws, leaving out draw `skip`
pits <- function(X, v, skip = NULL) {
  vapply(seq_along(v), function(a) {
    xs <- X[, a]; if (!is.null(skip)) xs <- xs[-skip]
    (sum(xs > v[a]) + runif(1) * sum(xs == v[a])) / length(xs)
  }, 0)
}
# a fit's draws from a name in fits/ or a path, either optionally after "label="
read_fit <- function(arg) {
  x <- str_remove(arg, "^[^=]*=")
  d <- readRDS(if (file.exists(x)) x else file.path(V5, "fits", paste0(x, ".rds")))$draws
  d <- map(d, ~ if (length(dim(.x)) == 1) as.vector(.x) else .x)   # rstan 1-d arrays to vectors
  for (v in intersect(c("phi_E", "a_probit", "b_probit"), names(d))) d[[v]] <- as.vector(d[[v]])   # array[1]
  stopifnot(!is.null(d$eta1))   # a joint_v5 fit
  d
}
fit_label <- function(arg) str_remove(arg, "=.*$")
