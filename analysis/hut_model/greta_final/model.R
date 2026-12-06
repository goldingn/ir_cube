# The final hut model (feedfin, Stan fit f3a_splPDENL_v7_feedfin) and its k-form comparison models (kf_spl_fin,
# kf_lin_fin, kf_cfix_fin, kf_cfree_fin) in greta, with the same likelihood, priors, constraints and free state as
# ../share_v1/joint_cond.stan in that configuration (feeding/R/build_fin.R, feeding/R/build_kf_fin.R). Notation as
# the Stan file. The data are the frozen greta data lists of export_data.R. Needs greta >= 0.6 (the ir_cube
# repository's R/greta_setup.R, start_greta()).
#
# The model, for arm a of trial j at site s (net type t: 0 untreated, 1 pyrethroid-only, 2 PBO, 3 dual-AI):
#   72 h mortality 1 - exp(-L72_a), L72_a = exp(alpha + sigma_0 z_r0[s] + sigma_eps0 z_eps0[j]) + H_a,
#   H_a = exp(sigma_x z_rx[s] + sigma_epsx z_epsx[j] + mu_x era_j) exp(sigma_nu z_nu[product]) N_t, the net hazard N_t
#   of its type from the chemical hazards: pyrethroid g_r(k) 2^(-A/T_pyr), PBO phi_r (g(1) - g_r(k)) 2^(-A/T_PBO),
#   chlorfenapyr eta_chl 2^(-A/T_chl); N_1 = pyrethroid, N_2 = ell_B pyrethroid + PBO, N_3 = pyrethroid + chlorfenapyr.
#   k is the latent bioassay mortality of the arm's population and pyrethroid (nearby_v2 site trajectories, own and
#   nearby bioassays). The k form g(k): "spline" log g(k) = monotone cubic B-spline (feedfin); "linear" g(k) = eta0 +
#   eta1 k. Resistance scaling by region and species: log g_r(k) = log g(1) + rho (log g(k) - log g(1)), log rho = g
#   east + d funestus for killing (+ b_feed, b_enter for feeding and entering). "churcher_fixed", "churcher_refit":
#   Churcher et al.'s (2024) curves, pyrethroid-only P(k) = 1 / (1 + (k / b)^-a), dual-AI inv_logit(alpha_1 +
#   alpha_2 P(k)), as hazards; no background hazard in treated arms, no product effect, no resistance scaling.
#   24 h: a share f = inv_logit(beta_f[t] + sigma_f z_f[j] + mu_f era_j + gamma_f[t] A) of the 72 h deaths.
#   Counts: Dirichlet-multinomial (died by 24 h, 24-72 h, alive), as beta-binomials with rho_h and, for the 24 h
#   share, 1 / (1 + phi_h m72), phi_h = (1 - rho_h) / rho_h.
# The joint model (feedfin) also has feeding (beta-binomial, failing-to-feed hazard by hut design with site and
# trial effects plus lam_fed (pyrethroid part)^zf_1 + lam_fed_c (chlorfenapyr part)^zf_2) and entering (negative
# binomial 2, log rate with block, site and trial effects minus the same kind of insecticide term); the data decide:
# with feeding and entering counts (feedfin's data) the model is the joint one; the k-form data carry none, and no
# PBO arms (mortality-only, PBO arms excluded).
#
# Free state: greta, like Stan, samples positive parameters on the log scale and (0, 1) parameters on the logit
# scale; rho_h, rho_fed are sampled as their logits (Stan's logit-normal prior with its Jacobian). The sampler
# parameterisation is Stan's: the background and exposure SDs as total variance V ~ Exp(1/2) and share
# s ~ Beta(1/2, 1/2); single-trial sites' (site, trial) effects rotated by the angle of (sigma_site, sigma_trial); the
# spline sampled through its 4th coefficient (c_anc), whose prior given the increments is c1's prior shifted. Beyond
# Stan's (exact, for greta's sampler): the feeding and entering site and trial SDs the same way (the entering pair,
# N+(0, 2^2) each, as V ~ Exp(1/8)); and, with d$shift (shift_constants.R; feedfin), the free coordinates of alpha,
# logit rho_h, logit rho_fed (theta = c + theta') and of isp_det, zeta_dc, tau_s (theta = exp(c) theta') shifted by
# constants near the posterior, theta' with the prior that leaves theta's unchanged: greta's warmup estimates the
# mass matrix from every warmup draw, including the walk in from initial values near 0 on the free scale, which for
# these parameters lies many posterior SDs from the posterior.
#
# Left out, as prior-only in Stan for these data: sigma_xi (no dual-AI arm effects), rho_f (Dirichlet-multinomial
# counts), z_e (no population deviations), z_a and z_b of masked sites, the unused k-form parameters (eta0, eta1 for
# the spline; eta0, eta1, eta_chl for Churcher's curves), and in the mortality-only models the PBO parameters (phi,
# delta_E, ell_B) and the feeding and entering resistance scalings (Stan's lr_main[1:2]).
#
# weight: a power on the likelihood of the hut mortality arms (the stepping stones of pod_ss_cond.R, Stan's
# temper_untr = temper_pyr = temper_dual); 1 is the model.

# a half-normal prior, N+(0, sd^2)
half_normal <- function(sd, dim = 1) {
  normal(0, sd, truncation = c(0, Inf), dim = dim)
}

# ==== the beta-binomial, with joint_cond.stan's binomial limit, and an optional weight ====

# below this intra-class correlation, the beta-binomial is replaced by its binomial limit (joint_cond.stan's bb_lpmf)
binomial_limit_rho <- 1e-8
# probabilities are clamped to [p_floor, 1 - p_floor] (joint_cond.stan's bb_lpmf)
p_floor <- 1e-12

# x of `size`, beta-binomial with mean p and intra-class correlation rho, its log density times `weight`. The
# distribution of joint_v4_greta/model.R (betabinomial_p_rho_limit(): the shapes of the ir_cube repository's
# betabinomial_p_rho(), a = p (1 / rho - 1), b = a (1 - p) / p, greta's own beta_binomial log density, the clamp of
# p and the binomial limit below rho = 1e-8, made inside TensorFlow), with one addition: `weight`, a fixed power on
# the likelihood (its log density times weight), for stepping-stone sampling. weight = 1 (the default) leaves the
# log density untouched.
betabinomial_p_rho_limit <- function(size, p, rho, weight = 1, dim = NULL) {
  greta::.internals$nodes$constructors$distrib("betabinomial_p_rho_limit", size, p, rho, weight, dim)
}

betabinomial_p_rho_limit_distribution <- R6::R6Class(
  "betabinomial_p_rho_limit_distribution",
  inherit = greta::.internals$nodes$node_classes$distribution_node,
  public = list(
    weight = 1,
    initialize = function(size, p, rho, weight, dim) {
      stopifnot(is.numeric(weight), length(weight) == 1, weight >= 0)
      as_greta_array <- greta::.internals$greta_arrays$as.greta_array
      size <- as_greta_array(size)
      p <- as_greta_array(p)
      rho <- as_greta_array(rho)
      dim <- greta::.internals$checks$check_dims(size, p, rho, target_dim = dim)
      super$initialize("betabinomial_p_rho_limit", dim, discrete = TRUE)
      self$add_parameter(size, "size")
      self$add_parameter(p, "p")
      self$add_parameter(rho, "rho")
      self$weight <- weight
    },
    tf_distrib = function(parameters, dag) {
      tf <- tensorflow::tf
      size <- parameters$size
      rho <- parameters$rho
      constant <- function(x) tf$constant(x, dtype = parameters$p$dtype)
      p <- tf$clip_by_value(parameters$p, constant(p_floor), constant(1 - p_floor))
      small <- rho < constant(binomial_limit_rho)
      rho_safe <- tf$where(small, tf$ones_like(rho) * constant(0.5), rho)
      # shapes as betabinomial_p_rho()
      a <- p * (1 / rho_safe - 1)
      b <- a * (1 - p) / p
      beta_binomial <- greta::.internals$nodes$distribution_classes$beta_binomial_distribution$public_methods$
        tf_distrib(list(size = size, alpha = a, beta = b), dag)
      weight <- self$weight
      log_prob <- function(x) {
        binomial <- greta::.internals$tensors$tf_lchoose(size, x) + x * tf$math$log(p) +
          (size - x) * tf$math$log1p(-p)
        lp <- tf$where(small, binomial, beta_binomial$log_prob(x))
        if (weight == 1) lp else constant(weight) * lp
      }
      # a beta, then a binomial (the binomial alone in the limit); the weight does not apply to simulation
      sample <- function(seed) {
        tfp <- reticulate::import("tensorflow_probability")
        probs <- tfp$distributions$Beta(concentration1 = a, concentration0 = b)$sample(seed = seed)
        probs <- tf$where(small, p, probs)
        tfp$distributions$Binomial(total_count = size, probs = probs)$sample(seed = seed)
      }
      list(log_prob = log_prob, sample = sample)
    }
  )
)

# ==== the negative binomial on the log scale (Stan's neg_binomial_2_log) ====

# Counts x, negative binomial with log mean eta and size (precision) phi, written as Stan's neg_binomial_2_log_lpmf:
#   log p = lchoose(x + phi - 1, x) + x eta - phi log1p_exp(eta - log phi) - x (log phi + log1p_exp(eta - log phi)),
# lchoose(x + phi - 1, x) = -log(x + phi) - lbeta(phi, x + 1) (0 at x = 0). greta's negative_binomial(size, prob)
# takes prob = phi / (phi + exp(eta)), which rounds to 1 when the insecticide term makes eta very negative, and its
# log density is then -Inf where Stan's is finite; on the log scale it stays finite. A greta distribution of its own
# (greta::.internals), as betabinomial_p_rho_limit().
negbinomial2_log <- function(eta, phi, dim = NULL) {
  greta::.internals$nodes$constructors$distrib("negbinomial2_log", eta, phi, dim)
}

negbinomial2_log_distribution <- R6::R6Class(
  "negbinomial2_log_distribution",
  inherit = greta::.internals$nodes$node_classes$distribution_node,
  public = list(
    initialize = function(eta, phi, dim) {
      as_greta_array <- greta::.internals$greta_arrays$as.greta_array
      eta <- as_greta_array(eta)
      phi <- as_greta_array(phi)
      dim <- greta::.internals$checks$check_dims(eta, phi, target_dim = dim)
      super$initialize("negbinomial2_log", dim, discrete = TRUE)
      self$add_parameter(eta, "eta")
      self$add_parameter(phi, "phi")
    },
    tf_distrib = function(parameters, dag) {
      tf <- tensorflow::tf
      eta <- parameters$eta
      phi <- parameters$phi
      log_phi <- tf$math$log(phi)
      l <- tf$math$softplus(eta - log_phi)                  # log1p_exp(eta - log phi)
      log_prob <- function(x) {
        lbeta <- tf$math$lgamma(phi) + tf$math$lgamma(x + 1) - tf$math$lgamma(phi + x + 1)
        coefficient <- tf$where(x > 0, -tf$math$log(x + phi) - lbeta, tf$zeros_like(lbeta))
        coefficient + x * eta - phi * l - x * (log_phi + l)
      }
      sample <- function(seed) {
        tfp <- reticulate::import("tensorflow_probability")
        tfp$distributions$NegativeBinomial(total_count = phi, logits = eta - log_phi)$sample(seed = seed)
      }
      list(log_prob = log_prob, sample = sample)
    }
  )
)

# ==== the cubic B-spline basis (joint_cond.stan's bspline3), as a greta operation ====

# Cox-de Boor on the clamped knot vector `knots` (nb + 4 knots), x clamped to [knots[1], knots[nb + 4] - 1e-10],
# the first nb basis functions, in TensorFlow: x is greta's tensor of shape (batch, n, 1), the result (batch, n, nb).
# The knots are data, so Stan's tests on knot spacings are made here in R.
tf_bspline3 <- function(x, knots, nb) {
  tf <- tensorflow::tf
  constant <- function(v) tf$constant(v, dtype = x$dtype)
  nk <- length(knots)
  x <- tf$minimum(tf$maximum(x, constant(knots[1])), constant(knots[nk] - 1e-10))
  zero <- tf$zeros_like(x)
  B <- lapply(seq_len(nk - 1), function(i) {
    tf$cast(tf$logical_and(x >= constant(knots[i]), x < constant(knots[i + 1])), x$dtype)
  })
  for (p in 1:3) {
    for (i in seq_len(nk - 1 - p)) {
      a <- if (knots[i + p] > knots[i]) (x - constant(knots[i])) / constant(knots[i + p] - knots[i]) * B[[i]] else zero
      b <- if (knots[i + p + 1] > knots[i + 1]) {
        (constant(knots[i + p + 1]) - x) / constant(knots[i + p + 1] - knots[i + 1]) * B[[i + 1]]
      } else {
        zero
      }
      B[[i]] <- a + b
    }
  }
  tf$concat(B[seq_len(nb)], axis = -1L)
}

# the basis at each element of the column vector x (a greta array): a greta array, length(x) x nb
bspline3_basis <- function(x, knots, nb) {
  stopifnot(length(knots) == nb + 4)
  greta::.internals$nodes$constructors$op("bspline3", x, dim = c(length(x), nb),
                                           operation_args = list(knots = knots, nb = nb),
                                           tf_operation = "tf_bspline3", tf_function_env = environment())
}

# x^g for x >= 0, 0 at x = 0 (joint_cond.stan's powz), from log x: exp(g log x) where `positive` (data, 0/1) is 1,
# 0 where it is 0 (log x there is a finite placeholder). From log x, computed from x's factors, rather than x: x can
# underflow to 0 (or, as Stan's H - Hc, cancel to 0) where x > 0, and the gradient of x^g at x = 0 is infinite, so
# greta's gradient was NaN there (28% of proposals rejected in feedfin's first fit; Stan's powz returns 0 with gradient
# 0). The values differ from Stan's by rounding only. Where positive is 0, log x is replaced by -1e4 (so the power
# underflows to 0 for any g above 0.075) before the exponential, not multiplied by 0 after it, so that a placeholder
# whose power overflows gives 0, not 0 x Inf = NaN.
powz_log <- function(log_x, g, positive) {
  exp(g * (positive * log_x - (1 - positive) * 1e4))
}

# a selection matrix: column i is the unit vector at rows[i] (n rows); M %*% v scatters v to those rows, zeros
# elsewhere
scatter_matrix <- function(rows, n) {
  M <- matrix(0, n, length(rows))
  M[cbind(rows, seq_along(rows))] <- 1
  M
}

# ==== the model ====

k_forms <- c("spline", "linear", "churcher_fixed", "churcher_refit")

# The greta model of the greta data list d (export_data.R) with k form `k_form` and the hut arms' likelihood to the
# power `weight`. Returns the model, its sampled variables (by name, Stan's names where they exist) and greta arrays
# for checks and the stepping stones (k, L72, lf, rho_h).
build_hut_model <- function(d, k_form = k_forms, weight = 1) {
  k_form <- match.arg(k_form)
  churcher <- k_form %in% c("churcher_fixed", "churcher_refit")
  joint <- d$NF > 0                                # feeding and entering counts: the joint model (feedfin)
  pbo_arms <- any(d$type_a == 2)
  stopifnot(!joint || (k_form == "spline" && pbo_arms), !(churcher && pbo_arms))
  v <- list()                                      # the sampled variables

  # ---- bioassays: nearby_v2 site trajectories, own and nearby bioassays ----
  v$mu <- normal(0, 2, dim = d$R)
  v$beta <- normal(0, 2, dim = d$R)
  v$m_free <- normal(0, 1, dim = d$I - 1)
  v$sigma_a <- half_normal(1)
  v$sigma_g <- half_normal(d$sg_sd)
  v$sigma_d <- half_normal(1)
  free_a <- which(d$free_a == 1)
  free_b <- which(d$free_b == 1)
  v$z_a <- normal(0, 1, dim = length(free_a))
  v$z_b <- normal(0, 1, dim = length(free_b))
  v$z_d <- normal(0, 1, dim = d$NLOC)
  v$sigma_c <- half_normal(1)
  v$z_c <- normal(0, 1, dim = d$P)
  m <- scatter_matrix(setdiff(seq_len(d$I), d$ref_i), d$I) %*% v$m_free   # m = 0 for the reference pyrethroid
  # regional mean, or the mean of the regions (r_s = 0)
  region <- t(vapply(d$r_s, function(r) if (r > 0) as.numeric(seq_len(d$R) == r) else rep(1 / d$R, d$R),
                     numeric(d$R)))
  lev_s <- region %*% v$mu + v$sigma_a * (scatter_matrix(free_a, d$S) %*% v$z_a)
  slope_s <- region %*% v$beta + v$sigma_g * (scatter_matrix(free_b, d$S) %*% v$z_b)
  site_l <- d$site_p[d$pop_l]
  u_lat <- lev_s[site_l] + m[d$pyr_l] + slope_s[site_l] * d$year_p[d$pop_l] + v$sigma_c * v$z_c[d$pop_l]
  k <- ilogit(-u_lat)
  distribution(d$X_b) <- betabinomial_p_rho_limit(d$N_b, ilogit(u_lat[d$lat_b]), d$rho_b)
  eta_n <- (d$W_g %*% lev_s)[d$grp_n] + m[d$pyr_n] + (d$W_g %*% slope_s)[d$grp_n] * d$t_n + v$sigma_d * v$z_d[d$loc_n]
  distribution(d$X_n) <- betabinomial_p_rho_limit(d$N_n, ilogit(eta_n), d$rho_n)

  # ---- background and exposure: site and trial effects ----
  # free coordinates shifted near the posterior (shift_constants.R; 0 without d$shift)
  sh <- d$shift %||% list(alpha = 0, logit_rho_h = 0, logit_rho_fed = c(0, 0), log_isp_det = 0, log_zeta_dc = c(0, 0),
                          log_tau_s = 0)
  v$alpha_sh <- normal(-2.8 - sh$alpha, 1.5)
  alpha <- sh$alpha + v$alpha_sh
  v$z_r0_raw <- normal(0, 1, dim = d$S)
  v$z_eps0_raw <- normal(0, 1, dim = d$T)
  v$z_rx_raw <- normal(0, 1, dim = d$S)
  v$z_epsx_raw <- normal(0, 1, dim = d$T)
  v$V_0 <- exponential(0.5)
  v$s_0 <- beta(0.5, 0.5)
  v$V_x <- exponential(0.5)
  v$s_x <- beta(0.5, 0.5)
  sigma_0 <- sqrt(v$V_0 * v$s_0)
  sigma_eps0 <- sqrt(v$V_0 * (1 - v$s_0))
  sigma_x <- sqrt(v$V_x * v$s_x)
  sigma_epsx <- sqrt(v$V_x * (1 - v$s_x))
  # single-trial sites: (site, trial) effects the rotation of the raw pair by the angle of (sigma_site, sigma_trial)
  n_trials <- tabulate(d$site_t, d$S)
  single <- as.numeric(n_trials == 1)                          # by site
  j1 <- match(seq_len(d$S), d$site_t)                          # a site's (first) trial
  single_t <- single[d$site_t]                                 # by trial
  rotate <- function(raw_site, raw_trial, s) {
    list(site = (1 - single) * raw_site + single * (sqrt(s) * raw_site + sqrt(1 - s) * raw_trial[j1]),
         trial = (1 - single_t) * raw_trial + single_t * (sqrt(1 - s) * raw_site[d$site_t] - sqrt(s) * raw_trial))
  }
  z0 <- rotate(v$z_r0_raw, v$z_eps0_raw, v$s_0)
  zx <- rotate(v$z_rx_raw, v$z_epsx_raw, v$s_x)
  v$mu_x <- normal(0, 1)
  v$mu_f <- normal(0, 1)
  site <- d$site_t[d$trial_a]
  trial <- d$trial_a
  era <- d$era_t[trial]
  background <- exp(alpha + sigma_0 * z0$site[site] + sigma_eps0 * z0$trial[trial])
  log_exposure <- sigma_x * zx$site[site] + sigma_epsx * zx$trial[trial] + v$mu_x * era
  exposure <- exp(log_exposure)

  # ---- net hazards (treated arms; untreated arms' values are placeholders multiplied by 0) ----
  type <- d$type_a
  treated <- as.numeric(type > 0)
  t1 <- as.numeric(type == 1)
  t2 <- as.numeric(type == 2)
  t3 <- as.numeric(type == 3)
  age <- d$age_a
  ka <- k[pmax(d$lat_a, 1)]
  east <- d$east_s[site]
  v$T_half <- lognormal(d$T_half_mu, d$T_half_sd, dim = 3)    # pyrethroid, PBO, chlorfenapyr (years)
  half <- function(i) exp(-log(2) * age / v$T_half[i])          # 2^(-A / T_half[i])
  d_pyr <- half(1)
  if (!churcher) {
    v$eta_chl <- half_normal(1.5)
    v$sigma_nu <- half_normal(0.5)
    v$z_nu <- normal(0, 1, dim = d$NP)
    v$lr_east <- normal(0, 0.5)                                 # Stan's lr_main[3]
    v$lr_funestus <- normal(0, 0.5)                             # Stan's lr_main[4]
    fun <- d$fun_t[trial]
    if (k_form == "spline") {
      v$tau_s_sh <- half_normal(exp(-sh$log_tau_s))
      tau_s <- exp(sh$log_tau_s) * v$tau_s_sh
      v$dz_s <- half_normal(1, dim = d$NBS - 1)
      # the anchor coefficient c_4 = c_1 + tau_s (dz_1 + dz_2 + dz_3), given the increments: c_1's N(c1_mean, 1.5^2)
      v$c_anc_s <- normal(d$c1_mean + tau_s * sum(v$dz_s[1:3]), 1.5)
      c1_s <- v$c_anc_s - tau_s * sum(v$dz_s[1:3])
      c_spl <- c1_s + scatter_matrix(2:d$NBS, d$NBS) %*% cumsum(tau_s * v$dz_s)   # c_1, c_1 + cumulative increments
      log_g <- (bspline3_basis(k, d$knots_s, d$NBS) %*% c_spl)[pmax(d$lat_a, 1)]
      log_g1 <- c_spl[d$NBS]
    } else {
      v$eta0 <- half_normal(1.5)
      v$eta1 <- half_normal(1.5)
      log_g <- log(v$eta0 + v$eta1 * ka)
      log_g1 <- log(v$eta0 + v$eta1)
    }
    # the resistance-scaled k form, log g_r(k) = log g(k) + (rho - 1) (log g(k) - log g(1)), log rho = lr
    g_r <- function(lr) exp(log_g + expm1(lr) * (log_g - log_g1))
    lr_kill <- v$lr_east * east + v$lr_funestus * fun
    chl <- v$eta_chl * half(3)
    log_product <- v$sigma_nu * v$z_nu[pmax(d$prod_a, 1)]
    product <- exp(log_product)
    if (pbo_arms) {
      v$phi <- uniform(0, 1)
      v$delta_E <- normal(0, 0.5)
      v$ell_B <- lognormal(0, 0.5)
      phi_E <- ilogit(log(v$phi) - log1p(-v$phi) + v$delta_E)
      phi_a <- c(v$phi, phi_E)[east + 1]
      d_pbo <- half(2)
      g1 <- exp(log_g1)
    }
    # the net hazard H of each arm, with pyrethroid hazard g_r(k) 2^(-A / T_pyr) (and its chlorfenapyr part)
    net_hazard <- function(gr) {
      pyr <- gr * d_pyr
      net <- t1 * pyr + t3 * (pyr + chl)
      if (pbo_arms) net <- net + t2 * (v$ell_B * pyr + phi_a * (g1 - gr) * d_pbo)
      treated * exposure * product * net
    }
    H <- net_hazard(g_r(lr_kill))
    L72 <- background + H
  } else {
    if (k_form == "churcher_fixed") {
      ca <- d$chf_v[1]; cb <- d$chf_v[2]; al1 <- d$chf_v[3]; al2 <- d$chf_v[4]
    } else {
      v$chf_a <- half_normal(2)
      v$chf_b <- cauchy(0, 1, truncation = c(0, Inf))
      v$chf_al1 <- normal(0, 10)
      v$chf_al2 <- normal(0, 10)
      ca <- v$chf_a; cb <- v$chf_b; al1 <- v$chf_al1; al2 <- v$chf_al2
    }
    # P(k) = 1 / (1 + (k / b)^-a) = inv_logit(a (log k - log b)); the hazards -log(1 - P) = log1p(exp(a (log k - log b)))
    # and -log(1 - inv_logit(alpha_1 + alpha_2 P)) = log1p(exp(alpha_1 + alpha_2 P)) as softplus (greta's log1pe()):
    # Stan's form (-log1m of a probability) overflows to Inf when the probability rounds to 1 (alpha_1 + alpha_2 P
    # above about 37, reached under Churcher's N(0, 10^2) priors at small stepping-stone weights), and then
    # min(HP, HD) below is NaN; elsewhere the two agree to rounding
    log_odds_P <- ca * (log(ka) - log(cb))
    Pk <- ilogit(log_odds_P)
    HP <- log1pe(log_odds_P)
    HD <- log1pe(al1 + al2 * Pk)
    HPD <- (HP + HD - abs(HP - HD)) / 2                          # min(HP, HD)
    # dual-AI: min(HP, HD) decays as the pyrethroid, the rest as chlorfenapyr
    net <- t1 * HP * d_pyr + t3 * (HPD * d_pyr + (HD - HPD) * half(3))
    L72 <- (1 - treated) * background + treated * exposure * net   # treated arms: no background hazard
  }

  # ---- 24 h share ----
  v$beta_f <- normal(1.5, 1, dim = 4)                            # untreated, pyrethroid-only, PBO, dual-AI
  v$gamma_f <- normal(0, 1, dim = 3)                             # per year of use, treated types
  v$sigma_f <- half_normal(1)
  v$z_f <- normal(0, 1, dim = d$T)
  lf <- v$beta_f[type + 1] + v$sigma_f * v$z_f[trial] + v$mu_f * era + v$gamma_f[pmax(type, 1)] * age

  # ---- hut arms' likelihood: Dirichlet-multinomial counts as beta-binomials ----
  v$logit_rho_h_sh <- normal(qlogis(0.15) - sh$logit_rho_h, 1)
  rho_h <- ilogit(sh$logit_rho_h + v$logit_rho_h_sh)
  f <- ilogit(lf)
  m72 <- -expm1(-L72)
  both <- which(d$has24 == 1 & d$has72 == 1)
  only24 <- which(d$has24 == 1 & d$has72 == 0)
  only72 <- which(d$has24 == 0 & d$has72 == 1)
  stopifnot(all(d$n_a[both] > d$x72[both]))
  rho_c <- 1 / (1 + (1 - rho_h) / rho_h * m72[both])            # the 24 h share's overdispersion
  hut_x <- c(d$x72[both], d$x72[only72], d$x24[only24], d$n_a[both] - d$x24[both])
  hut_size <- c(d$n_a[both], d$n_a[only72], d$n_a[only24], d$n_a[both] - d$x72[both])
  hut_p <- c(exp(-L72[c(both, only72)]), 1 - f[only24] * m72[only24], f[both])
  hut_rho <- c(rho_h * rep(1, length(both) + length(only72) + length(only24)), rho_c)
  distribution(hut_x) <- betabinomial_p_rho_limit(hut_size, hut_p, hut_rho, weight = weight)

  # ---- feeding and entering (the joint model) ----
  if (joint) {
    v$lr_feed <- normal(0, 0.5)                                  # Stan's lr_main[1]
    v$lr_enter <- normal(0, 0.5)                                 # Stan's lr_main[2]
    # log of H's chlorfenapyr part (dual-AI arms) and of its pyrethroid part with the outcome's resistance scaling lr
    # (Stan's H - Hc), from their factors (powz_log())
    log_Hc <- log_exposure + log_product + log(v$eta_chl) - log(2) * age / v$T_half[3]
    log_pyr_part <- function(lr) {
      log_gr <- log_g + expm1(lr + lr_kill) * (log_g - log_g1)
      log_pyr <- log_gr - log(2) * age / v$T_half[1]
      # PBO nets: log(ell_B pyr + phi (g(1) - g_r) d_PBO); log(1) at other arms, so that its value (unused there)
      # stays finite
      pbo_net <- log(t2 * (v$ell_B * exp(log_pyr) + phi_a * (g1 - exp(log_gr)) * d_pbo) + (1 - t2))
      log_exposure + log_product + (1 - t2) * log_pyr + t2 * pbo_net
    }
    # feeding: P(fed) = exp(-(baseline hazard + insecticide term)), baseline by hut design with site and trial effects
    v$alpha_f <- normal(log(0.7), 1, dim = d$NH)
    # site and trial SDs as total variance and share, single-trial sites rotated (as background and exposure)
    v$V_0f <- exponential(0.5)
    v$s_0f <- beta(0.5, 0.5)
    v$z_r0f_raw <- normal(0, 1, dim = d$S)
    v$z_eps0f_raw <- normal(0, 1, dim = d$T)
    sigma_0f <- sqrt(v$V_0f * v$s_0f)
    sigma_eps0f <- sqrt(v$V_0f * (1 - v$s_0f))
    z0f <- rotate(v$z_r0f_raw, v$z_eps0f_raw, v$s_0f)
    v$lam_fed <- lognormal(0, 1)
    v$lam_fed_c <- lognormal(0, 1)
    v$zeta_fc <- lognormal(0, 0.5, dim = 2)
    v$logit_rho_fed_sh <- normal(qlogis(0.15) - sh$logit_rho_fed, 1, dim = d$NH)
    logit_rho_fed <- sh$logit_rho_fed + v$logit_rho_fed_sh
    af <- d$a_f
    ex_f <- v$lam_fed * powz_log(log_pyr_part(v$lr_feed)[af], v$zeta_fc[1], treated[af]) +
      v$lam_fed_c * powz_log(log_Hc[af], v$zeta_fc[2], t3[af])
    jf <- trial[af]
    base_f <- exp(v$alpha_f[d$hut_f] + sigma_0f * z0f$site[d$site_t[jf]] + sigma_eps0f * z0f$trial[jf])
    distribution(d$y_f) <- betabinomial_p_rho_limit(d$n_f, exp(-(base_f + ex_f)), ilogit(logit_rho_fed[d$hut_f]))
    # entering: negative binomial 2, log mean lc - insecticide term
    v$mu_c0 <- normal(1.5, 2)
    v$sigma_c0 <- half_normal(2)
    v$z_c0 <- normal(0, 1, dim = d$NBK)
    # site and trial SDs ~ N+(0, 2^2) as total variance V ~ Gamma(1, 1/8) = Exp(1/8) and share s ~ Beta(1/2, 1/2)
    # (sigma^2 / 4 ~ chi^2_1), single-trial sites rotated
    v$V_c <- exponential(1 / 8)
    v$s_c <- beta(0.5, 0.5)
    v$z_cs_raw <- normal(0, 1, dim = d$S)
    v$z_ct_raw <- normal(0, 1, dim = d$T)
    sigma_cs <- sqrt(v$V_c * v$s_c)
    sigma_ct <- sqrt(v$V_c * (1 - v$s_c))
    zc <- rotate(v$z_cs_raw, v$z_ct_raw, v$s_c)
    v$lam_det <- lognormal(0, 1)
    v$lam_det_c <- lognormal(0, 1)
    v$zeta_dc_sh <- lognormal(-sh$log_zeta_dc, 0.5, dim = 2)
    zeta_dc <- exp(sh$log_zeta_dc) * v$zeta_dc_sh
    v$isp_det_sh <- half_normal(exp(-sh$log_isp_det))           # 1 / sqrt(phi_det), scaled
    isp_det <- exp(sh$log_isp_det) * v$isp_det_sh
    ad <- d$a_d
    jd <- trial[ad]
    ex_d <- v$lam_det * powz_log(log_pyr_part(v$lr_enter)[ad], zeta_dc[1], treated[ad]) +
      v$lam_det_c * powz_log(log_Hc[ad], zeta_dc[2], t3[ad])
    lc_d <- v$mu_c0 + v$sigma_c0 * v$z_c0[d$blk_d] + d$off_d + sigma_cs * zc$site[d$site_t[jd]] +
      sigma_ct * zc$trial[jd]
    distribution(d$y_d) <- negbinomial2_log(lc_d - ex_d, 1 / isp_det^2)
  }

  # traced with the variables: Stan's parameters that are transforms of the sampled ones
  derived <- list(sigma_0 = sigma_0, sigma_eps0 = sigma_eps0, sigma_x = sigma_x, sigma_epsx = sigma_epsx, rho_h = rho_h,
                  alpha = alpha)
  if (k_form == "spline") derived$tau_s <- tau_s
  if (k_form == "spline") derived$c_spl <- c_spl
  if (pbo_arms) derived$phi_E <- phi_E
  if (joint) derived <- c(derived, list(rho_fed = ilogit(logit_rho_fed), zeta_dc = zeta_dc, isp_det = isp_det, sigma_0f = sigma_0f, sigma_eps0f = sigma_eps0f,
                                         sigma_cs = sigma_cs, sigma_ct = sigma_ct))
  traced <- c(v, derived)
  target_env <- list2env(traced, parent = environment())
  greta_model <- do.call("model", lapply(names(traced), as.name), envir = target_env)
  list(model = greta_model, variables = v, derived = derived, k = k, L72 = L72, lf = lf, rho_h = rho_h)
}

# ==== the hut arms' log-likelihood in R (joint_cond.stan's arm_ll, dm = 1), for the stepping stones ====

# beta-binomial log pmf with joint_cond.stan's clamp and binomial limit (vectorised)
bb_lpmf_r <- function(x, n, p, rho) {
  q <- pmin(pmax(p, p_floor), 1 - p_floor)
  phi <- (1 - rho) / rho
  ifelse(rho < binomial_limit_rho, dbinom(x, n, q, log = TRUE),
         lchoose(n, x) + lbeta(x + q * phi, n - x + (1 - q) * phi) - lbeta(q * phi, (1 - q) * phi))
}

# total log-likelihood of the hut arms at each draw: L72, lf matrices (draws x arms), rho_h a vector
hut_loglik <- function(d, L72, lf, rho_h) {
  draws <- nrow(L72)
  rep_arm <- function(x) matrix(x, draws, length(x), byrow = TRUE)
  n <- rep_arm(d$n_a); x24 <- rep_arm(d$x24); x72 <- rep_arm(d$x72)
  rho <- matrix(rho_h, draws, ncol(L72))
  f <- plogis(lf)
  m72 <- -expm1(-L72)
  rho_c <- 1 / (1 + (1 - rho) / rho * m72)
  both <- rep_arm(d$has24 == 1 & d$has72 == 1)
  only24 <- rep_arm(d$has24 == 1 & d$has72 == 0)
  # (each ifelse() evaluates every arm in both branches; the unused branch's NaNs, at arms without those counts,
  # are dropped)
  ll <- suppressWarnings(ifelse(only24, bb_lpmf_r(x24, n, 1 - f * m72, rho), bb_lpmf_r(x72, n, exp(-L72), rho)))
  ll <- ll + suppressWarnings(ifelse(both, bb_lpmf_r(n - x24, n - x72, f, rho_c), 0))
  rowSums(ll)
}
