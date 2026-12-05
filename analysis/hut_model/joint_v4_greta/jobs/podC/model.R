# joint_v4 in greta: the main fit of ../joint_v4/joint_v4.stan (pbo free, dual free, psi0 free, theta_scale_dual 1.5,
# gamma = 1, all data including PBO arms), with the same likelihood, priors and constraints. Notation as
# ../joint_v4/joint_v4.stan and doc/supp_hut_trial_model.md (epi-impact branch). The data are the Stan data list
# (export_data.R -> data/stan_data_main.rds). Leaves out the Stan model's options (scenarios, churcher, concave,
# tempering). Needs greta >= 0.6 (the ir_cube repository's R/greta_setup.R, start_greta()).
#
# Free state: greta, like Stan, samples positive parameters on the log scale and (0, 1) parameters on the logit
# scale, so the sampled coordinates are Stan's. rho_h is sampled as logit_rho_h ~ N(logit 0.15, 1), which is
# Stan's logit-normal prior with its Jacobian.
#
# The likelihood is in five terms, each its own distribution(): the bioassays, and the hut arms of each net type
# (untreated, pyrethroid-only, PBO, dual-AI), so that a term can be given a weight (stepping-stone tempering, as
# joint_v4.stan's temper_pyr, temper_pbo, temper_dual) or data added to the bioassays (nearby bioassays) without
# touching the rest.

# a half-normal prior, N+(0, sd^2)
half_normal <- function(sd, dim = 1) {
  normal(0, sd, truncation = c(0, Inf), dim = dim)
}

# ==== the beta-binomial, with joint_v4.stan's binomial limit ====

# below this intra-class correlation, the beta-binomial is replaced by its binomial limit (joint_v4.stan's bb_lpmf)
binomial_limit_rho <- 1e-8
# survival probabilities are clamped to [p_floor, 1 - p_floor] (joint_v4.stan's bb_lpmf)
p_floor <- 1e-12

# Survivors of `size` mosquitoes, beta-binomial with mean p and intra-class correlation rho: the ir_cube
# repository's betabinomial_p_rho() (R/functions.R), with joint_v4.stan's bb_lpmf's binomial limit and clamp. As in
# betabinomial_p_rho(), the shapes are a = p (1 / rho - 1) and b = a (1 - p) / p, and the log density is greta's own
# beta_binomial()'s, lchoose + lbeta(x + a, size - x + b) - lbeta(a, b). As rho -> 0 the lbeta terms grow like
# 1 / rho and cancel; greta computes lbeta as lgamma(a) + lgamma(b) - lgamma(a + b), which loses precision as rho
# falls (check_bb_numerics.R: under 1e-6 nats down to rho = 1e-8, 1 nat at 1e-14). So, as in Stan, below rho = 1e-8
# the binomial limit is used, and p is clamped to [1e-12, 1 - 1e-12] (so that a and b stay positive).
# betabinomial_p_rho() itself cannot do this: it returns greta's beta_binomial(), and the switch is on the value of
# rho, a parameter for the huts, so it must be made inside TensorFlow (tf$where). This is therefore a greta
# distribution of its own, which calls greta's beta_binomial log density. Where the binomial is used, the
# beta-binomial branch is evaluated at a safe rho (0.5), so that its gradient, which tf$where multiplies by zero, is
# finite. greta has no public interface for new distributions, so this uses its internal constructors
# (greta::.internals), as spatial_ir_surveillance's beta_binomial_log() does. A weight on the log density (for
# stepping stones) would be one more parameter, multiplying log_prob.
betabinomial_p_rho_limit <- function(size, p, rho, dim = NULL) {
  greta::.internals$nodes$constructors$distrib("betabinomial_p_rho_limit", size, p, rho, dim)
}

betabinomial_p_rho_limit_distribution <- R6::R6Class(
  "betabinomial_p_rho_limit_distribution",
  inherit = greta::.internals$nodes$node_classes$distribution_node,
  public = list(
    initialize = function(size, p, rho, dim) {
      as_greta_array <- greta::.internals$greta_arrays$as.greta_array
      size <- as_greta_array(size)
      p <- as_greta_array(p)
      rho <- as_greta_array(rho)
      dim <- greta::.internals$checks$check_dims(size, p, rho, target_dim = dim)
      super$initialize("betabinomial_p_rho_limit", dim, discrete = TRUE)
      self$add_parameter(size, "size")
      self$add_parameter(p, "p")
      self$add_parameter(rho, "rho")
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
      log_prob <- function(x) {
        binomial <- greta::.internals$tensors$tf_lchoose(size, x) + x * tf$math$log(p) +
          (size - x) * tf$math$log1p(-p)
        tf$where(small, binomial, beta_binomial$log_prob(x))
      }
      # a beta, then a binomial (the binomial alone in the limit)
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

# ==== the model ====

# The likelihood of the hut arms `arms` (indices into the Stan data d), from their cumulative hazards to 24 and 72 h
# (greta arrays over all arms): an arm with both timepoints enters as its 24 h survivors and, of those, its 72 h
# survivors (joint_v4.stan's arm_ll). Returns the survivors (a data greta array), whose distribution is set.
hut_likelihood <- function(d, arms, L24, L72, rho_h) {
  i24 <- arms[d$has24[arms] == 1]
  both <- arms[d$has24[arms] == 1 & d$has72[arms] == 1]
  i72 <- arms[d$has24[arms] == 0 & d$has72[arms] == 1]
  log_survival <- c(-L24[i24], -(L72[both] - L24[both]), -L72[i72])
  survivors <- as_data(c(d$x24[i24], d$x72[both], d$x72[i72]))
  size <- c(d$n_a[i24], d$x24[both], d$n_a[i72])
  distribution(survivors) <- betabinomial_p_rho_limit(size, exp(log_survival), rho_h)
  survivors
}

# The greta model of the Stan data list d. Returns the model, its sampled variables (by name, in `variables`) and the
# latent k and the arms' cumulative hazards L24, L72 (greta arrays, for checks). `centre` lists reparameterisations
# for sampler tuning; each leaves the model exactly the same (the same joint prior of the model's parameters):
#   "pyrethroid_means"  hierarchical centring (Gelfand, Sahu and Carlin 1995) of the pyrethroids' means: sample
#                       M_i = mu_bar + m_i ~ N(mu_bar, 1) in place of m_i ~ N(0, 1); m_i = M_i - mu_bar
#   "background_sites"  the sites' log background hazards centred: r_0[s] = alpha + r^0_s ~ N(alpha, sigma_0^2), in
#                       place of alpha + sigma_0 z_r0[s]
#   "bioassay_sites"    the bioassay site effects centred: r_b[s] ~ N(0, sigma_b^2), in place of sigma_b z_rb[s]
#   "exposure_trials"   the trials' exposure effects centred: eps_x[j] ~ N(0, sigma_epsx^2), in place of
#                       sigma_epsx z_epsx[j]
#   "abs_scales"        the half-normal parameters whose posteriors reach zero (sigma_c, sigma_0, sigma_eps0,
#                       sigma_x, sigma_xi, psi0, theta) as |s|, s ~ N(0, sd^2), which is N+(0, sd^2), in place of
#                       greta's log-scale positive variable
build_joint_v4 <- function(d, centre = character(0)) {
  stopifnot(all(centre %in% c("pyrethroid_means", "background_sites", "bioassay_sites", "exposure_trials",
                              "abs_scales")))
  stopifnot(d$psi0_free == 1, all(d$theta_free == 1), all(d$lambda_free == 1), d$concave == 0, d$churcher == 0,
            d$temper_pyr == 1, d$temper_pbo == 1, d$temper_dual == 1)
  sampled <- list()   # the variables greta samples, by name
  # a parameter with a half-normal prior N+(0, sd^2): log scale, or |s| with "abs_scales"
  abs_names <- if ("abs_scales" %in% centre) c("sigma_c", "sigma_0", "sigma_eps0", "sigma_x", "sigma_xi", "psi0",
                                               "theta") else character(0)
  positive <- function(name, sd, dim = 1) {
    if (name %in% abs_names) {
      s <- normal(0, sd, dim = dim)
      sampled[[paste0("s_", name)]] <<- s
      abs(s)
    } else {
      x <- half_normal(sd, dim)
      sampled[[name]] <<- x
      x
    }
  }

  # priors
  mu_bar <- sampled$mu_bar <- normal(0, 2)
  if ("pyrethroid_means" %in% centre) {
    pyrethroid_mean <- sampled$pyrethroid_mean <- normal(mu_bar, 1, dim = d$I)
    m <- pyrethroid_mean - mu_bar
  } else {
    m <- sampled$m <- normal(0, 1, dim = d$I)
  }
  beta_year <- sampled$beta_year <- normal(0, 2)
  sigma_c <- positive("sigma_c", 1)
  z_c <- sampled$z_c <- normal(0, 1, dim = d$P)
  sigma_b <- positive("sigma_b", 2)
  if ("bioassay_sites" %in% centre) {
    r_b <- sampled$r_b <- normal(0, sigma_b, dim = d$S)
  } else {
    r_b <- sigma_b * (sampled$z_rb <- normal(0, 1, dim = d$S))
  }
  alpha <- sampled$alpha <- normal(-2.8, 1.5)
  delta0 <- sampled$delta0 <- normal(2, 1.5, truncation = c(0, Inf))
  sigma_0 <- positive("sigma_0", 1)
  if ("background_sites" %in% centre) {
    r_0 <- sampled$r_0 <- normal(alpha, sigma_0, dim = d$S)    # alpha + r^0_s
  } else {
    r_0 <- alpha + sigma_0 * (sampled$z_r0 <- normal(0, 1, dim = d$S))
  }
  sigma_eps0 <- positive("sigma_eps0", 1)
  z_eps0 <- sampled$z_eps0 <- normal(0, 1, dim = d$T)
  sigma_x <- positive("sigma_x", 1)
  z_rx <- sampled$z_rx <- normal(0, 1, dim = d$S)
  sigma_epsx <- positive("sigma_epsx", 1)
  if ("exposure_trials" %in% centre) {
    eps_x <- sampled$eps_x <- normal(0, sigma_epsx, dim = d$T)
  } else {
    eps_x <- sigma_epsx * (sampled$z_epsx <- normal(0, 1, dim = d$T))
  }
  sigma_xi <- positive("sigma_xi", 1)
  z_xi <- sampled$z_xi <- normal(0, 1, dim = d$K)
  psi0 <- positive("psi0", 1.5)
  psi1 <- positive("psi1", 1.5)
  kappa <- positive("kappa", 1.5)
  theta <- positive("theta", d$theta_scale, dim = 2)                   # PBO, dual-AI
  lambda <- sampled$lambda <- uniform(0, 1, dim = 2)
  tau <- sampled$tau <- lognormal(log(2), 1, dim = 3)                  # pyrethroid, PBO, dual-AI
  logit_rho_h <- sampled$logit_rho_h <- normal(qlogis(0.15), 1)
  rho_h <- ilogit(logit_rho_h)

  # latent bioassay survival u and mortality k of each (population, pyrethroid)
  u <- mu_bar + m[d$pyr_l] + beta_year * d$year_p[d$pop_l] + sigma_c * z_c[d$pop_l]
  k <- ilogit(-u)

  # bioassays: logit q = u + r_b
  site_b <- d$site_p[d$pop_l[d$lat_b]]
  q_b <- ilogit(u[d$lat_b] + r_b[site_b])
  distribution(d$X_b) <- betabinomial_p_rho_limit(d$N_b, q_b, d$rho_b)

  # hut arms: background hazard to 24 h, then the insecticide pulse H of treated arms (H = 0 for untreated arms,
  # whose indices below are placeholders multiplied by 0)
  trial <- d$trial_a
  site <- d$site_t[trial]
  treated <- as.numeric(d$type_a > 0)
  second <- as.numeric(d$type_a > 1)           # PBO or dual-AI: a second ingredient
  dual <- as.numeric(d$type_a == 3)
  ingredient <- pmax(d$type_a - 1, 1)          # 1 PBO, 2 dual-AI
  bg <- exp(r_0[site] + sigma_eps0 * z_eps0[trial])
  g <- k[pmax(d$lat_a, 1)]
  hp <- psi0 + psi1 * g                         # pyrethroid hazard of an unused net
  decay <- function(tau_x) exp(-log(2) * d$age_a / tau_x)   # d_x(A) = 2^(-A / tau_x)
  ins <- decay(tau[1]) * hp +
    second * decay(tau[pmax(d$type_a, 2)]) * (theta[ingredient] + lambda[ingredient] * psi1 * (1 - g))
  log_E <- sigma_x * z_rx[site] + eps_x[trial] + dual * sigma_xi * z_xi[pmax(d$xi_a, 1)]
  H <- treated * exp(log_E) * ins
  # pulse H kills 1 - exp(-H) by 72 h, the share H / (H + kappa) of these by 24 h
  L24 <- bg - log1p(H / (H + kappa) * expm1(-H))
  L72 <- (1 + delta0) * bg + H

  # one likelihood term per net type: untreated, pyrethroid-only, PBO, dual-AI
  arms_of <- function(type) which(d$type_a == type)
  survivors_untreated <- hut_likelihood(d, arms_of(0), L24, L72, rho_h)
  survivors_pyrethroid <- hut_likelihood(d, arms_of(1), L24, L72, rho_h)
  survivors_pbo <- hut_likelihood(d, arms_of(2), L24, L72, rho_h)
  survivors_dual <- hut_likelihood(d, arms_of(3), L24, L72, rho_h)

  # traced: the sampled variables, and the model's parameters that are not sampled directly
  main <- list(mu_bar = mu_bar, m = m, beta_year = beta_year, sigma_c = sigma_c, sigma_b = sigma_b, alpha = alpha,
               delta0 = delta0, sigma_0 = sigma_0, sigma_eps0 = sigma_eps0, sigma_x = sigma_x,
               sigma_epsx = sigma_epsx, sigma_xi = sigma_xi, psi0 = psi0, psi1 = psi1, kappa = kappa,
               theta = theta, lambda = lambda, tau = tau, rho_h = rho_h)
  traced <- c(sampled, main[setdiff(names(main), names(sampled))])
  target_env <- list2env(traced, parent = environment())
  greta_model <- do.call("model", lapply(names(traced), as.name), envir = target_env)
  list(model = greta_model, variables = sampled, k = k, L24 = L24, L72 = L72)
}
