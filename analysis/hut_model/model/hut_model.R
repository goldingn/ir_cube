# The hut-trial model in greta: hut mortality, blood feeding and entry, and the bioassays of the local mosquitoes
# (doc/supp_hut_trial_model.md; the k forms: doc/supp_k_form_comparison.md). For a model data list d of
# data/build_model_data.R (fields: data/FIELDS.md):
#   m <- hut_model(d)               m$model the greta model; m$draws the greta arrays a fit saves; m$likelihood the
#                                   quantities of the hut-trial likelihood (R/loglik.R)
#   m <- hut_model(d, weight = t)   every hut-trial likelihood to the power t (a stepping-stone rung)
# The k form is d$k_form (k_forms, in that order). Feeding and entry are in the model when d has their counts (the
# final fit); the k-form fits have none.
#
# Free state. Positive parameters are sampled on the log scale and (0, 1) parameters on the logit scale; rho_h and
# rho_fed as their logits, with logit-normal priors. The site and trial SDs of the background, exposure, feeding and
# entry are sampled as total variance V and share s, with the effects of a site with one trial rotated so that one
# coordinate carries their identified sum (site_trial_effects()); the spline through its 4th coefficient. A few free
# coordinates are sampled about centres near the posterior (free_centres). None of these changes the model.

source(file.path(HUT, "model/greta_extensions.R"))

k_forms <- c("spline", "linear", "churcher_fixed", "churcher_refit", "nash_logistic")

# Centres of free coordinates: values near the posterior, chosen to speed up warm-up (greta's sampler starts near 0 on
# the free scale and adapts its mass matrix from all of warm-up); they do not change the model. By fit: the final
# model, and each k-form fit.
free_centres <- list(
  final = list(alpha = -2.36, logit_rho_h = -3.66, log_tau_s = -1.06, logit_rho_fed = c(-3.36, -4.19),
               log_isp_det = -1.28, log_zeta_dc = c(-0.84, -0.31)),
  spline = list(alpha = -2.42, logit_rho_h = -3.55, log_tau_s = -0.93),
  linear = list(alpha = -2.44, logit_rho_h = -3.55),
  churcher_fixed = list(alpha = -2.33, logit_rho_h = -3.24),
  churcher_refit = list(alpha = -2.39, logit_rho_h = -3.40),
  nash_logistic = list(alpha = -2.39, logit_rho_h = -3.40))

# a half-normal prior, N+(0, sd^2)
half_normal <- function(sd, dim = 1) normal(0, sd, truncation = c(0, Inf), dim = dim)

# 2^(-age / half_life)
decay <- function(age, half_life) exp(-log(2) * age / half_life)

# max(x, 0), elementwise: exactly 0 where x <= 0 (greta has no pmax)
positive_part <- function(x) (x + abs(x)) / 2

# -log(1 - inv_logit(x)), the hazard of a probability given on the logit scale, as softplus: finite where the
# probability rounds to 1 (at the extremes of the Churcher and Nash forms' priors, which the stepping stones reach)
hazard_of_logit <- function(x) log1pe(x)

# x^g for x >= 0, with 0 where `positive` (data, 0 or 1) is 0, from log x: x^g at a hazard that underflows to 0 has an
# infinite gradient in x. Where positive is 0, log x is replaced by -1e4 before the exponential, so x^g underflows to 0
power_of_log <- function(log_x, g, positive) exp(g * (positive * log_x - (1 - positive) * 1e4))

# Site and trial effects with SDs sigma_site, sigma_trial ~ N+(0, sd^2), sampled as total variance
# V = sigma_site^2 + sigma_trial^2 ~ Exp(1 / (2 sd^2)) and share s = sigma_site^2 / V ~ Beta(1/2, 1/2) (the same
# prior), and standard normal raw effects. At a site with one trial only the sum of its site and trial effects is
# identified: there (z_site, z_trial) is the rotation of the raw pair by the angle of (sigma_site, sigma_trial), so the
# first raw coordinate carries the sum, sigma_site z_site + sigma_trial z_trial = sqrt(V) raw_site.
site_trial_effects <- function(d, sd) {
  V <- exponential(1 / (2 * sd^2))
  s <- beta(0.5, 0.5)
  raw_site <- normal(0, 1, dim = d$S)
  raw_trial <- normal(0, 1, dim = d$T)
  single <- as.numeric(tabulate(d$site_t, d$S) == 1)      # by site
  single_t <- single[d$site_t]                             # by trial
  first_trial <- match(seq_len(d$S), d$site_t)
  z_site <- (1 - single) * raw_site + single * (sqrt(s) * raw_site + sqrt(1 - s) * raw_trial[first_trial])
  z_trial <- (1 - single_t) * raw_trial + single_t * (sqrt(1 - s) * raw_site[d$site_t] - sqrt(s) * raw_trial)
  list(V = V, s = s, raw_site = raw_site, raw_trial = raw_trial, sigma_site = sqrt(V * s),
       sigma_trial = sqrt(V * (1 - s)), z_site = z_site, z_trial = z_trial)
}

# greta's model() names its traced arrays by the expressions in its call, so it is called with one name per array
model_of <- function(arrays) eval(as.call(c(quote(greta::model), lapply(names(arrays), as.name))), arrays)

hut_model <- function(d, weight = 1) {
  k_form <- k_forms[d$k_form]
  scaled <- k_form %in% c("spline", "linear")   # resistance scaling, product effects and chlorfenapyr hazard
  joint <- d$NF > 0                              # feeding and entry
  stopifnot(!joint || scaled, all(d$age_a[d$type_a == 0] == 0))
  centre <- modifyList(list(alpha = 0, logit_rho_h = 0, log_tau_s = 0, logit_rho_fed = c(0, 0), log_isp_det = 0,
                            log_zeta_dc = c(0, 0)),
                       free_centres[[if (joint) "final" else k_form]])

  # ---- bioassay mortality ----
  # site trajectory u_s(y) = mu_r + (beta_r + b_s) (y - 2015) / 10 + a_s, region r of the site (the mean of the regions
  # for unlocated sites; a_s = 0 and b_s = 0 where free_a, free_b are 0); u logit survival of a population and
  # pyrethroid, k = 1 - inv_logit(u)
  mu <- normal(0, 2, dim = d$R)
  beta <- normal(0, 2, dim = d$R)
  m_free <- normal(0, 1, dim = d$I - 1)
  m <- zeros(d$I)                                # pyrethroid offsets, 0 for the reference
  m[-d$ref_i] <- m_free
  sigma_a <- half_normal(1)
  sigma_g <- half_normal(2)
  sigma_d <- half_normal(1)
  sigma_c <- half_normal(1)
  z_a <- normal(0, 1, dim = d$S)
  z_b <- normal(0, 1, dim = d$S)
  z_d <- normal(0, 1, dim = d$NLOC)
  z_c <- normal(0, 1, dim = d$P)
  region <- t(sapply(d$r_s, function(r) if (r > 0) as.numeric(seq_len(d$R) == r) else rep(1 / d$R, d$R)))
  lev_s <- region %*% mu + sigma_a * z_a * d$free_a
  slope_s <- region %*% beta + sigma_g * z_b * d$free_b
  site_l <- d$site_p[d$pop_l]
  u_lat <- lev_s[site_l] + m[d$pyr_l] + slope_s[site_l] * d$year_p[d$pop_l] + sigma_c * z_c[d$pop_l]
  k <- ilogit(-u_lat)
  bioassay_survivors <- d$X_b
  distribution(bioassay_survivors) <- beta_binomial_icc(d$N_b, ilogit(u_lat[d$lat_b]), d$rho_b)
  # nearby bioassays: the mean trajectory of the site group, and a grid-cell effect
  eta_n <- (d$W_g %*% lev_s)[d$grp_n] + m[d$pyr_n] + (d$W_g %*% slope_s)[d$grp_n] * d$t_n + sigma_d * z_d[d$loc_n]
  nearby_survivors <- d$X_n
  distribution(nearby_survivors) <- beta_binomial_icc(d$N_n, ilogit(eta_n), d$rho_n)

  # ---- the arms: background hazard and exposure ----
  trial <- d$trial_a
  site <- d$site_t[trial]
  era <- d$era_t[trial]
  east <- d$east_s[site]
  funestus <- d$fun_t[trial]
  age <- d$age_a
  type <- d$type_a
  is_type <- function(t) as.numeric(type == t)
  treated <- as.numeric(type > 0)
  ka <- k[pmax(d$lat_a, 1)]                      # the arm's k (untreated arms: a placeholder, multiplied by 0)
  alpha_free <- normal(-2.8 - centre$alpha, 1.5)
  alpha <- centre$alpha + alpha_free             # log background hazard to 72 h
  background_re <- site_trial_effects(d, sd = 1)
  background <- exp(alpha + background_re$sigma_site * background_re$z_site[site] +
                      background_re$sigma_trial * background_re$z_trial[trial])
  exposure_re <- site_trial_effects(d, sd = 1)
  mu_x <- normal(0, 1)
  log_exposure <- exposure_re$sigma_site * exposure_re$z_site[site] + exposure_re$sigma_trial * exposure_re$z_trial[trial] +
    mu_x * era
  T_half <- lognormal(log(3), 1.5, dim = 3)      # half-lives (years): pyrethroid, PBO, chlorfenapyr
  phi <- uniform(0, 1)                           # PBO share, West and Central Africa
  delta_E <- normal(0, 0.5)                      # East African deviation of logit phi
  phi_E <- ilogit(log(phi / (1 - phi)) + delta_E)
  ell_B <- lognormal(0, 0.5)                     # pyrethroid level of PBO nets relative to pyrethroid-only nets
  parameters <- list(mu = mu, beta = beta, m_free = m_free, sigma_a = sigma_a, sigma_g = sigma_g, sigma_d = sigma_d,
                     sigma_c = sigma_c, z_a = z_a, z_b = z_b, z_d = z_d, z_c = z_c, alpha_free = alpha_free,
                     V_0 = background_re$V, s_0 = background_re$s, z_r0_raw = background_re$raw_site,
                     z_eps0_raw = background_re$raw_trial, V_x = exposure_re$V, s_x = exposure_re$s,
                     z_rx_raw = exposure_re$raw_site, z_epsx_raw = exposure_re$raw_trial, mu_x = mu_x, T_half = T_half,
                     phi = phi, delta_E = delta_E, ell_B = ell_B)
  saved <- list()                                # derived quantities a fit saves

  # ---- net hazards ----
  if (scaled) {
    # k form g(k): log g(k) and log g(1)
    if (k_form == "spline") {
      # coefficients c_1 + tau_s (0, cumulative increments), increments dz ~ N+(0, 1); sampled through c_4, whose
      # prior given the increments is c_1's, N(c1_mean, 1.5^2), shifted
      tau_s_free <- half_normal(exp(-centre$log_tau_s))
      tau_s <- exp(centre$log_tau_s) * tau_s_free
      dz_s <- half_normal(1, dim = d$NBS - 1)
      c_anc_s <- normal(d$c1_mean + tau_s * sum(dz_s[1:3]), 1.5)
      c1_s <- c_anc_s - tau_s * sum(dz_s[1:3])
      c_spl <- c(c1_s, c1_s + cumsum(tau_s * dz_s))
      log_g <- (bspline_basis(k, d$knots_s, d$NBS) %*% c_spl)[pmax(d$lat_a, 1)]
      log_g1 <- c_spl[d$NBS]
      parameters <- c(parameters, list(c_anc_s = c_anc_s, dz_s = dz_s, tau_s_free = tau_s_free))
      saved <- c(saved, list(c1_s = c1_s, tau_s = tau_s, c_spl = c_spl))
    } else {
      eta0 <- half_normal(1.5)                   # pyrethroid hazard of an unused net at k = 0
      eta1 <- half_normal(1.5)                   # its gain from k = 0 to k = 1
      log_g <- log(eta0 + eta1 * ka)
      log_g1 <- log(eta0 + eta1)
      parameters <- c(parameters, list(eta0 = eta0, eta1 = eta1))
    }
    g1 <- exp(log_g1)
    # resistance scaling psi: log psi = lr_main effects of feeding or entry (outcome o = 2, 3), East and An. funestus;
    # lrc, log psi by cell 1 + 4 (o - 1) + 2 East + funestus
    lr_main <- normal(0, 0.5, dim = 4)           # feeding, entry, East, An. funestus
    cells <- expand.grid(funestus = 0:1, east = 0:1, outcome = 1:3)
    lrc <- cbind(cells$outcome == 2, cells$outcome == 3, cells$east, cells$funestus) %*% lr_main
    # log g(1) R_o(k) = log g(k) + (psi - 1) (log g(k) - log g(1)), with outcome o's psi
    log_g_scaled <- function(o) log_g + expm1(lrc[1 + 4 * (o - 1) + 2 * east + funestus]) * (log_g - log_g1)
    eta_chl <- half_normal(1.5)                  # chlorfenapyr hazard of an unused net
    sigma_nu <- half_normal(0.5)
    z_nu <- normal(0, 1, dim = d$NP)
    log_product <- sigma_nu * z_nu[pmax(d$prod_a, 1)]
    phi_a <- ilogit(log(phi / (1 - phi)) + delta_E * east)
    chl <- eta_chl * decay(age, T_half[3])
    # the net hazard with outcome o's resistance scaling: pyrethroid g(1) R_o(k), decaying at T_pyr; PBO restoring a
    # share phi of the hazard lost to resistance, decaying at T_PBO; chlorfenapyr
    net_hazard <- function(o) {
      g_r <- exp(log_g_scaled(o))
      pyr <- g_r * decay(age, T_half[1])
      pbo <- phi_a * (g1 - g_r) * decay(age, T_half[2])
      exp(log_exposure + log_product) * (is_type(1) * pyr + is_type(2) * (ell_B * pyr + pbo) + is_type(3) * (pyr + chl))
    }
    Hn <- net_hazard(1)
    Hf <- net_hazard(2)
    Hd <- net_hazard(3)
    Hc <- exp(log_exposure + log_product) * is_type(3) * chl
    L72 <- background + Hn
    parameters <- c(parameters, list(lr_main = lr_main, eta_chl = eta_chl, sigma_nu = sigma_nu, z_nu = z_nu))
    saved <- c(saved, list(eta_chl = eta_chl, sigma_nu = sigma_nu, z_nu = z_nu, lr_main = lr_main, lrc = lrc))
  } else {
    # Churcher et al. (2024): pyrethroid-only hut mortality P(k) = 1 / (1 + (k / b)^-a), its logit a (log k - log b);
    # Nash et al. (2021): logit P(k) = beta_N (k - alpha_N). Dual-AI hut mortality inv_logit(alpha_1 + alpha_2 P(k))
    if (k_form == "churcher_fixed") {
      logit_P <- d$chf_v[1] * (log(ka) - log(d$chf_v[2]))
      alpha_1 <- d$chf_v[3]
      alpha_2 <- d$chf_v[4]
    } else {
      chf_al1 <- normal(0, 10)                   # the dual-AI logistic: our priors, N(0, 10^2)
      chf_al2 <- normal(0, 10)
      alpha_1 <- chf_al1
      alpha_2 <- chf_al2
      parameters <- c(parameters, list(chf_al1 = chf_al1, chf_al2 = chf_al2))
      if (k_form == "churcher_refit") {
        chf_a <- half_normal(2)                  # Churcher et al.'s priors
        chf_b <- cauchy(0, 1, truncation = c(0, Inf))
        logit_P <- chf_a * (log(ka) - log(chf_b))
        parameters <- c(parameters, list(chf_a = chf_a, chf_b = chf_b))
      } else {
        nash_beta <- cauchy(0, 1, truncation = c(0, Inf))   # Nash et al.'s priors
        nash_alpha <- normal(0, 2)
        logit_P <- nash_beta * (ka - nash_alpha)
        parameters <- c(parameters, list(nash_beta = nash_beta, nash_alpha = nash_alpha))
      }
    }
    H_P <- hazard_of_logit(logit_P)
    H_D <- hazard_of_logit(alpha_1 + alpha_2 * ilogit(logit_P))
    # pyrethroid-only nets H_P, PBO nets ell_B H_P, dual-AI nets min(H_P, H_D), decaying at T_pyr, and the rest of the
    # dual-AI hazard, max(H_D - H_P, 0), at T_chl (exactly 0 where H_D <= H_P, so no hazard is negative). The curves
    # are total hut mortality: treated arms have no background hazard
    H_rest <- positive_part(H_D - H_P)
    pyr <- (is_type(1) * H_P + is_type(2) * ell_B * H_P + is_type(3) * (H_D - H_rest)) * decay(age, T_half[1])
    chl <- is_type(3) * H_rest * decay(age, T_half[3])
    Hn <- exp(log_exposure) * (pyr + chl)
    Hc <- exp(log_exposure) * chl
    Hf <- Hn
    Hd <- Hn
    L72 <- (1 - treated) * background + Hn
  }

  # ---- mortality: 24 h share and counts ----
  # 24 h deaths a share f of the 72 h deaths, logit f by net type, trial, era and net age
  beta_f <- normal(1.5, 1, dim = 4)              # untreated, pyrethroid-only, PBO, dual-AI
  gamma_f <- normal(0, 1, dim = 3)               # per year of use, treated types
  sigma_f <- half_normal(1)
  z_f <- normal(0, 1, dim = d$T)
  mu_f <- normal(0, 1)
  lf <- beta_f[type + 1] + sigma_f * z_f[trial] + mu_f * era + gamma_f[pmax(type, 1)] * age
  f <- ilogit(lf)
  logit_rho_h_free <- normal(qlogis(0.15) - centre$logit_rho_h, 1)
  rho_h <- ilogit(centre$logit_rho_h + logit_rho_h_free)
  m72 <- -expm1(-L72)
  # counts (dead by 24 h, dead 24-72 h, alive at 72 h) Dirichlet-multinomial with concentration (1 - rho_h) / rho_h:
  # survivors to 72 h, then the 24 h deaths among the 72 h deaths, whose intra-class correlation is
  # 1 / (1 + m72 (1 - rho_h) / rho_h); arms with 24 h counts only, survivors to 24 h. PBO arms carry no likelihood in
  # fits without pbo_likelihood
  in_likelihood <- d$type_a != 2 | d$pbo_likelihood == 1
  has72 <- which(in_likelihood & d$has72 == 1)
  both <- which(in_likelihood & d$has24 == 1 & d$has72 == 1 & d$n_a > d$x72)
  only24 <- which(in_likelihood & d$has24 == 1 & d$has72 == 0)
  survivors_72 <- d$x72[has72]
  distribution(survivors_72) <- beta_binomial_icc(d$n_a[has72], exp(-L72[has72]), rho_h, weight)
  dead_24 <- d$n_a[both] - d$x24[both]
  distribution(dead_24) <- beta_binomial_icc(d$n_a[both] - d$x72[both], f[both],
                                             1 / (1 + m72[both] * (1 - rho_h) / rho_h), weight)
  survivors_24 <- d$x24[only24]
  distribution(survivors_24) <- beta_binomial_icc(d$n_a[only24], 1 - f[only24] * m72[only24], rho_h, weight)
  parameters <- c(parameters, list(beta_f = beta_f, gamma_f = gamma_f, sigma_f = sigma_f, z_f = z_f, mu_f = mu_f,
                                   logit_rho_h_free = logit_rho_h_free))
  likelihood <- list(L72 = L72, lf = lf, rho_h = rho_h)

  # ---- feeding and entry ----
  if (joint) {
    # log of the net hazard less its chlorfenapyr part (H_o - Hc), and of Hc, from their factors: the hazards can
    # underflow to 0 where their powers below need a finite log
    log_Hc <- log_exposure + log_product + log(eta_chl) - log(2) * age / T_half[3]
    log_pyr_part <- function(o) {
      log_pyr <- log_g_scaled(o) - log(2) * age / T_half[1]
      # PBO nets: log(ell_B pyr + pbo); log 1 at other arms, so that its unused value stays finite
      log_pbo_net <- log(is_type(2) * (ell_B * exp(log_pyr) + phi_a * (g1 - exp(log_g_scaled(o))) *
                                         decay(age, T_half[2])) + (1 - is_type(2)))
      log_exposure + log_product + (1 - is_type(2)) * log_pyr + is_type(2) * log_pbo_net
    }
    # feeding: P(fed) = exp(-(baseline hazard + insecticide term)), baseline by hut design with site and trial effects;
    # insecticide term lam_fed X^zeta_fc[1] + lam_fed_c Hc^zeta_fc[2], X = H_feed - Hc
    alpha_f <- normal(log(0.7), 1, dim = d$NH)
    feed_re <- site_trial_effects(d, sd = 1)
    lam_fed <- lognormal(0, 1)
    lam_fed_c <- lognormal(0, 1)
    zeta_fc <- lognormal(0, 0.5, dim = 2)
    logit_rho_fed_free <- normal(qlogis(0.15) - centre$logit_rho_fed, 1, dim = d$NH)
    rho_fed <- ilogit(centre$logit_rho_fed + logit_rho_fed_free)
    af <- d$a_f
    insecticide_f <- lam_fed * power_of_log(log_pyr_part(2)[af], zeta_fc[1], treated[af]) +
      lam_fed_c * power_of_log(log_Hc[af], zeta_fc[2], is_type(3)[af])
    baseline_f <- exp(alpha_f[d$hut_f] + feed_re$sigma_site * feed_re$z_site[site[af]] +
                        feed_re$sigma_trial * feed_re$z_trial[trial[af]])
    p_fed <- exp(-(baseline_f + insecticide_f))
    fed <- d$y_f
    distribution(fed) <- beta_binomial_icc(d$n_f, p_fed, rho_fed[d$hut_f], weight)
    # entry: negative binomial with log mean log c - lam_det X^zeta_dc[1] - lam_det_c Hc^zeta_dc[2], X = H_enter - Hc,
    # log c with block, site and trial effects and log hut-nights; size 1 / isp_det^2
    mu_c0 <- normal(1.5, 2)
    sigma_c0 <- half_normal(2)
    z_c0 <- normal(0, 1, dim = d$NBK)
    enter_re <- site_trial_effects(d, sd = 2)
    lam_det <- lognormal(0, 1)
    lam_det_c <- lognormal(0, 1)
    zeta_dc_free <- lognormal(-centre$log_zeta_dc, 0.5, dim = 2)
    zeta_dc <- exp(centre$log_zeta_dc) * zeta_dc_free
    isp_det_free <- half_normal(exp(-centre$log_isp_det))
    isp_det <- exp(centre$log_isp_det) * isp_det_free
    ad <- d$a_d
    insecticide_d <- lam_det * power_of_log(log_pyr_part(3)[ad], zeta_dc[1], treated[ad]) +
      lam_det_c * power_of_log(log_Hc[ad], zeta_dc[2], is_type(3)[ad])
    log_mean_d <- mu_c0 + sigma_c0 * z_c0[d$blk_d] + d$off_d + enter_re$sigma_site * enter_re$z_site[site[ad]] +
      enter_re$sigma_trial * enter_re$z_trial[trial[ad]] - insecticide_d
    entered <- d$y_d
    distribution(entered) <- negative_binomial_log(log_mean_d, 1 / isp_det^2, weight)
    parameters <- c(parameters, list(alpha_f = alpha_f, V_0f = feed_re$V, s_0f = feed_re$s,
                                     z_r0f_raw = feed_re$raw_site, z_eps0f_raw = feed_re$raw_trial, lam_fed = lam_fed,
                                     lam_fed_c = lam_fed_c, zeta_fc = zeta_fc, logit_rho_fed_free = logit_rho_fed_free,
                                     mu_c0 = mu_c0, sigma_c0 = sigma_c0, z_c0 = z_c0, V_c = enter_re$V,
                                     s_c = enter_re$s, z_cs_raw = enter_re$raw_site, z_ct_raw = enter_re$raw_trial,
                                     lam_det = lam_det, lam_det_c = lam_det_c, zeta_dc_free = zeta_dc_free,
                                     isp_det_free = isp_det_free))
    saved <- c(saved, list(lam_fed = lam_fed, lam_fed_c = lam_fed_c, alpha_f = alpha_f, sigma_0f = feed_re$sigma_site,
                           sigma_eps0f = feed_re$sigma_trial, zeta_fc = zeta_fc, rho_fed = rho_fed, lam_det = lam_det,
                           lam_det_c = lam_det_c, zeta_dc = zeta_dc, mu_c0 = mu_c0, sigma_c0 = sigma_c0,
                           sigma_cs = enter_re$sigma_site, sigma_ct = enter_re$sigma_trial, isp_det = isp_det,
                           z_r0f = feed_re$z_site, z_eps0f = feed_re$z_trial, z_c0 = z_c0, z_cs = enter_re$z_site,
                           z_ct = enter_re$z_trial))
    likelihood <- c(likelihood, list(p_fed = p_fed, rho_fed = rho_fed, log_mean_d = log_mean_d, isp_det = isp_det))
  }

  # the form-specific parameters a fit saves as they are
  form_parameters <- intersect(c("eta0", "eta1", "chf_a", "chf_b", "chf_al1", "chf_al2", "nash_beta", "nash_alpha"),
                               names(parameters))
  draws <- c(list(mu = mu, beta = beta, m = m, sigma_a = sigma_a, sigma_g = sigma_g, sigma_d = sigma_d,
                  sigma_c = sigma_c, alpha = alpha, sigma_0 = background_re$sigma_site,
                  sigma_eps0 = background_re$sigma_trial, sigma_x = exposure_re$sigma_site,
                  sigma_epsx = exposure_re$sigma_trial, phi = phi, ell_B = ell_B, T_half = T_half, rho_h = rho_h,
                  phi_E = phi_E, beta_f = beta_f, gamma_f = gamma_f, sigma_f = sigma_f, mu_x = mu_x, mu_f = mu_f,
                  delta_E = delta_E),
             parameters[form_parameters], saved,
             list(k = k, lev_s = lev_s, slope_s = slope_s, z_c = z_c, z_r0 = background_re$z_site,
                  z_rx = exposure_re$z_site, z_eps0 = background_re$z_trial, z_epsx = exposure_re$z_trial, z_f = z_f,
                  L72 = L72, lf = lf, Hn = Hn, Hc = Hc, Hf = Hf, Hd = Hd))
  list(model = model_of(parameters), parameters = parameters, draws = draws, likelihood = likelihood)
}
