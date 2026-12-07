# The final hut model in R, for posterior predictive simulation. For one posterior draw: the distribution of every count
# given a set of random effects, either the draw's fitted ones or new ones (new sites, trials and experiment blocks
# drawn from their fitted distributions; site effects shared by the trials of a site), and a simulated dataset.
#   sim <- model_sim()   sim$check(c(1, 4000)) compares with the fit's saved quantities;
#   sim$dist(s, sim$re_fit(s)) / sim$dist(s, sim$re_new(s)); sim$simulate(q) -> list(d24, d2472, fed, ent);
#   sim$count_stats(d24, d72, fed, ent): the statistics the checks score
# Shared by the checks: the statistics of a count (hazard_stat(), share_stat(), entry_stat()), the simulation of
# mortality and feeding counts (r_mortality(), r_fed()), and summaries of PITs (pit_z(), ks_p()).
# The model: spline k form; resistance scaling of the pyrethroid terms by outcome (killing, feeding, entering), East
# Africa and An. funestus group, R_o = R^psi_o with log psi in lrc (index 1 + 4 (o - 1) + 2 East + funestus); PBO share
# phi (West and Central) and phi_E (East); the dual-AI net's pyrethroid with the pyrethroid-only net's hazard; feeding
# and entering hazards with separate powers on the
# pyrethroid and chlorfenapyr terms (zeta_fc, zeta_dc); exposure from site, trial, era and product effects;
# Dirichlet-multinomial mortality counts, beta-binomial feeding, negative binomial entering.
suppressMessages(library(tidyverse))
source(file.path(HUT, "R/spline.R")); source(file.path(HUT, "R/draws.R")); source(file.path(HUT, "R/loglik.R"))
# x^g for x >= 0, 0 where x is 0
powz <- function(x, g) ifelse(x > 0, pmax(x, 0)^g, 0)

# The statistics of the counts that the checks score, 0.5 added to each count so that they are finite at 0:
#   hazard_stat(x, n)       -log((x + 0.5) / (n + 1)): a hazard from the share x / n that escaped it (survivors for
#                           mortality, fed for feeding: P(fed) = exp(-hazard))
#   share_stat(d24, d2472)  log((d24 + 0.5) / (d2472 + 0.5)): the log odds of the 24 h share of the deaths by 72 h
#   entry_stat(y, off)      log(y + 0.5) - off: the log entry rate per hut-night (off: log hut-nights)
hazard_stat <- function(x, n) -log((x + 0.5) / (n + 1))
share_stat <- function(d24, d2472) log((d24 + 0.5) / (d2472 + 0.5))
entry_stat <- function(y, off) log(y + 0.5) - off

# Mortality counts of arms of n mosquitoes, one per element of f (24 h share of the deaths) and m72 (72 h mortality):
# Dirichlet-multinomial over (dead by 24 h, dead 24-72 h, alive at 72 h) with means (f m72, (1 - f) m72, 1 - m72) and
# concentration phih, as gamma draws normalised to the Dirichlet probabilities and the multinomial as two binomials. The
# gamma shapes and the denominator of the 24-72 h probability are floored at TINY, so that a zero mean gives zero deaths
# rather than NaN.
TINY <- 1e-300
r_mortality <- function(n, f, m72, phih) {
  pr <- cbind(f * m72, (1 - f) * m72, 1 - m72); k <- nrow(pr)
  g <- matrix(rgamma(3 * k, shape = pmax(phih * pr, TINY)), k); g <- g / rowSums(g)
  d24 <- rbinom(k, n, g[, 1])
  list(d24 = d24, d2472 = rbinom(k, n - d24, pmin(g[, 2] / pmax(g[, 2] + g[, 3], TINY), 1)))
}
# Fed counts of n mosquitoes, one per element of p: beta-binomial with mean p (clamped as lbb()) and concentration phi
r_fed <- function(n, p, phi) {
  p <- clamp_prob(p)
  rbinom(length(p), n, rbeta(length(p), p * phi, (1 - p) * phi))
}

# PITs as normal scores, the PITs clamped to [5e-4, 1 - 5e-4] so that a PIT of 0 or 1 scores about -/+3.3, not
# -/+Inf; and the Kolmogorov-Smirnov p-value of PITs against the uniform
pit_z <- function(u) qnorm(pmin(pmax(u, 5e-4), 1 - 5e-4))
ks_p <- function(u) suppressWarnings(ks.test(u, "punif")$p.value)
model_sim <- function(fit = FIT) {
  D <- read_draws(fit)
  sd <- readRDS(file.path(HUT_OUT, "model_data", paste0(fit, ".rds")))
  dr <- function(nm, s) { x <- D[[nm]]; if (is.matrix(x)) x[s, ] else x[s] }
  A <- sd$A; ty <- sd$type_a; tr <- sd$trial_a; si <- sd$site_t[tr]; ea <- sd$east_s[si]; era <- sd$era_t[tr]; age <- sd$age_a
  af <- sd$a_f; ad <- sd$a_d
  # random effects of every arm / observation, on the scale they enter: lx exposure (site + trial), lnu product, re0
  # mortality background, ref 24 h share, re0f feeding baseline, recd entering (block + site + trial)
  re_from <- function(s, z) {
    list(lx = dr("sigma_x", s) * z$z_rx[si] + dr("sigma_epsx", s) * z$z_epsx[tr],
         lnu = dr("sigma_nu", s) * c(0, dr("z_nu", s))[sd$prod_a + 1],
         re0 = dr("sigma_0", s) * z$z_r0[si] + dr("sigma_eps0", s) * z$z_eps0[tr], ref = dr("sigma_f", s) * z$z_f[tr],
         re0f = dr("sigma_0f", s) * z$z_r0f[sd$site_t[tr[af]]] + dr("sigma_eps0f", s) * z$z_eps0f[tr[af]],
         recd = dr("sigma_c0", s) * z$z_c0[sd$blk_d] + dr("sigma_cs", s) * z$z_cs[sd$site_t[tr[ad]]] + dr("sigma_ct", s) * z$z_ct[tr[ad]])
  }
  # the draw's fitted standardised effects, or new ones (by site, trial or block; drawn in this order)
  re_fit <- function(s) {
    re_from(s, sapply(c("z_rx", "z_epsx", "z_r0", "z_eps0", "z_f", "z_r0f", "z_eps0f", "z_c0", "z_cs", "z_ct"), dr, s = s,
                      simplify = FALSE))
  }
  re_new <- function(s) {
    S <- sd$S; T <- sd$T
    re_from(s, list(z_rx = rnorm(S), z_epsx = rnorm(T), z_r0 = rnorm(S), z_eps0 = rnorm(T), z_f = rnorm(T),
                    z_r0f = rnorm(S), z_eps0f = rnorm(T), z_c0 = rnorm(sd$NBK), z_cs = rnorm(S), z_ct = rnorm(T)))
  }
  dist <- function(s, re) {
    ka <- rep(1, A); ka[ty > 0] <- dr("k", s)[sd$lat_a[ty > 0]]
    cs <- dr("c_spl", s); lg <- as.vector(spline_basis(ka, length(cs)) %*% cs); cN <- cs[length(cs)]; g1 <- exp(cN); sa <- lg - cN
    Th <- dr("T_half", s)
    dpy <- 2^(-age / Th[1]); dpb <- 2^(-age / Th[2]); dch <- 2^(-age / Th[3])
    phia <- ifelse(ea == 1, dr("phi_E", s), dr("phi", s)); ellB <- dr("ell_B", s); eta <- dr("eta_chl", s)
    lera <- dr("mu_x", s) * era
    EN <- exp(re$lx + lera + re$lnu) * (ty > 0)
    Rof <- function(lpsi) exp(exp(lpsi) * sa)
    pyrpart <- function(R) { pyr <- g1 * R * dpy; pbo <- phia * g1 * (1 - R) * dpb
      EN * case_when(ty == 1 ~ pyr, ty == 2 ~ ellB * pyr + pbo, ty == 3 ~ pyr, TRUE ~ 0) }
    l <- dr("lrc", s); fun <- sd$fun_t[tr]
    Rk <- Rof(l[lrc_column(1, ea, fun)]); Rf <- Rof(l[lrc_column(2, ea, fun)]); Rd <- Rof(l[lrc_column(3, ea, fun)])
    Hc <- EN * eta * dch * (ty == 3)
    Pk <- pyrpart(Rk); Pf <- pyrpart(Rf); Pd <- pyrpart(Rd)
    L72 <- exp(dr("alpha", s) + re$re0) + Pk + Hc
    bf <- dr("beta_f", s); gf <- dr("gamma_f", s)
    lf <- bf[ty + 1] + re$ref + dr("mu_f", s) * era + (age > 0) * gf[pmax(ty, 1)] * age
    zf <- dr("zeta_fc", s); exf <- dr("lam_fed", s) * powz(Pf, zf[1]) + dr("lam_fed_c", s) * powz(Hc, zf[2])
    zd <- dr("zeta_dc", s); exd <- dr("lam_det", s) * powz(Pd, zd[1]) + dr("lam_det_c", s) * powz(Hc, zd[2])
    pf <- exp(-(exp(dr("alpha_f", s)[sd$hut_f] + re$re0f) + exf[af]))
    mud <- exp(dr("mu_c0", s) + re$recd + sd$off_d - exd[ad])
    list(m72 = -expm1(-L72), f = plogis(lf), rh = dr("rho_h", s), pf = pf, rf = dr("rho_fed", s)[sd$hut_f], mud = mud,
         phid = 1 / dr("isp_det", s)^2, L72 = L72, lf = lf, Hn = Pk + Hc, Hf = Pf + Hc, Hd = Pd + Hc, Hc = Hc)
  }
  o24 <- sd$has24 == 1 & sd$has72 == 0
  # the statistics of the counts (deaths by 24 and 72 h, fed, entered) that the error-model checks score: every arm's
  # mortality (from survivors to 72 h, or to 24 h where only that is reported), the 24 h share of the deaths of arms
  # reporting both, feeding and entering
  sha <- which(sd$has24 == 1 & sd$has72 == 1); n <- sd$n_a
  count_stats <- function(d24, d72, fed, ent) {
    c(ifelse(o24, hazard_stat(n - d24, n), hazard_stat(n - d72, n)), share_stat(d24[sha], d72[sha] - d24[sha]),
      hazard_stat(fed, sd$n_f), entry_stat(ent, sd$off_d))
  }
  # the fitted effects of a draw reproduce its saved hazards and log likelihoods (R/loglik.R's, at this one draw)
  check <- function(draws) for (s in draws) {
    q <- dist(s, re_fit(s))
    lm <- mort_ll(list(L72 = matrix(q$L72, 1), lf = matrix(q$lf, 1), rho_h = q$rh), sd)[1, ]
    lfe <- fed_ll(list(p_fed = matrix(q$pf, 1), rho_fed = matrix(dr("rho_fed", s), 1)), sd)[1, ]
    lde <- dnbinom(sd$y_d, size = q$phid, mu = q$mud, log = TRUE)
    rel <- function(a, b) max(abs(a - b) / (1 + abs(b)))
    err <- c(L72 = rel(q$L72, dr("L72", s)), lf = rel(q$lf, dr("lf", s)), Hn = rel(q$Hn, dr("Hn", s)), Hf = rel(q$Hf, dr("Hf", s)),
             Hd = rel(q$Hd, dr("Hd", s)), Hc = rel(q$Hc, dr("Hc", s)), ll_fed = rel(lfe, dr("ll_fed_i", s)), ll_det = rel(lde, dr("ll_det_i", s)),
             ll_mort = max(abs(c(sum(lm[ty == 0]) - dr("ll_untr", s), sum(lm[ty == 1]) - dr("ll_pyr", s), sum(lm[ty == 2]) - dr("ll_pbo", s),
                                 sum(lm[ty == 3]) - dr("ll_dual", s)))))
    cat(sprintf("check draw %d: max error %.2g (%s)\n", s, max(err), names(err)[which.max(err)]))
    stopifnot(max(err) < 1e-6)
  }
  # one simulated dataset: mortality as the Dirichlet-multinomial (died by 24 h, died 24-72 h, alive at 72 h), blood-fed
  # beta-binomial, entering negative binomial
  simulate <- function(q) {
    c(r_mortality(sd$n_a, q$f, q$m72, (1 - q$rh) / q$rh),
      list(fed = r_fed(sd$n_f, q$pf, (1 - q$rf) / q$rf), ent = rnbinom(sd$ND, size = q$phid, mu = q$mud)))
  }
  list(sd = sd, D = D, dr = dr, ndraw = length(D$alpha), re_fit = re_fit, re_new = re_new, dist = dist,
       check = check, simulate = simulate, count_stats = count_stats)
}
