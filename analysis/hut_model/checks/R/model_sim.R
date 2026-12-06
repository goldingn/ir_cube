# The final hut model in R, for posterior predictive simulation. For one posterior draw: the distribution of every count
# given a set of random effects, either the draw's fitted ones or new ones (new sites, trials and experiment blocks
# drawn from their fitted distributions; site effects shared by the trials of a site), and a simulated dataset.
#   sim <- model_sim()   sim$check(c(1, 4000)) compares with the fit's saved quantities;
#   sim$dist(s, sim$re_fit(s)) / sim$dist(s, sim$re_new(s)); sim$simulate(q) -> list(d24, d2472, fed, ent);
#   sim$count_stats(d24, d72, fed, ent): the statistics the checks score; sim$lbb: the beta-binomial log pmf
# The model: spline k form; resistance scaling of the pyrethroid terms by outcome (killing, feeding, entering), East
# Africa and An. funestus group, R_o = R^psi_o with log psi in lrc (index 1 + 4 (o - 1) + 2 East + funestus); PBO share
# phi (West and Central) and phi_E (East); the dual-AI net's pyrethroid with the pyrethroid-only net's hazard; feeding
# and entering hazards with separate powers on the
# pyrethroid and chlorfenapyr terms (zeta_fc, zeta_dc); exposure from site, trial, era and product effects;
# Dirichlet-multinomial mortality counts, beta-binomial feeding, negative binomial entering.
suppressMessages(library(tidyverse))
source(file.path(HUT, "R/spline.R"))
model_sim <- function(fit = FIT) {
  D <- readRDS(file.path(HUT_OUT, "fits", paste0(fit, ".rds")))$draws
  sd <- readRDS(file.path(HUT_OUT, "model_data", paste0(fit, ".rds")))
  dr <- function(nm, s) { x <- D[[nm]]; if (is.null(dim(x)) || length(dim(x)) == 1) as.vector(x)[s] else x[s, ] }
  A <- sd$A; ty <- sd$type_a; tr <- sd$trial_a; si <- sd$site_t[tr]; ea <- sd$east_s[si]; era <- sd$era_t[tr]; age <- sd$age_a
  af <- sd$a_f; ad <- sd$a_d
  powz <- function(x, g) ifelse(x > 0, pmax(x, 0)^g, 0)
  # random effects of every arm / observation, on the scale they enter: lx exposure (site + trial), lnu product, re0
  # mortality background, ref 24 h share, re0f feeding baseline, recd entering (block + site + trial)
  re_from <- function(s, zrx, zex, zr0, ze0, zf, zr0f, ze0f, zc0, zcs, zct) {
    list(lx = dr("sigma_x", s) * zrx[si] + dr("sigma_epsx", s) * zex[tr],
         lnu = dr("sigma_nu", s) * c(0, dr("z_nu", s))[sd$prod_a + 1],
         re0 = dr("sigma_0", s) * zr0[si] + dr("sigma_eps0", s) * ze0[tr], ref = dr("sigma_f", s) * zf[tr],
         re0f = dr("sigma_0f", s) * zr0f[sd$site_t[tr[af]]] + dr("sigma_eps0f", s) * ze0f[tr[af]],
         recd = dr("sigma_c0", s) * zc0[sd$blk_d] + dr("sigma_cs", s) * zcs[sd$site_t[tr[ad]]] + dr("sigma_ct", s) * zct[tr[ad]])
  }
  re_fit <- function(s) re_from(s, dr("z_rx", s), dr("z_epsx", s), dr("z_r0", s), dr("z_eps0", s), dr("z_f", s),
                                dr("z_r0f", s), dr("z_eps0f", s), dr("z_c0", s), dr("z_cs", s), dr("z_ct", s))
  re_new <- function(s) { S <- sd$S; T <- sd$T
    re_from(s, rnorm(S), rnorm(T), rnorm(S), rnorm(T), rnorm(T), rnorm(S), rnorm(T), rnorm(sd$NBK), rnorm(S), rnorm(T)) }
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
    l <- dr("lrc", s); ce <- 2 * ea + sd$fun_t[tr]; Rk <- Rof(l[1 + ce]); Rf <- Rof(l[5 + ce]); Rd <- Rof(l[9 + ce])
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
  lbb <- function(x, n, p, rho) { p <- pmin(pmax(p, 1e-12), 1 - 1e-12); phi <- (1 - rho) / rho
    lchoose(n, x) + lbeta(x + p * phi, n - x + (1 - p) * phi) - lbeta(p * phi, (1 - p) * phi) }
  o24 <- sd$has24 == 1 & sd$has72 == 0; bd <- sd$has24 == 1 & sd$has72 == 1 & sd$n_a - sd$x72 > 0
  # the statistics of the counts (deaths by 24 and 72 h, fed, entered) that the error-model checks score, 0.5 added to
  # each count: every arm's mortality (-log of the share surviving to 72 h, or to 24 h where only that is reported), the
  # 24 h share of the deaths of arms reporting both (log odds), feeding (-log of the share fed) and entering (log count
  # less its log offset)
  sha <- which(sd$has24 == 1 & sd$has72 == 1); n <- sd$n_a
  count_stats <- function(d24, d72, fed, ent) {
    c(ifelse(o24, -log((n - d24 + 0.5) / (n + 1)), -log((n - d72 + 0.5) / (n + 1))),
      log((d24[sha] + 0.5) / (d72[sha] - d24[sha] + 0.5)), -log((fed + 0.5) / (sd$n_f + 1)), log(ent + 0.5) - sd$off_d)
  }
  # the fitted effects of a draw reproduce its saved hazards and log likelihoods
  check <- function(draws) for (s in draws) {
    q <- dist(s, re_fit(s)); rh <- q$rh; m <- q$m72
    lm <- numeric(A)
    lm[!o24] <- lbb(sd$x72[!o24], sd$n_a[!o24], 1 - m[!o24], rh)
    lm[bd] <- lm[bd] + lbb(sd$n_a[bd] - sd$x24[bd], sd$n_a[bd] - sd$x72[bd], q$f[bd], 1 / (1 + (1 - rh) / rh * m[bd]))
    lm[o24] <- lbb(sd$x24[o24], sd$n_a[o24], 1 - q$f[o24] * m[o24], rh)
    lfe <- lbb(sd$y_f, sd$n_f, q$pf, q$rf); lde <- dnbinom(sd$y_d, size = q$phid, mu = q$mud, log = TRUE)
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
    phih <- (1 - q$rh) / q$rh; pr <- cbind(q$f * q$m72, (1 - q$f) * q$m72, 1 - q$m72)
    g <- matrix(rgamma(3 * A, shape = pmax(phih * pr, 1e-300)), A); g <- g / rowSums(g)
    d1 <- rbinom(A, sd$n_a, g[, 1]); d2 <- rbinom(A, sd$n_a - d1, pmin(g[, 2] / pmax(g[, 2] + g[, 3], 1e-300), 1))
    phf <- (1 - q$rf) / q$rf; pfc <- pmin(pmax(q$pf, 1e-12), 1 - 1e-12)
    list(d24 = d1, d2472 = d2, fed = rbinom(sd$NF, sd$n_f, rbeta(sd$NF, pfc * phf, (1 - pfc) * phf)),
         ent = rnbinom(sd$ND, size = q$phid, mu = q$mud))
  }
  list(sd = sd, D = D, dr = dr, ndraw = length(as.vector(D$alpha)), re_fit = re_fit, re_new = re_new, dist = dist,
       check = check, simulate = simulate, count_stats = count_stats, lbb = lbb)
}
