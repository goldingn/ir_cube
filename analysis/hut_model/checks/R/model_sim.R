# The hut model in R, for posterior predictive simulation of any of its fits (the final model or a k-form fit). For one
# posterior draw: the distribution of every count given a set of random effects, either the draw's fitted ones or new
# ones (new sites, trials and experiment blocks drawn from their fitted distributions; site effects shared by the trials
# of a site), and a simulated dataset.
#   sim <- model_sim(fit)   sim$check(c(1, 4000)) compares with the fit's saved quantities;
#   sim$dist(s, sim$re_fit(s)) / sim$dist(s, sim$re_new(s)); sim$simulate(q) -> list(d24, d2472, fed, ent);
#   sim$count_stats(d24, d72, fed, ent): the statistics the checks score; sim$counts: the counts they describe;
#   sim$lik: arms whose mortality carries likelihood in the fit; sim$bg: arms with the background hazard;
#   sim$lbb: the beta-binomial log pmf
# The model (model/hut_model.stan), with the fit's k form (k_form 1 spline, 2 linear, 3 Churcher et al. fixed, 4
# Churcher et al. refitted, 5 Nash et al. logistic). Spline and linear: resistance scaling of the pyrethroid terms by
# outcome (killing, feeding, entering), East Africa and An. funestus group, R_o = R^psi_o with log psi in lrc (index 1 +
# 4 (o - 1) + 2 East + funestus); PBO share phi (West and Central) and phi_E (East); the dual-AI net's pyrethroid with
# the pyrethroid-only net's hazard; product effects. Churcher and Nash forms: the curves' hazards (pyrethroid-only H_P;
# the dual-AI net's min(H_P, H_D) decaying at the pyrethroid half-life and the rest at the chlorfenapyr half-life), no
# background hazard on treated arms, no resistance scaling or product effects. Feeding and entering hazards with
# separate powers on the pyrethroid and chlorfenapyr terms (zeta_fc, zeta_dc), where the fit has those counts;
# exposure from site, trial and era effects; Dirichlet-multinomial mortality counts, beta-binomial feeding, negative
# binomial entering. Arms whose mortality carries no likelihood (PBO arms where temper_pbo = 0) are simulated, but are
# not part of the fit.
suppressMessages(library(tidyverse))
source(file.path(HUT, "R/spline.R"))
model_sim <- function(fit = FIT) {
  D <- readRDS(file.path(HUT_OUT, "fits", paste0(fit, ".rds")))$draws
  sd <- readRDS(file.path(HUT_OUT, "stan_data", paste0(fit, ".rds")))
  dr <- function(nm, s) { x <- D[[nm]]; if (is.null(dim(x)) || length(dim(x)) == 1) as.vector(x)[s] else x[s, ] }
  A <- sd$A; ty <- sd$type_a; tr <- sd$trial_a; si <- sd$site_t[tr]; ea <- sd$east_s[si]; era <- sd$era_t[tr]; age <- sd$age_a
  af <- sd$a_f; ad <- sd$a_d
  kf <- sd$k_form; chf <- kf >= 3; feed <- sd$NF > 0; enter <- sd$ND > 0
  lik <- ty != 2 | sd$temper_pbo > 0        # arms whose mortality carries likelihood
  bg <- !chf | ty == 0                      # arms with the background hazard (the Churcher and Nash curves are total mortality)
  ce <- 2 * ea + sd$fun_t[tr]               # each arm's region and species cell of lrc
  powz <- function(x, g) ifelse(x > 0, pmax(x, 0)^g, 0)
  # random effects of every arm / observation, on the scale they enter: lx exposure (site + trial), lnu product, re0
  # mortality background, ref 24 h share, re0f feeding baseline, recd entering (block + site + trial)
  re_from <- function(s, zrx, zex, zr0, ze0, zf, zr0f, ze0f, zc0, zcs, zct) {
    list(lx = dr("sigma_x", s) * zrx[si] + dr("sigma_epsx", s) * zex[tr],
         lnu = if (chf) rep(0, A) else dr("sigma_nu", s) * c(0, dr("z_nu", s))[sd$prod_a + 1],
         re0 = dr("sigma_0", s) * zr0[si] + dr("sigma_eps0", s) * ze0[tr], ref = dr("sigma_f", s) * zf[tr],
         re0f = if (feed) dr("sigma_0f", s) * zr0f[sd$site_t[tr[af]]] + dr("sigma_eps0f", s) * ze0f[tr[af]],
         recd = if (enter) dr("sigma_c0", s) * zc0[sd$blk_d] + dr("sigma_cs", s) * zcs[sd$site_t[tr[ad]]] + dr("sigma_ct", s) * zct[tr[ad]])
  }
  re_fit <- function(s) re_from(s, dr("z_rx", s), dr("z_epsx", s), dr("z_r0", s), dr("z_eps0", s), dr("z_f", s),
                                dr("z_r0f", s), dr("z_eps0f", s), dr("z_c0", s), dr("z_cs", s), dr("z_ct", s))
  # new effects (R evaluates each argument where re_from first uses it, so only the effects the fit has are drawn)
  re_new <- function(s) { S <- sd$S; T <- sd$T
    re_from(s, rnorm(S), rnorm(T), rnorm(S), rnorm(T), rnorm(T), rnorm(S), rnorm(T), rnorm(sd$NBK), rnorm(S), rnorm(T)) }
  # lrc of draw s. Fits whose draws do not hold lrc (the spline and linear k-form fits): the killing scaling psi of the
  # East and An. funestus cells is recovered from the saved 72 h hazards of the cell's pyrethroid-only arms, whose
  # pyrethroid hazard g(1) R(k)^psi gives log(pyr / g(1)) = psi (log g(k) - log g(1)) (least squares over the cell's
  # arms; sa = log g(k) - log g(1)); psi = 1 in West and Central Africa for the An. gambiae complex. Those fits have no
  # feeding or entering counts: their feeding and entering scalings are set to the killing ones, unused.
  lrc_of <- function(s, sa, g1, dpy) {
    if (!is.null(D$lrc)) return(dr("lrc", s))
    re <- re_fit(s)
    pyr <- (dr("L72", s) - exp(dr("alpha", s) + re$re0)) / exp(re$lx + dr("mu_x", s) * era + re$lnu) / dpy
    lk <- vapply(1:3, function(cc) { j <- ty == 1 & ce == cc
      if (any(j)) log(sum(sa[j] * log(pyr[j] / g1)) / sum(sa[j]^2)) else 0 }, numeric(1))
    rep(c(0, lk), 3)
  }
  # unused-net hazards of every arm under the fit's k form, before exposure and product effects: pyr and pbo, by outcome
  # (killing, feeding, entering, with their resistance scalings), the pyrethroid and PBO-restored hazards; chl0 the
  # chlorfenapyr hazard before its decay with net age (used by dual-AI arms)
  kform_hazards <- function(s, ka, dpy, dpb, phia) {
    if (chf) {
      Pk <- if (kf == 5) plogis(dr("nash_beta", s) * (ka - dr("nash_alpha", s))) else {
        ca <- if (kf == 4) dr("chf_a", s) else sd$chf_v[1]; cb <- if (kf == 4) dr("chf_b", s) else sd$chf_v[2]
        1 / (1 + (ka / cb)^(-ca)) }
      al <- if (kf >= 4) c(dr("chf_al1", s), dr("chf_al2", s)) else sd$chf_v[3:4]
      HP <- -log1p(-Pk); HD <- -log1p(-plogis(al[1] + al[2] * Pk)); HPD <- pmin(HP, HD)
      pyr <- if_else(ty == 3, HPD, HP) * dpy
      return(list(pyr = list(pyr, pyr, pyr), pbo = list(0, 0, 0), chl0 = HD - HPD))
    }
    if (kf == 1) {
      cs <- dr("c_spl", s); lg <- as.vector(spline_basis(ka, length(cs)) %*% cs); l1 <- cs[length(cs)]; g1 <- exp(l1)
    } else {
      e0 <- dr("eta0", s); e1 <- dr("eta1", s); lg <- log(e0 + e1 * ka); l1 <- log(e0 + e1); g1 <- e0 + e1
    }
    sa <- lg - l1; l <- lrc_of(s, sa, g1, dpy)
    R <- lapply(0:2, function(o) exp(exp(l[1 + 4 * o + ce]) * sa))
    list(pyr = lapply(R, function(r) g1 * r * dpy), pbo = lapply(R, function(r) phia * g1 * (1 - r) * dpb),
         chl0 = dr("eta_chl", s))
  }
  dist <- function(s, re) {
    ka <- rep(1, A); ka[ty > 0] <- dr("k", s)[sd$lat_a[ty > 0]]
    Th <- dr("T_half", s)
    dpy <- 2^(-age / Th[1]); dpb <- 2^(-age / Th[2]); dch <- 2^(-age / Th[3])
    phia <- ifelse(ea == 1, dr("phi_E", s), dr("phi", s)); ellB <- dr("ell_B", s)
    lera <- dr("mu_x", s) * era
    EN <- exp(re$lx + lera + re$lnu) * (ty > 0)
    h <- kform_hazards(s, ka, dpy, dpb, phia)
    net <- function(o) EN * case_when(ty == 1 ~ h$pyr[[o]], ty == 2 ~ ellB * h$pyr[[o]] + h$pbo[[o]], ty == 3 ~ h$pyr[[o]], TRUE ~ 0)
    Hc <- EN * h$chl0 * dch * (ty == 3)
    Pk <- net(1); Pf <- net(2); Pd <- net(3)
    L72 <- exp(dr("alpha", s) + re$re0) * bg + Pk + Hc
    bf <- dr("beta_f", s); gf <- dr("gamma_f", s)
    lf <- bf[ty + 1] + re$ref + dr("mu_f", s) * era + (age > 0) * gf[pmax(ty, 1)] * age
    q <- list(m72 = -expm1(-L72), f = plogis(lf), rh = dr("rho_h", s), L72 = L72, lf = lf, Hn = Pk + Hc, Hf = Pf + Hc,
              Hd = Pd + Hc, Hc = Hc, pf = numeric(0), rf = numeric(0), mud = numeric(0))
    if (feed) {
      zf <- dr("zeta_fc", s); exf <- dr("lam_fed", s) * powz(Pf, zf[1]) + dr("lam_fed_c", s) * powz(Hc, zf[2])
      q$pf <- exp(-(exp(dr("alpha_f", s)[sd$hut_f] + re$re0f) + exf[af])); q$rf <- dr("rho_fed", s)[sd$hut_f]
    }
    if (enter) {
      zd <- dr("zeta_dc", s); exd <- dr("lam_det", s) * powz(Pd, zd[1]) + dr("lam_det_c", s) * powz(Hc, zd[2])
      q$mud <- exp(dr("mu_c0", s) + re$recd + sd$off_d - exd[ad]); q$phid <- 1 / dr("isp_det", s)^2
    }
    q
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
  # the counts of count_stats(), in its order: outcome, arm a, j its index within the outcome, and whether it carries
  # likelihood in the fit (for the mortality and 24 h share counts, its arm's mortality)
  counts <- bind_rows(tibble(outcome = "Mortality", a = seq_len(A), j = seq_len(A)), tibble(outcome = "24 h share", a = sha, j = sha),
                      tibble(outcome = "Feeding", a = af, j = seq_len(sd$NF)), tibble(outcome = "Entering", a = ad, j = seq_len(sd$ND))) %>%
    mutate(lik = outcome %in% c("Feeding", "Entering") | lik[a])
  # the fitted effects of a draw reproduce its saved hazards and log likelihoods (arms and net types whose mortality
  # carries likelihood; the quantities the draws hold); returns the errors, draws x quantities
  check <- function(draws, quiet = FALSE) invisible(do.call(rbind, lapply(draws, function(s) {
    q <- dist(s, re_fit(s)); rh <- q$rh; m <- q$m72
    lm <- numeric(A)
    lm[!o24] <- lbb(sd$x72[!o24], sd$n_a[!o24], 1 - m[!o24], rh)
    lm[bd] <- lm[bd] + lbb(sd$n_a[bd] - sd$x24[bd], sd$n_a[bd] - sd$x72[bd], q$f[bd], 1 / (1 + (1 - rh) / rh * m[bd]))
    lm[o24] <- lbb(sd$x24[o24], sd$n_a[o24], 1 - q$f[o24] * m[o24], rh)
    rel <- function(a, b) max(abs(a - b) / (1 + abs(b)))
    err <- c(L72 = rel(q$L72[lik], dr("L72", s)[lik]), lf = rel(q$lf[lik], dr("lf", s)[lik]))
    for (v in intersect(c("Hn", "Hf", "Hd", "Hc"), names(D))) err[v] <- rel(q[[v]][lik], dr(v, s)[lik])
    if (feed) err["ll_fed"] <- rel(lbb(sd$y_f, sd$n_f, q$pf, q$rf), dr("ll_fed_i", s))
    if (enter) err["ll_det"] <- rel(dnbinom(sd$y_d, size = q$phid, mu = q$mud, log = TRUE), dr("ll_det_i", s))
    tys <- intersect(0:3, ty[lik]); gq <- c("ll_untr", "ll_pyr", "ll_pbo", "ll_dual")[tys + 1]
    err["ll_mort"] <- max(abs(vapply(tys, function(t) sum(lm[ty == t]), numeric(1)) - vapply(gq, dr, numeric(1), s = s)))
    if (!quiet) cat(sprintf("check draw %d: max error %.2g (%s)\n", s, max(err), names(err)[which.max(err)]))
    stopifnot(max(err) < 1e-6)
    err
  })))
  # one simulated dataset: mortality as the Dirichlet-multinomial (died by 24 h, died 24-72 h, alive at 72 h), blood-fed
  # beta-binomial, entering negative binomial
  simulate <- function(q) {
    phih <- (1 - q$rh) / q$rh; pr <- cbind(q$f * q$m72, (1 - q$f) * q$m72, 1 - q$m72)
    g <- matrix(rgamma(3 * A, shape = pmax(phih * pr, 1e-300)), A); g <- g / rowSums(g)
    d1 <- rbinom(A, sd$n_a, g[, 1]); d2 <- rbinom(A, sd$n_a - d1, pmin(g[, 2] / pmax(g[, 2] + g[, 3], 1e-300), 1))
    phf <- (1 - q$rf) / q$rf; pfc <- pmin(pmax(q$pf, 1e-12), 1 - 1e-12)
    list(d24 = d1, d2472 = d2, fed = rbinom(sd$NF, sd$n_f, rbeta(sd$NF, pfc * phf, (1 - pfc) * phf)),
         ent = if (enter) rnbinom(sd$ND, size = q$phid, mu = q$mud) else integer(0))
  }
  list(sd = sd, D = D, dr = dr, ndraw = length(as.vector(D$alpha)), feed = feed, enter = enter, lik = lik, bg = bg,
       counts = counts, re_fit = re_fit, re_new = re_new, dist = dist, check = check, simulate = simulate,
       count_stats = count_stats, lbb = lbb)
}
