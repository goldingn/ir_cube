# Structural analysis, step 1 (#75, 6 Dec 2026): which global parameters each outcome's likelihood informs. For a fit
# of joint_cond.stan (reg_res 2, feed 2, deter 2, beh_split 1, prod_net 1, dm 1, era_eff 1, age_lin 1), the arm-level
# log likelihoods of mortality, feeding and entering are recomputed in R as functions of the global parameters, with
# every random effect (site, trial, dual-AI arm, product, block, bioassay latent k) held at the draw's values. At each
# of ND posterior draws:
# The expected (Fisher) information of each count, given the random effects, is computed by summing over every possible
# count (scores by central differences on the unconstrained scale: log of positive parameters, logit of shares) and summed
# for each group of arms (outcome x net type x new/aged); the 24 h deaths among the 72 h deaths condition on the observed
# 72 h deaths. The R likelihoods are first checked against the fit's saved
# L72, lf, Hn, Hf, Hd, Hc, ll_fed_i, ll_det_i and ll_pyr / ll_pbo / ll_dual / ll_untr.
# Conditional information (random effects fixed): it shows which data carry information about a parameter given the
# rest, not marginal identification. Two parameters with no counterpart in the Stan code: log_depth multiplies the
# spline's log-resistance term s(k) = log g(k) - log g(1) for every outcome and region (the spline's own depth, with
# psi_kill,WC = 1 fixed); log_g1 shifts every spline coefficient (log g(1)). log_sd_* scale each family of exposure
# and product random effects.
#   Rscript analysis/hut_model/feeding/R/info_map.R <fit> [ND]   writes FEED_OUT/results/info_map_<fit>.rds
suppressMessages({library(tidyverse); library(parallel)})
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
source(file.path(HUT, "share_v1", "pyr_hazard.R"))
args <- commandArgs(TRUE); fit <- args[1]; ND <- if (length(args) > 1) as.integer(args[2]) else 40
D <- readRDS(file.path(SV_OUT, "fits", paste0(fit, ".rds")))$draws
sd <- readRDS(file.path(SV_OUT, "runpod/data", paste0(fit, ".rds")))
stopifnot(sd$reg_res == 2, sd$feed == 2, sd$deter == 2, sd$beh_split == 1, sd$prod_net == 1, sd$product_eff == 1, sd$dm == 1,
          sd$marg24 == 0, sd$era_eff == 1, sd$age_lin == 1, sd$gamma_by_type == 1, sd$trial_f == 1, sd$nn == 0, sd$pyr_eff == 0,
          sd$net_decay == 0, sd$ell_dual_free == 0, sd$det_pow == 0, sd$re_t == 0, sd$fed_rho_hut == 1, sd$pyr_form == 5)
pw <- sd$fed_pow == 1
dr <- function(nm, s) { x <- D[[nm]]; if (is.null(dim(x)) || length(dim(x)) == 1) as.vector(x)[s] else x[s, ] }

# arms and observations
ty <- sd$type_a; tr <- sd$trial_a; si <- sd$site_t[tr]; ea <- sd$east_s[si]; era <- sd$era_t[tr]; age <- sd$age_a
pr <- sd$prod_a; xi <- sd$xi_a; A <- sd$A
grp_a <- paste(c("Untreated", "Pyrethroid-only", "PBO", "Dual-AI")[ty + 1], if_else(age > 0, "aged", "new"))
lbb <- function(x, n, p, rho) {   # beta-binomial log pmf, mean p, intra-class correlation rho (bb_lpmf)
  p <- pmin(pmax(p, 1e-12), 1 - 1e-12); phi <- (1 - rho) / rho
  lchoose(n, x) + lbeta(x + p * phi, n - x + (1 - p) * phi) - lbeta(p * phi, (1 - p) * phi)
}
powz <- function(x, g) ifelse(x > 0, x^g, 0)
both <- sd$has24 == 1 & sd$has72 == 1; o24 <- sd$has24 == 1 & sd$has72 == 0
bd <- both & sd$n_a - sd$x72 > 0

# the draw's fixed parts and its global parameters on the unconstrained scale
setup <- function(s) {
  ka <- rep(1, A); ka[ty > 0] <- dr("k", s)[sd$lat_a[ty > 0]]
  cs <- dr("c_spl", s); lg <- as.vector(spline_basis(ka, length(cs)) %*% cs)
  zn <- c(0, dr("z_nu", s)); zx <- c(0, dr("z_xi", s))
  st <- list(s_a = lg - cs[length(cs)], zrx = dr("z_rx", s)[si], zex = dr("z_epsx", s)[tr], zxi = zx[xi + 1], znu = zn[pr + 1],
             re0 = dr("sigma_0", s) * dr("z_r0", s)[si] + dr("sigma_eps0", s) * dr("z_eps0", s)[tr],
             ref = dr("sigma_f", s) * dr("z_f", s)[tr],
             re0f = dr("sigma_0f", s) * dr("z_r0f", s)[sd$site_t[tr[sd$a_f]]] + dr("sigma_eps0f", s) * dr("z_eps0f", s)[tr[sd$a_f]],
             recd = dr("lc_d", s) - dr("mu_c0", s))
  lro <- dr("log_rho_or", s); bf <- dr("beta_f", s); gf <- dr("gamma_f", s); af <- dr("alpha_f", s); rf <- dr("rho_fed", s)
  Th <- dr("T_half", s)
  th <- c(log_g1 = cs[length(cs)], log_depth = 0, log_psi_kill_E = lro[1], log_psi_feed_WC = lro[2], log_psi_feed_E = lro[3],
          log_psi_enter_WC = lro[4], log_psi_enter_E = lro[5], log_ell_B = log(dr("ell_B", s)), logit_phi_WC = qlogis(dr("phi", s)),
          logit_phi_E = qlogis(dr("phi_E", s)), log_T_pyr = log(Th[1]), log_T_PBO = log(Th[2]), log_T_chl = log(Th[3]),
          log_eta_chl = log(dr("eta_chl", s)), mu_x = dr("mu_x", s), log_sd_x_site = log(dr("sigma_x", s)),
          log_sd_x_trial = log(dr("sigma_epsx", s)), log_sd_nu = log(dr("sigma_nu", s)), log_sd_xi = log(dr("sigma_xi", s)),
          alpha = dr("alpha", s), beta_f1 = bf[1], beta_f2 = bf[2], beta_f3 = bf[3], beta_f4 = bf[4], gamma_f1 = gf[1],
          gamma_f2 = gf[2], gamma_f3 = gf[3], mu_f = dr("mu_f", s), logit_rho_h = qlogis(dr("rho_h", s)),
          alpha_f_WA = af[1], alpha_f_EA = af[2], log_lam_fed = log(dr("lam_fed", s)), log_lam_fed_c = log(dr("lam_fed_c", s)),
          log_zeta = if (pw) log(dr("gam_fed", s)) else 0, logit_rho_fed_WA = qlogis(rf[1]), logit_rho_fed_EA = qlogis(rf[2]),
          mu_c0 = dr("mu_c0", s), log_lam_det = log(dr("lam_det", s)), log_lam_det_c = log(dr("lam_det_c", s)),
          log_phi_det = -2 * log(dr("isp_det", s)))
  list(st = st, th = th)
}

# distribution parameters of every count (and, with out = TRUE, the intermediate quantities for the check)
dist_fun <- function(th, st, out = FALSE) {
  p <- as.list(th); sa <- st$s_a * exp(p$log_depth)
  dpy <- 2^(-age / exp(p$log_T_pyr)); dpb <- 2^(-age / exp(p$log_T_PBO)); dch <- 2^(-age / exp(p$log_T_chl))
  phia <- ifelse(ea == 1, plogis(p$logit_phi_E), plogis(p$logit_phi_WC)); g1 <- exp(p$log_g1)
  logE <- exp(p$log_sd_x_site) * st$zrx + exp(p$log_sd_x_trial) * st$zex + p$mu_x * era + (ty == 3) * exp(p$log_sd_xi) * st$zxi +
    exp(p$log_sd_nu) * st$znu
  EN <- exp(logE) * (ty > 0); chl <- exp(p$log_eta_chl) * dch
  haz <- function(lpsi) {
    R <- exp(exp(lpsi) * sa); pyr <- g1 * R * dpy; pbo <- phia * g1 * (1 - R) * dpb
    EN * case_when(ty == 1 ~ pyr, ty == 2 ~ exp(p$log_ell_B) * pyr + pbo, ty == 3 ~ pyr + chl, TRUE ~ 0)
  }
  Hk <- haz(ifelse(ea == 1, p$log_psi_kill_E, 0)); Hf <- haz(ifelse(ea == 1, p$log_psi_feed_E, p$log_psi_feed_WC))
  Hd <- haz(ifelse(ea == 1, p$log_psi_enter_E, p$log_psi_enter_WC)); Hc <- EN * chl * (ty == 3)
  L72 <- exp(p$alpha + st$re0) + Hk
  bf <- c(p$beta_f1, p$beta_f2, p$beta_f3, p$beta_f4); gf <- c(p$gamma_f1, p$gamma_f2, p$gamma_f3)
  lf <- bf[ty + 1] + st$ref + p$mu_f * era + (age > 0) * gf[pmax(ty, 1)] * age
  m <- 1 - exp(-L72); f <- plogis(lf); rh <- plogis(p$logit_rho_h)
  a <- sd$a_f; z <- exp(p$log_zeta)
  ex <- exp(p$log_lam_fed) * powz(Hf[a] - Hc[a], z) + exp(p$log_lam_fed_c) * powz(Hc[a], z)
  pf <- exp(-(exp(c(p$alpha_f_WA, p$alpha_f_EA)[sd$hut_f] + st$re0f) + ex))
  b <- sd$a_d; exd <- exp(p$log_lam_det) * (Hd[b] - Hc[b]) + exp(p$log_lam_det_c) * Hc[b]
  r <- list(s72 = 1 - m, rh = rh, f = f, rc = 1 / (1 + (1 - rh) / rh * m), s24 = 1 - f * m, pf = pf,
            rf = plogis(c(p$logit_rho_fed_WA, p$logit_rho_fed_EA))[sd$hut_f], mud = exp(p$mu_c0 + st$recd - exd), phid = exp(p$log_phi_det))
  if (out) r <- c(r, list(L72 = L72, lf = lf, Hn = Hk, Hf = Hf, Hd = Hd, Hc = Hc))
  r
}
# arm-level log likelihoods of the observed counts
ll_obs <- function(q) {
  lm <- numeric(A)
  lm[!o24] <- lbb(sd$x72[!o24], sd$n_a[!o24], q$s72[!o24], q$rh)
  lm[bd] <- lm[bd] + lbb(sd$n_a[bd] - sd$x24[bd], sd$n_a[bd] - sd$x72[bd], q$f[bd], q$rc[bd])
  lm[o24] <- lbb(sd$x24[o24], sd$n_a[o24], q$s24[o24], q$rh)
  list(lm = lm, ll_fed_i = lbb(sd$y_f, sd$n_f, q$pf, q$rf), ll_det_i = dnbinom(sd$y_d, size = q$phid, mu = q$mud, log = TRUE))
}
# every possible count of every observed distribution (the expected information sums over these): mortality 72 h
# survivors (arms with a 72 h count), 24 h deaths among the observed 72 h deaths (both counts; denominator as observed),
# 24 h survivors (24 h-only arms); blood-fed; entering, up to the 1 - 1e-8 quantile at the draw
grid_of <- function(q) {
  mk <- function(piece, idx, n) tibble(piece, i = rep(idx, n + 1), y = unlist(map(n, ~ 0:.x)))
  ymax <- qnbinom(1 - 1e-8, size = q$phid, mu = q$mud)
  bind_rows(mk("s72", which(!o24), sd$n_a[!o24]), mk("d24", which(bd), sd$n_a[bd] - sd$x72[bd]), mk("s24", which(o24), sd$n_a[o24]),
            mk("fed", seq_along(sd$a_f), sd$n_f), mk("ent", seq_along(sd$a_d), ymax)) %>%
    mutate(group = case_when(piece %in% c("s72", "d24", "s24") ~ paste("Mortality,", grp_a[i]),
                             piece == "fed" ~ paste("Feeding,", grp_a[sd$a_f[i]]), TRUE ~ paste("Entering,", grp_a[sd$a_d[i]])))
}
lp_grid <- function(q, G) {
  out <- numeric(nrow(G)); w <- G$piece; i <- G$i; y <- G$y
  k <- w == "s72"; out[k] <- lbb(y[k], sd$n_a[i[k]], q$s72[i[k]], q$rh)
  k <- w == "d24"; out[k] <- lbb(y[k], sd$n_a[i[k]] - sd$x72[i[k]], q$f[i[k]], q$rc[i[k]])
  k <- w == "s24"; out[k] <- lbb(y[k], sd$n_a[i[k]], q$s24[i[k]], q$rh)
  k <- w == "fed"; out[k] <- lbb(y[k], sd$n_f[i[k]], q$pf[i[k]], q$rf[i[k]])
  k <- w == "ent"; out[k] <- dnbinom(y[k], size = q$phid, mu = q$mud[i[k]], log = TRUE)
  out
}
gnames <- function() c(paste("Mortality,", sort(unique(grp_a))), paste("Feeding,", sort(unique(grp_a[sd$a_f]))),
                       paste("Entering,", sort(unique(grp_a[sd$a_d]))))

# check against the fit's saved quantities at three draws
for (s in c(1, 2000, 7000)) {
  u <- setup(s); o <- dist_fun(u$th, u$st, out = TRUE); o <- c(o, ll_obs(o))
  err <- map_dbl(c("L72", "lf", "Hn", "Hf", "Hd", "Hc", "ll_fed_i", "ll_det_i"), ~ max(abs(o[[.x]] - dr(.x, s)) / (1 + abs(dr(.x, s)))))
  mt <- c(sum(o$lm[ty == 1]) - dr("ll_pyr", s), sum(o$lm[ty == 2]) - dr("ll_pbo", s), sum(o$lm[ty == 3]) - dr("ll_dual", s),
          sum(o$lm[ty == 0]) - dr("ll_untr", s))
  cat(sprintf("check draw %d: max relative error %.2g (L72 lf Hn Hf Hd Hc ll_fed ll_det); mortality ll by type %.2g\n", s, max(err), max(abs(mt))))
  stopifnot(max(err) < 1e-6, max(abs(mt)) < 1e-6)
}

# expected (Fisher) information by group of arms, per draw, given the draw's random effects: the sum over every possible
# count y of p(y) times the outer product of the score d log p(y) / d theta (central differences)
fisher <- function(s, h = 1e-4) {
  u <- setup(s); th <- u$th; q0 <- dist_fun(th, u$st); G <- grid_of(q0); p0 <- exp(lp_grid(q0, G))
  S <- sapply(seq_along(th), function(j) {
    tp <- th; tp[j] <- tp[j] + h; tm <- th; tm[j] <- tm[j] - h
    (lp_grid(dist_fun(tp, u$st), G) - lp_grid(dist_fun(tm, u$st), G)) / (2 * h)
  })
  colnames(S) <- names(th); S[!is.finite(S)] <- 0
  gr <- factor(G$group, gnames()); Sw <- S * sqrt(p0)
  I <- array(0, c(ncol(S), ncol(S), nlevels(gr)), dimnames = list(names(th), names(th), levels(gr)))
  for (g in seq_len(nlevels(gr))) { k <- which(as.integer(gr) == g); I[, , g] <- crossprod(Sw[k, , drop = FALSE]) }
  I
}
set.seed(6); ss <- sort(sample(length(dr("alpha", seq_len(8000))), ND))
t0 <- Sys.time()
I <- mclapply(ss, fisher, mc.cores = as.integer(Sys.getenv("CORES", "4")))
cat("information at", ND, "draws in", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n")
th_draws <- t(sapply(ss, function(s) setup(s)$th))
saveRDS(list(fit = fit, draws = ss, info = I, theta = th_draws), file.path(FEED_OUT, "results", paste0("info_map_", fit, ".rds")))
