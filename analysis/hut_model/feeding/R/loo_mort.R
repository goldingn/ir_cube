# Integrated leave-one-arm-out PITs of mortality (#75, Nick 6 Dec 2026), to test the mortality error model without the
# leniency of scoring each arm against effects fitted partly from its own count. For each of S posterior draws and each
# trial t (site s): M proposals of the effects the arm's mortality depends on at site and trial level, z_r0[s], z_rx[s]
# (background and exposure, site), z_eps0[t], z_epsx[t], z_f[t] (background, exposure, 24 h share, trial), from a
# defensive mixture 0.5 N(0, 1) + 0.5 N(fitted z, 0.5^2) per coordinate; importance weights prior x likelihood of the
# site's other data / proposal: every other arm's mortality at the site, and every feeding and entering count at the
# site (the left-out arm's included), the other trials' trial effects and all other parameters held at the draw's
# values (one arm moves those little; Vehtari et al. 2016, integrated importance sampling). For each arm of t, RR
# proposals are resampled by its weights and its deaths simulated (Dirichlet-multinomial, as model_sim.R). Statistics
# as check_panel.R: mortality -log((survivors + 0.5) / (n + 1)) at 72 h (24 h if 72 h not reported), and the 24 h share
# log((d24 + 0.5) / (d24-72 + 0.5)); randomised PITs against the S x RR replicates.
# Check: the same weights with the arm's own mortality included ("full") target the fitted-effects posterior, so their
# PITs should match check_panel's "Counts given fitted effects" ones, and their weighted means of z_eps0[t], z_epsx[t]
# the MCMC posterior means.
#   Rscript analysis/hut_model/feeding/R/loo_mort.R <fit> [S=400] [M=1000] [RR=5]   writes FEED_OUT/results/loo_mort_<fit>.csv
suppressMessages({library(tidyverse); library(parallel)})
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R")); source(file.path(HUT, "feeding/R/model_sim.R"))
args <- commandArgs(TRUE); fit <- args[1]; num <- function(i, d) if (length(args) >= i) as.integer(args[i]) else d
S <- num(2, 400); M <- num(3, 1000); RR <- num(4, 5); CORES <- as.integer(Sys.getenv("CORES", "4"))
sim <- model_sim(fit); sd <- sim$sd; dr <- sim$dr; A <- sd$A
stopifnot(sd$fed_pow == 3, sd$det_pow == 2, sd$K == 0)
ty <- sd$type_a; tr <- sd$trial_a; si <- sd$site_t[tr]; af <- sd$a_f; ad <- sd$a_d; n <- sd$n_a
o24 <- sd$has24 == 1 & sd$has72 == 0; both <- sd$has24 == 1 & sd$has72 == 1; bd <- both & n - sd$x72 > 0
powz <- function(x, g) ifelse(x > 0, pmax(x, 0)^g, 0)
lbb <- function(x, n, p, rho) { p <- pmin(pmax(p, 1e-12), 1 - 1e-12); phi <- (1 - rho) / rho
  lchoose(n, x) + lbeta(x + p * phi, n - x + (1 - p) * phi) - lbeta(p * phi, (1 - p) * phi) }
row <- function(v, M) matrix(v, M, length(v), byrow = TRUE)
d72o <- n - sd$x72; d24o <- n - sd$x24
y_obs <- ifelse(o24, -log((n - d24o + 0.5) / (n + 1)), -log((n - d72o + 0.5) / (n + 1)))
sh_obs <- ifelse(both, log((d24o + 0.5) / (d72o - d24o + 0.5)), NA)

one_draw <- function(s) {
  ref <- sim$re_fit(s); re0 <- ref; re0$lx[] <- 0; re0$re0[] <- 0; re0$ref[] <- 0
  q0 <- sim$dist(s, re0); qf <- sim$dist(s, ref)
  Hn0 <- q0$Hn; Hc0 <- q0$Hc; Pf0 <- q0$Hf - q0$Hc; Pd0 <- q0$Hd - q0$Hc; lf0 <- q0$lf
  zfc <- dr("zeta_fc", s); zdc <- dr("zeta_dc", s); lam <- dr("lam_fed", s); lamc <- dr("lam_fed_c", s)
  lamd <- dr("lam_det", s); lamdc <- dr("lam_det_c", s)
  exf <- function(E, j) lam * powz(E * Pf0[af[j]], zfc[1]) + lamc * powz(E * Hc0[af[j]], zfc[2])
  exd <- function(E, j) lamd * powz(E * Pd0[ad[j]], zdc[1]) + lamdc * powz(E * Hc0[ad[j]], zdc[2])
  Bf <- exp(dr("alpha_f", s)[sd$hut_f] + ref$re0f); rf <- dr("rho_fed", s)[sd$hut_f]
  Efit <- exp(ref$lx); Cd <- qf$mud * exp(exd(Efit[ad], seq_len(sd$ND))); phid <- 1 / dr("isp_det", s)^2
  al <- dr("alpha", s); rh <- dr("rho_h", s)
  sg <- c(r0 = dr("sigma_0", s), e0 = dr("sigma_eps0", s), rx = dr("sigma_x", s), ex = dr("sigma_epsx", s), f = dr("sigma_f", s))
  z <- list(r0 = dr("z_r0", s), e0 = dr("z_eps0", s), rx = dr("z_rx", s), ex = dr("z_epsx", s), f = dr("z_f", s))
  # rebuild the fitted quantities from the parts (validates the decomposition)
  chk <- c(L72 = max(abs(exp(al + ref$re0) + Efit * Hn0 - qf$L72) / qf$L72), lf = max(abs(lf0 + ref$ref - qf$lf)),
           pf = max(abs(exp(-(Bf + exf(Efit[af], seq_len(sd$NF)))) - qf$pf)))
  stopifnot(max(chk) < 1e-8)
  out <- vector("list", sd$T)
  for (t in unique(tr)) {
    g <- si[which(tr == t)[1]]; ag <- which(si == g); at <- which(tr == t); jf <- which(si[af] == g); jd <- which(si[ad] == g)
    fz <- c(z$r0[g], z$rx[g], z$e0[t], z$ex[t], z$f[t])
    pick <- matrix(runif(M * 5) < 0.5, M); Z <- ifelse(pick, matrix(rnorm(M * 5), M), row(fz, M) + 0.5 * matrix(rnorm(M * 5), M))
    lw0 <- rowSums(dnorm(Z, log = TRUE)) - rowSums(log(0.5 * dnorm(Z) + 0.5 * dnorm(Z, row(fz, M), 0.5)))
    # per arm of the site: site effects from Z, trial effects from Z for trial t, fitted for the site's other trials
    it <- tr[ag] == t
    bgl <- row(al + sg["e0"] * z$e0[tr[ag]], M); bgl[, it] <- al + outer(Z[, 3], rep(sg["e0"], sum(it)))
    bgl <- bgl + sg["r0"] * Z[, 1]
    lE <- row(sg["ex"] * z$ex[tr[ag]], M); lE[, it] <- outer(Z[, 4], rep(sg["ex"], sum(it))); lE <- lE + sg["rx"] * Z[, 2]
    E <- exp(lE)
    m72 <- -expm1(-(exp(bgl) + E * row(Hn0[ag], M)))
    lfm <- row(lf0[ag] + ref$ref[ag], M); lfm[, it] <- row(lf0[ag[it]], M) + sg["f"] * Z[, 5]; f <- plogis(lfm)
    nn <- row(n[ag], M); X72 <- row(sd$x72[ag], M); X24 <- row(sd$x24[ag], M)
    llm <- matrix(0, M, length(ag)); k1 <- !o24[ag]; k2 <- bd[ag]; k3 <- o24[ag]
    if (any(k1)) llm[, k1] <- lbb(X72[, k1], nn[, k1], 1 - m72[, k1], rh)
    if (any(k2)) llm[, k2] <- llm[, k2] + lbb(nn[, k2] - X24[, k2], nn[, k2] - X72[, k2], f[, k2], 1 / (1 + (1 - rh) / rh * m72[, k2]))
    if (any(k3)) llm[, k3] <- lbb(X24[, k3], nn[, k3], 1 - f[, k3] * m72[, k3], rh)
    llo <- 0
    if (length(jf)) { Ej <- E[, match(af[jf], ag), drop = FALSE]
      pf <- exp(-(row(Bf[jf], M) + lam * powz(Ej * row(Pf0[af[jf]], M), zfc[1]) + lamc * powz(Ej * row(Hc0[af[jf]], M), zfc[2])))
      llo <- llo + rowSums(lbb(row(sd$y_f[jf], M), row(sd$n_f[jf], M), pf, row(rf[jf], M))) }
    if (length(jd)) { Ej <- E[, match(ad[jd], ag), drop = FALSE]
      mud <- row(Cd[jd], M) * exp(-(lamd * powz(Ej * row(Pd0[ad[jd]], M), zdc[1]) + lamdc * powz(Ej * row(Hc0[ad[jd]], M), zdc[2])))
      llo <- llo + rowSums(matrix(dnbinom(row(sd$y_d[jd], M), size = phid, mu = mud, log = TRUE), M)) }
    tot <- lw0 + rowSums(llm) + llo
    res <- list()
    for (a in at) { ia <- match(a, ag)
      for (mode in c("loo", "full")) {
        lw <- if (mode == "loo") tot - llm[, ia] else tot; w <- exp(lw - max(lw)); w <- w / sum(w)
        idx <- sample.int(M, RR, replace = TRUE, prob = w); mm <- m72[idx, ia]; ff <- f[idx, ia]
        phih <- (1 - rh) / rh; pr <- cbind(ff * mm, (1 - ff) * mm, 1 - mm)
        gm <- matrix(rgamma(3 * RR, shape = pmax(phih * pr, 1e-300)), RR); gm <- gm / rowSums(gm)
        d1 <- rbinom(RR, n[a], gm[, 1]); d2 <- rbinom(RR, n[a] - d1, pmin(gm[, 2] / pmax(gm[, 2] + gm[, 3], 1e-300), 1))
        yr <- if (o24[a]) -log((n[a] - d1 + 0.5) / (n[a] + 1)) else -log((n[a] - d1 - d2 + 0.5) / (n[a] + 1))
        res[[length(res) + 1]] <- tibble(a = a, mode = mode, y = yr, sh = log((d1 + 0.5) / (d2 + 0.5)), ess = 1 / sum(w^2),
                                         ze0 = sum(w * Z[, 3]), zex = sum(w * Z[, 4]))
      } }
    out[[t]] <- bind_rows(res)
  }
  bind_rows(out) %>% mutate(s = s)
}
set.seed(2026); draws <- sample(sim$ndraw, S)
t0 <- Sys.time(); R <- bind_rows(mclapply(draws, one_draw, mc.cores = CORES, mc.set.seed = TRUE))
cat("draws:", S, "in", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n")
pit_of <- function(y, yr) (sum(yr < y) + runif(1) * sum(yr == y)) / length(yr)
res <- R %>% group_by(a, mode) %>% summarise(pit = pit_of(y_obs[a[1]], y), pit_sh = if (both[a[1]]) pit_of(sh_obs[a[1]], sh) else NA_real_,
                                             ess_med = median(ess[!duplicated(s)]), ess_min = min(ess[!duplicated(s)]),
                                             ze0 = mean(ze0[!duplicated(s)]), zex = mean(zex[!duplicated(s)]), .groups = "drop") %>%
  mutate(n = n[a], fit = fit)
write_csv(res, file.path(FEED_OUT, "results", paste0("loo_mort_", fit, ".csv")))
z <- function(u) qnorm(pmin(pmax(u, 5e-4), 1 - 5e-4))
print(res %>% group_by(mode) %>% summarise(arms = n(), sd_z = round(sd(z(pit)), 2), ks_p = signif(suppressWarnings(ks.test(pit, "punif")$p.value), 2),
                                           sd_z_share = round(sd(z(pit_sh), na.rm = TRUE), 2), ess_median = round(median(ess_med)), ess_low = round(quantile(ess_med, 0.05))))
mt <- function(nm) { x <- dr(nm, seq_len(sim$ndraw)); colMeans(x) }
full <- res %>% filter(mode == "full") %>% mutate(t = tr[a]) %>% distinct(t, .keep_all = TRUE)
cat("full-data IS vs MCMC posterior means: z_eps0 cor", round(cor(full$ze0, mt("z_eps0")[full$t]), 3), "; z_epsx cor", round(cor(full$zex, mt("z_epsx")[full$t]), 3), "\n")
