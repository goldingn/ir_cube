# Integrated leave-one-out PITs for the error-model checks (#75, Nick 6 Dec 2026): each arm's mortality (and 24 h
# share), feeding and entering count scored against its predictive distribution with that count left out, so a count
# is not scored against effects fitted partly from itself. For each of S posterior draws, each trial t (site g) and each
# outcome, M proposals of the site, trial (and block) effects that outcome depends on:
#   mortality and 24 h share: z_r0[g], z_rx[g] (background, exposure; site), z_eps0[t], z_epsx[t], z_f[t] (trial)
#   feeding: z_r0f[g], z_eps0f[t] (feeding baseline), z_rx[g], z_epsx[t] (exposure)
#   entering: z_cs[g], z_ct[t], z_c0[b] (entering baseline; site, trial, the block b of the left-out count), z_rx[g], z_epsx[t]
# from a defensive mixture 0.5 N(0, 1) + 0.5 N(fitted z, 0.5^2) per coordinate, with importance weights prior x
# likelihood of all the site's data except the left-out count / proposal (every mortality, feeding and entering count at
# the site); the other effects and all other parameters stay at the draw's values (one count moves those little;
# Vehtari et al. 2016, integrated importance sampling). RR proposals are resampled by the weights and the left-out
# count simulated (Dirichlet-multinomial mortality, beta-binomial feeding, negative binomial entering, as model_sim.R).
# Statistics as check_panel.R; randomised PITs against the S x RR replicates.
# Check ("full"): the same weights with the left-out count included target the fitted-effects posterior, so they
# should reproduce the fitted-effects PITs, and their weighted mean z_eps0[t], z_epsx[t] the MCMC posterior means.
# Only the counts whose PSIS leave-one-out is unreliable (Pareto k > 0.7 in psis_pit_<fit>.csv, which must exist) are
# scored; check_panel.R uses PSIS for the rest. Proposals whose weight is not finite get weight 0.
#   Rscript analysis/hut_model/feeding/R/loo_err.R <fit> [S=400] [M=4000] [RR=5]   writes FEED_OUT/results/loo_err_<fit>.csv
suppressMessages({library(tidyverse); library(parallel)})
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R")); source(file.path(HUT, "feeding/R/model_sim.R"))
args <- commandArgs(TRUE); fit <- args[1]; num <- function(i, d) if (length(args) >= i) as.integer(args[i]) else d
S <- num(2, 400); M <- num(3, 4000); RR <- num(4, 5); CORES <- as.integer(Sys.getenv("CORES", "4"))
sim <- model_sim(fit); sd <- sim$sd; dr <- sim$dr; A <- sd$A
stopifnot(sd$fed_pow == 3, sd$det_pow == 2, sd$K == 0)
ty <- sd$type_a; tr <- sd$trial_a; si <- sd$site_t[tr]; af <- sd$a_f; ad <- sd$a_d; n <- sd$n_a
o24 <- sd$has24 == 1 & sd$has72 == 0; both <- sd$has24 == 1 & sd$has72 == 1; bd <- both & n - sd$x72 > 0
powz <- function(x, g) ifelse(x > 0, pmax(x, 0)^g, 0)
lbb <- function(x, n, p, rho) { p <- pmin(pmax(p, 1e-12), 1 - 1e-12); phi <- (1 - rho) / rho
  lchoose(n, x) + lbeta(x + p * phi, n - x + (1 - p) * phi) - lbeta(p * phi, (1 - p) * phi) }
row <- function(v, M) matrix(v, M, length(v), byrow = TRUE)
# units scored: mortality (arms), 24 h share (arms reporting both), feeding and entering observations
sha <- which(both)
K <- bind_rows(tibble(outcome = "Mortality", a = seq_len(A), j = seq_len(A)), tibble(outcome = "24 h share", a = sha, j = sha),
               tibble(outcome = "Feeding", a = af, j = seq_len(sd$NF)), tibble(outcome = "Entering", a = ad, j = seq_len(sd$ND))) %>% mutate(k = row_number())
need <- read_csv(file.path(FEED_OUT, "results", paste0("psis_pit_", fit, ".csv")), show_col_types = FALSE) %>%
  filter(k > 0.7) %>% mutate(key = paste(outcome, a))   # counts to score
K <- K %>% mutate(need = paste(outcome, a) %in% need$key | (outcome == "Mortality" & paste("24 h share", a) %in% need$key))
cat("counts to score:", sum(K$need), "of", nrow(K), "\n")
kof <- function(o, j) K$k[K$outcome == o][match(j, K$j[K$outcome == o])]
d72o <- n - sd$x72; d24o <- n - sd$x24
yobs <- c(ifelse(o24, -log((n - d24o + 0.5) / (n + 1)), -log((n - d72o + 0.5) / (n + 1))),
          log((d24o[sha] + 0.5) / (d72o[sha] - d24o[sha] + 0.5)), -log((sd$y_f + 0.5) / (sd$n_f + 1)), log(sd$y_d + 0.5) - sd$off_d)
stopifnot(length(yobs) == nrow(K))

one_draw <- function(s) {
  ref <- sim$re_fit(s); re0 <- ref; re0$lx[] <- 0; re0$re0[] <- 0; re0$ref[] <- 0
  q0 <- sim$dist(s, re0); qf <- sim$dist(s, ref)
  Hn0 <- q0$Hn; Hc0 <- q0$Hc; Pf0 <- q0$Hf - q0$Hc; Pd0 <- q0$Hd - q0$Hc; lf0 <- q0$lf
  zfc <- dr("zeta_fc", s); zdc <- dr("zeta_dc", s); lam <- dr("lam_fed", s); lamc <- dr("lam_fed_c", s)
  lamd <- dr("lam_det", s); lamdc <- dr("lam_det_c", s); al <- dr("alpha", s); rh <- dr("rho_h", s)
  aF <- dr("alpha_f", s)[sd$hut_f]; rf <- dr("rho_fed", s)[sd$hut_f]; mc0 <- dr("mu_c0", s); phid <- 1 / dr("isp_det", s)^2
  sg <- c(r0 = dr("sigma_0", s), e0 = dr("sigma_eps0", s), rx = dr("sigma_x", s), ex = dr("sigma_epsx", s), f = dr("sigma_f", s),
          r0f = dr("sigma_0f", s), e0f = dr("sigma_eps0f", s), c0 = dr("sigma_c0", s), cs = dr("sigma_cs", s), ct = dr("sigma_ct", s))
  zv <- list(r0 = dr("z_r0", s), e0 = dr("z_eps0", s), rx = dr("z_rx", s), ex = dr("z_epsx", s), f = dr("z_f", s), r0f = dr("z_r0f", s),
             e0f = dr("z_eps0f", s), c0 = dr("z_c0", s), cs = dr("z_cs", s), ct = dr("z_ct", s))
  # one effect for units with group ids `ids` (site, trial or block): fitted, except the group `gid` takes proposal column nm
  eff <- function(Z, nm, ids, gid) { x <- row(sg[nm] * zv[[nm]][ids], M); if (nm %in% colnames(Z)) { i <- ids == gid; x[, i] <- sg[nm] * Z[, nm] }; x }
  # log-likelihood of every count at site g under proposals Z (columns named by effect) for trial t, block b
  site_ll <- function(Z, g, t, b) {
    ag <- which(si == g); jf <- which(si[af] == g); jd <- which(si[ad] == g)
    E <- exp(eff(Z, "rx", si[ag], g) + eff(Z, "ex", tr[ag], t))
    m72 <- -expm1(-(exp(al + eff(Z, "r0", si[ag], g) + eff(Z, "e0", tr[ag], t)) + E * row(Hn0[ag], M)))
    f <- plogis(row(lf0[ag], M) + eff(Z, "f", tr[ag], t))
    nn <- row(n[ag], M); X72 <- row(sd$x72[ag], M); X24 <- row(sd$x24[ag], M)
    llm <- matrix(0, M, length(ag)); k1 <- !o24[ag]; k2 <- bd[ag]; k3 <- o24[ag]
    if (any(k1)) llm[, k1] <- lbb(X72[, k1], nn[, k1], 1 - m72[, k1], rh)
    if (any(k2)) llm[, k2] <- llm[, k2] + lbb(nn[, k2] - X24[, k2], nn[, k2] - X72[, k2], f[, k2], 1 / (1 + (1 - rh) / rh * m72[, k2]))
    if (any(k3)) llm[, k3] <- lbb(X24[, k3], nn[, k3], 1 - f[, k3] * m72[, k3], rh)
    pf <- llf <- matrix(0, M, length(jf)); mud <- lld <- matrix(0, M, length(jd))
    if (length(jf)) { Ej <- E[, match(af[jf], ag), drop = FALSE]
      B <- exp(row(aF[jf], M) + eff(Z, "r0f", si[af[jf]], g) + eff(Z, "e0f", tr[af[jf]], t))
      pf <- exp(-(B + lam * powz(Ej * row(Pf0[af[jf]], M), zfc[1]) + lamc * powz(Ej * row(Hc0[af[jf]], M), zfc[2])))
      llf <- lbb(row(sd$y_f[jf], M), row(sd$n_f[jf], M), pf, row(rf[jf], M)) }
    if (length(jd)) { Ej <- E[, match(ad[jd], ag), drop = FALSE]
      recd <- eff(Z, "c0", sd$blk_d[jd], b) + eff(Z, "cs", si[ad[jd]], g) + eff(Z, "ct", tr[ad[jd]], t)
      mud <- exp(mc0 + recd + row(sd$off_d[jd], M) - (lamd * powz(Ej * row(Pd0[ad[jd]], M), zdc[1]) + lamdc * powz(Ej * row(Hc0[ad[jd]], M), zdc[2])))
      lld <- matrix(dnbinom(row(sd$y_d[jd], M), size = phid, mu = mud, log = TRUE), M) }
    list(ag = ag, jf = jf, jd = jd, m72 = m72, f = f, pf = pf, mud = mud, llm = llm, llf = llf, lld = lld,
         tot = rowSums(llm) + rowSums(llf) + rowSums(lld))
  }
  prop <- function(fz) { pick <- matrix(runif(M * length(fz)) < 0.5, M)
    Z <- ifelse(pick, matrix(rnorm(M * length(fz)), M), row(fz, M) + 0.5 * matrix(rnorm(M * length(fz)), M)); colnames(Z) <- names(fz)
    list(Z = Z, lw0 = rowSums(dnorm(Z, log = TRUE)) - rowSums(log(0.5 * dnorm(Z) + 0.5 * dnorm(Z, row(fz, M), 0.5)))) }
  # validation: the fitted effects as the only proposal reproduce the fitted quantities
  Yr <- array(NA_real_, c(nrow(K), RR, 2)); ess <- matrix(NA_real_, nrow(K), 2); zm <- matrix(NA_real_, sd$T, 2)
  pick <- function(P, L, ll_unit, kk, sim1) for (mi in 1:2) {
    lw <- P$lw0 + L$tot - if (mi == 1) ll_unit else 0; lw[!is.finite(lw)] <- -Inf; w <- exp(lw - max(lw)); w <- w / sum(w)
    idx <- sample.int(M, RR, replace = TRUE, prob = w); v <- sim1(idx)
    for (q in seq_along(kk)) Yr[kk[q], , mi] <<- v[[q]]; ess[kk, mi] <<- 1 / sum(w^2)
    if (length(kk) && K$outcome[kk[1]] == "Mortality" && mi == 2) zm[tr[K$a[kk[1]]], ] <<- c(sum(w * P$Z[, "e0"]), sum(w * P$Z[, "ex"]))
  }
  for (t in unique(tr)) {
    g <- si[which(tr == t)[1]]; at <- which(tr == t)
    if (t == tr[1]) {   # decomposition check on the first trial: fitted effects reproduce dist()
      fz <- c(r0 = zv$r0[g], rx = zv$rx[g], e0 = zv$e0[t], ex = zv$ex[t], f = zv$f[t]); Z1 <- row(fz, M); colnames(Z1) <- names(fz)
      L1 <- site_ll(Z1, g, t, NA); stopifnot(max(abs(L1$m72[1, ] - qf$m72[L1$ag])) < 1e-9, max(abs(L1$f[1, ] - qf$f[L1$ag])) < 1e-9,
                                             !length(L1$jf) || max(abs(L1$pf[1, ] - qf$pf[L1$jf])) < 1e-9,
                                             !length(L1$jd) || max(abs(L1$mud[1, ] / qf$mud[L1$jd] - 1)) < 1e-9)
    }
    P <- prop(c(r0 = zv$r0[g], rx = zv$rx[g], e0 = zv$e0[t], ex = zv$ex[t], f = zv$f[t])); L <- site_ll(P$Z, g, t, NA)
    for (a in at[K$need[kof("Mortality", at)]]) { ia <- match(a, L$ag); kk <- c(kof("Mortality", a), if (both[a]) kof("24 h share", a))
      pick(P, L, L$llm[, ia], kk, function(idx) {
        mm <- L$m72[idx, ia]; ff <- L$f[idx, ia]; phih <- (1 - rh) / rh; pr <- cbind(ff * mm, (1 - ff) * mm, 1 - mm)
        gm <- matrix(rgamma(3 * RR, shape = pmax(phih * pr, 1e-300)), RR); gm <- gm / rowSums(gm)
        d1 <- rbinom(RR, n[a], gm[, 1]); d2 <- rbinom(RR, n[a] - d1, pmin(gm[, 2] / pmax(gm[, 2] + gm[, 3], 1e-300), 1))
        c(list(if (o24[a]) -log((n[a] - d1 + 0.5) / (n[a] + 1)) else -log((n[a] - d1 - d2 + 0.5) / (n[a] + 1))),
          if (both[a]) list(log((d1 + 0.5) / (d2 + 0.5)))) }) }
    jt <- which(tr[af] == t); jt <- jt[K$need[kof("Feeding", jt)]]
    if (length(jt)) { P <- prop(c(r0f = zv$r0f[g], e0f = zv$e0f[t], rx = zv$rx[g], ex = zv$ex[t])); L <- site_ll(P$Z, g, t, NA)
      for (j in jt) { ij <- match(j, L$jf)
        pick(P, L, L$llf[, ij], kof("Feeding", j), function(idx) {
          phf <- (1 - rf[j]) / rf[j]; p <- pmin(pmax(L$pf[idx, ij], 1e-12), 1 - 1e-12)
          list(-log((rbinom(RR, sd$n_f[j], rbeta(RR, p * phf, (1 - p) * phf)) + 0.5) / (sd$n_f[j] + 1))) }) } }
    for (b in unique(sd$blk_d[tr[ad] == t & K$need[kof("Entering", seq_len(sd$ND))]])) {
      jb <- which(tr[ad] == t & sd$blk_d == b)
      P <- prop(c(c0 = zv$c0[b], cs = zv$cs[g], ct = zv$ct[t], rx = zv$rx[g], ex = zv$ex[t])); L <- site_ll(P$Z, g, t, b)
      for (j in jb[K$need[kof("Entering", jb)]]) { ij <- match(j, L$jd)
        pick(P, L, L$lld[, ij], kof("Entering", j), function(idx) list(log(rnbinom(RR, size = phid, mu = L$mud[idx, ij]) + 0.5) - sd$off_d[j])) } }
  }
  list(Yr = Yr, ess = ess, zm = zm)
}
set.seed(2026); draws <- sample(sim$ndraw, S)
t0 <- Sys.time(); out <- mclapply(draws, function(s) tryCatch(one_draw(s), error = function(e) conditionMessage(e)), mc.cores = CORES, mc.preschedule = FALSE, mc.set.seed = TRUE)
bad <- which(!vapply(out, is.list, logical(1)))
if (length(bad)) { cat("failed draws:", draws[bad], "\n"); print(unique(unlist(out[bad]))); stop("draws failed") }
cat("draws:", S, "in", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n")
saveRDS(list(out = out, draws = draws, K = K), file.path(FEED_OUT, "results", paste0("loo_err_", fit, "_raw.rds")))   # before any summary
pit_of <- function(y, yr) (sum(yr < y) + runif(1) * sum(yr == y)) / length(yr)
res <- map_dfr(1:2, function(mi) {
  Y <- do.call(cbind, lapply(out, function(o) o$Yr[, , mi])); E <- sapply(out, function(o) o$ess[, mi])
  K %>% mutate(mode = c("loo", "full")[mi], pit = vapply(seq_len(nrow(K)), function(i) if (K$need[i]) pit_of(yobs[i], Y[i, ]) else NA_real_, numeric(1)),
               ess_med = apply(E, 1, median, na.rm = TRUE), ess_p05 = apply(E, 1, quantile, 0.05, na.rm = TRUE))
}) %>% filter(need) %>% select(-need) %>% mutate(fit = fit)
write_csv(res, file.path(FEED_OUT, "results", paste0("loo_err_", fit, ".csv")))
z <- function(u) qnorm(pmin(pmax(u, 5e-4), 1 - 5e-4))
options(width = 200)
print(res %>% group_by(outcome, mode) %>% summarise(units = n(), sd_z = round(sd(z(pit)), 2), ks_p = signif(suppressWarnings(ks.test(pit, "punif")$p.value), 2),
                                                    ess_median = round(median(ess_med)), ess_low = round(quantile(ess_med, 0.05)), .groups = "drop") %>% as.data.frame())
zmean <- Reduce(`+`, lapply(out, `[[`, "zm")) / S; mt <- function(nm) colMeans(dr(nm, seq_len(sim$ndraw)))
cat("full-data IS vs MCMC posterior means: z_eps0 cor", round(cor(zmean[, 1], mt("z_eps0"), use = "complete.obs"), 3), "; z_epsx cor", round(cor(zmean[, 2], mt("z_epsx"), use = "complete.obs"), 3), "\n")
