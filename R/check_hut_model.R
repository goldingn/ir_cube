# Posterior predictive checks of the final hut model (#75), one stage per call,
# from the repository root:
#   Rscript R/check_hut_model.R loo     leave-one-out PITs of every count
#   Rscript R/check_hut_model.R panel   the check panel (after loo; about 30
#                                       minutes)
# Both simulate from the final model in R (model_sim(), R/hut_model_functions.R)
# on CORES cores (default 4); the random numbers depend on CORES (one stream per
# worker). Figures of the panel: R/fig_hut_check_panel.R.
suppressMessages({
  library(tidyverse)
  library(parallel)
})
source("R/hut_model_functions.R")
stage <- commandArgs(TRUE)[1]
stopifnot(stage %in% c("loo", "panel"))
# the random numbers depend on CORES (one stream per worker)
CORES <- as.integer(Sys.getenv("CORES", "4"))
RNGkind("L'Ecuyer-CMRG") # reproducible streams in the parallel workers
sim <- model_sim()
sd <- sim$sd
A <- sd$A

# ---- leave-one-out PITs ------------------------------------------------------
# Leave-one-out PITs of the counts for the error-model checks: by
# Pareto-smoothed importance sampling, then, for the counts whose PSIS weights
# are unreliable (Pareto k > 0.7), by integrated leave-one-out. Writes
# temporary/hut_model/results/psis_pit.csv and loo_integrated.csv (and copies in
# STATS).
#
# Leave-one-out PITs of the counts for the error-model checks, by
# Pareto-smoothed importance sampling: each arm's mortality (and its 24 h
# share), feeding and entering count against its leave-one-out predictive
# distribution (loo::psis on minus the count's pointwise log likelihood:
# mortality per arm from mort_ll(), feeding ll_fed_i, entering ll_det_i).
# Replicates: one dataset per posterior draw with the draw's fitted effects
# (R/hut_model_functions.R); statistics as the panel stage; randomised PIT = sum
# of weights over replicates below the observed value (plus U x the weight of
# ties). Pareto k > 0.7 marks counts whose leave-one-out weights are unreliable;
# the integrated leave-one-out scores those.
#
# Integrated leave-one-out PITs for the error-model checks: each count whose
# PSIS leave-one-out is unreliable (Pareto k > 0.7 in
# temporary/hut_model/results/psis_pit.csv, which must exist) scored against its
# predictive distribution with that count left out, so it is not scored against
# effects fitted partly from itself (integrated importance sampling, Li et al.
# 2016). For each of S posterior draws, each trial t (site g) and each outcome,
# M proposals of the site, trial (and block) effects that outcome depends on:
#   mortality and 24 h share: z_r0[g], z_rx[g] (background, exposure; site),
#   z_eps0[t], z_epsx[t], z_f[t] (trial) feeding: z_r0f[g], z_eps0f[t] (feeding
#   baseline), z_rx[g], z_epsx[t] (exposure)
#   entering: z_cs[g], z_ct[t], z_c0[b] (entering baseline; site, trial, the
#   block b of the left-out count), z_rx[g], z_epsx[t]
# from a defensive mixture 0.5 N(0, 1) + 0.5 N(fitted z, 0.5^2) per coordinate,
# with importance weights prior x likelihood of all the site's data except the
# left-out count / proposal (every mortality, feeding and entering count at the
# site); the other effects and all other parameters stay at the draw's values
# (one count moves those little). RR proposals are resampled by the weights and
# the left-out count simulated (Dirichlet-multinomial mortality, beta-binomial
# feeding, negative binomial entering, as R/hut_model_functions.R). Statistics
# as the panel stage; randomised PITs against the S x RR replicates. Proposals
# whose weight is not finite get weight 0.
# Check (mode "full"): the same weights with the left-out count included target
# the fitted-effects posterior, so they should reproduce the fitted-effects
# PITs, and their weighted mean z_eps0[t], z_epsx[t] the MCMC posterior means.
if (stage == "loo") {
  suppressMessages(library(loo))
  # PSIS
  d <- sim$D
  n <- sd$n_a
  sha <- which(sd$has24 == 1 & sd$has72 == 1)
  stat <- sim$count_stats
  K <- bind_rows(
    tibble(outcome = "Mortality", a = seq_len(A)),
    tibble(outcome = "24 h share", a = sha),
    tibble(outcome = "Feeding", a = sd$a_f),
    tibble(outcome = "Entering", a = sd$a_d)
  )
  yobs <- stat(n - sd$x24, n - sd$x72, sd$y_f, sd$y_d)
  LL <- cbind(mort_ll(d, sd)[, c(seq_len(A), sha)], d$ll_fed_i, d$ll_det_i)
  stopifnot(ncol(LL) == nrow(K))
  t0 <- Sys.time()
  set.seed(2026)
  Y <- do.call(
    cbind,
    mclapply(
      seq_len(sim$ndraw),
      function(s) {
        x <- sim$simulate(sim$dist(s, sim$re_fit(s)))
        stat(x$d24, x$d24 + x$d2472, x$fed, x$ent)
      },
      mc.cores = CORES,
      mc.set.seed = TRUE
    )
  ) # units x draws
  cat(
    "replicates:",
    ncol(Y),
    "in",
    round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1),
    "min\n"
  )
  ps <- suppressWarnings(psis(-LL, r_eff = NA))
  W <- exp(weights(ps, log = TRUE, normalize = TRUE)) # draws x units
  pit <- vapply(
    seq_len(nrow(K)),
    function(i) {
      sum(W[, i] * (Y[i, ] < yobs[i])) +
        runif(1) * sum(W[, i] * (Y[i, ] == yobs[i]))
    },
    numeric(1)
  )
  res <- K %>% mutate(pit = pit, k = pareto_k_values(ps))
  write_step(res, "psis_pit.csv")
  ks <- function(u) signif(ks_p(u), 2)
  options(width = 200)
  print(
    res %>%
      group_by(outcome) %>%
      summarise(
        units = n(),
        k_over_0.7 = sum(k > 0.7),
        k_over_1 = sum(k > 1),
        sd_z = round(sd(pit_z(pit)), 2),
        ks_p = ks(pit),
        sd_z_k_ok = round(sd(pit_z(pit[k <= 0.7])), 2),
        ks_p_k_ok = ks(pit[k <= 0.7])
      ) %>%
      as.data.frame()
  )

  # integrated leave-one-out
  S <- 400
  M <- 4000
  RR <- 5
  dr <- sim$dr
  ty <- sd$type_a
  tr <- sd$trial_a
  si <- sd$site_t[tr]
  af <- sd$a_f
  ad <- sd$a_d
  o24 <- sd$has24 == 1 & sd$has72 == 0
  both <- sd$has24 == 1 & sd$has72 == 1
  # units scored: mortality (arms), 24 h share (arms reporting both), feeding
  # and entering observations
  K <- bind_rows(
    tibble(outcome = "Mortality", a = seq_len(A), j = seq_len(A)),
    tibble(outcome = "24 h share", a = sha, j = sha),
    tibble(outcome = "Feeding", a = af, j = seq_len(sd$NF)),
    tibble(outcome = "Entering", a = ad, j = seq_len(sd$ND))
  ) %>%
    mutate(k = row_number())
  need <- read_csv(step_file("psis_pit.csv"), show_col_types = FALSE) %>%
    filter(k > 0.7) %>%
    mutate(key = paste(outcome, a)) # counts to score
  K <- K %>%
    mutate(
      need = paste(outcome, a) %in%
        need$key |
        (outcome == "Mortality" & paste("24 h share", a) %in% need$key)
    )
  cat("counts to score:", sum(K$need), "of", nrow(K), "\n")
  kof <- function(o, j) K$k[K$outcome == o][match(j, K$j[K$outcome == o])]
  stopifnot(length(yobs) == nrow(K))

  one_draw <- function(s) {
    ref <- sim$re_fit(s)
    re0 <- ref
    re0$lx[] <- 0
    re0$re0[] <- 0
    re0$ref[] <- 0
    q0 <- sim$dist(s, re0)
    qf <- sim$dist(s, ref)
    Hn0 <- q0$Hn
    Hc0 <- q0$Hc
    Pf0 <- q0$Hf - q0$Hc
    Pd0 <- q0$Hd - q0$Hc
    lf0 <- q0$lf
    zfc <- dr("zeta_fc", s)
    zdc <- dr("zeta_dc", s)
    lam <- dr("lam_fed", s)
    lamc <- dr("lam_fed_c", s)
    lamd <- dr("lam_det", s)
    lamdc <- dr("lam_det_c", s)
    al <- dr("alpha", s)
    rh <- dr("rho_h", s)
    kap <- (1 - rh) / rh
    aF <- dr("alpha_f", s)[sd$hut_f]
    rf <- dr("rho_fed", s)[sd$hut_f]
    mc0 <- dr("mu_c0", s)
    phid <- 1 / dr("isp_det", s)^2
    sg <- c(
      r0 = dr("sigma_0", s),
      e0 = dr("sigma_eps0", s),
      rx = dr("sigma_x", s),
      ex = dr("sigma_epsx", s),
      f = dr("sigma_f", s),
      r0f = dr("sigma_0f", s),
      e0f = dr("sigma_eps0f", s),
      c0 = dr("sigma_c0", s),
      cs = dr("sigma_cs", s),
      ct = dr("sigma_ct", s)
    )
    zv <- list(
      r0 = dr("z_r0", s),
      e0 = dr("z_eps0", s),
      rx = dr("z_rx", s),
      ex = dr("z_epsx", s),
      f = dr("z_f", s),
      r0f = dr("z_r0f", s),
      e0f = dr("z_eps0f", s),
      c0 = dr("z_c0", s),
      cs = dr("z_cs", s),
      ct = dr("z_ct", s)
    )
    # one effect for units with group ids `ids` (site, trial or block): fitted,
    # except the group `gid` takes proposal column nm
    eff <- function(Z, nm, ids, gid) {
      x <- by_draw(sg[nm] * zv[[nm]][ids], M)
      if (nm %in% colnames(Z)) {
        i <- ids == gid
        x[, i] <- sg[nm] * Z[, nm]
      }
      x
    }
    # log-likelihood of every count at site g under proposals Z (columns named
    # by effect) for trial t, block b
    site_ll <- function(Z, g, t, b) {
      ag <- which(si == g)
      jf <- which(si[af] == g)
      jd <- which(si[ad] == g)
      E <- exp(eff(Z, "rx", si[ag], g) + eff(Z, "ex", tr[ag], t))
      L72 <- exp(al + eff(Z, "r0", si[ag], g) + eff(Z, "e0", tr[ag], t)) +
        E * by_draw(Hn0[ag], M)
      lf <- by_draw(lf0[ag], M) + eff(Z, "f", tr[ag], t)
      llm <- mort_ll(
        list(L72 = L72, lf = lf, rho_h = rh),
        lapply(sd[c("has24", "has72", "n_a", "x24", "x72")], \(v) v[ag])
      )
      m72 <- -expm1(-L72)
      f <- plogis(lf)
      pf <- llf <- matrix(0, M, length(jf))
      mud <- lld <- matrix(0, M, length(jd))
      if (length(jf)) {
        Ej <- E[, match(af[jf], ag), drop = FALSE]
        B <- exp(
          by_draw(aF[jf], M) +
            eff(Z, "r0f", si[af[jf]], g) +
            eff(Z, "e0f", tr[af[jf]], t)
        )
        pf <- exp(
          -(B +
            lam * powz(Ej * by_draw(Pf0[af[jf]], M), zfc[1]) +
            lamc * powz(Ej * by_draw(Hc0[af[jf]], M), zfc[2]))
        )
        llf <- lbb(
          by_draw(sd$y_f[jf], M),
          by_draw(sd$n_f[jf], M),
          pf,
          by_draw((1 - rf[jf]) / rf[jf], M)
        )
      }
      if (length(jd)) {
        Ej <- E[, match(ad[jd], ag), drop = FALSE]
        recd <- eff(Z, "c0", sd$blk_d[jd], b) +
          eff(Z, "cs", si[ad[jd]], g) +
          eff(Z, "ct", tr[ad[jd]], t)
        mud <- exp(
          mc0 +
            recd +
            by_draw(sd$off_d[jd], M) -
            (lamd *
              powz(Ej * by_draw(Pd0[ad[jd]], M), zdc[1]) +
              lamdc * powz(Ej * by_draw(Hc0[ad[jd]], M), zdc[2]))
        )
        lld <- matrix(
          dnbinom(by_draw(sd$y_d[jd], M), size = phid, mu = mud, log = TRUE),
          M
        )
      }
      list(
        ag = ag,
        jf = jf,
        jd = jd,
        m72 = m72,
        f = f,
        pf = pf,
        mud = mud,
        llm = llm,
        llf = llf,
        lld = lld,
        tot = rowSums(llm) + rowSums(llf) + rowSums(lld)
      )
    }
    prop <- function(fz) {
      pick <- matrix(runif(M * length(fz)) < 0.5, M)
      Z <- ifelse(
        pick,
        matrix(rnorm(M * length(fz)), M),
        by_draw(fz, M) + 0.5 * matrix(rnorm(M * length(fz)), M)
      )
      colnames(Z) <- names(fz)
      list(
        Z = Z,
        lw0 = rowSums(dnorm(Z, log = TRUE)) -
          rowSums(log(0.5 * dnorm(Z) + 0.5 * dnorm(Z, by_draw(fz, M), 0.5)))
      )
    }
    # validation: the fitted effects as the only proposal reproduce the fitted
    # quantities
    Yr <- array(NA_real_, c(nrow(K), RR, 2))
    ess <- matrix(NA_real_, nrow(K), 2)
    zm <- matrix(NA_real_, sd$T, 2)
    pick <- function(P, L, ll_unit, kk, sim1) {
      for (mi in 1:2) {
        lw <- P$lw0 + L$tot - if (mi == 1) ll_unit else 0
        lw[!is.finite(lw)] <- -Inf
        w <- exp(lw - max(lw))
        w <- w / sum(w)
        idx <- sample.int(M, RR, replace = TRUE, prob = w)
        v <- sim1(idx)
        for (q in seq_along(kk)) {
          Yr[kk[q], , mi] <<- v[[q]]
        }
        ess[kk, mi] <<- 1 / sum(w^2)
        if (length(kk) && K$outcome[kk[1]] == "Mortality" && mi == 2) {
          zm[tr[K$a[kk[1]]], ] <<- c(sum(w * P$Z[, "e0"]), sum(w * P$Z[, "ex"]))
        }
      }
    }
    for (t in unique(tr)) {
      g <- si[which(tr == t)[1]]
      at <- which(tr == t)
      if (t == tr[1]) {
        # decomposition check on the first trial: fitted effects reproduce
        # dist()
        fz <- c(
          r0 = zv$r0[g],
          rx = zv$rx[g],
          e0 = zv$e0[t],
          ex = zv$ex[t],
          f = zv$f[t]
        )
        Z1 <- by_draw(fz, M)
        colnames(Z1) <- names(fz)
        L1 <- site_ll(Z1, g, t, NA)
        stopifnot(
          max(abs(L1$m72[1, ] - qf$m72[L1$ag])) < 1e-9,
          max(abs(L1$f[1, ] - qf$f[L1$ag])) < 1e-9,
          !length(L1$jf) || max(abs(L1$pf[1, ] - qf$pf[L1$jf])) < 1e-9,
          !length(L1$jd) || max(abs(L1$mud[1, ] / qf$mud[L1$jd] - 1)) < 1e-9
        )
      }
      P <- prop(c(
        r0 = zv$r0[g],
        rx = zv$rx[g],
        e0 = zv$e0[t],
        ex = zv$ex[t],
        f = zv$f[t]
      ))
      L <- site_ll(P$Z, g, t, NA)
      for (a in at[K$need[kof("Mortality", at)]]) {
        ia <- match(a, L$ag)
        kk <- c(kof("Mortality", a), if (both[a]) kof("24 h share", a))
        pick(P, L, L$llm[, ia], kk, function(idx) {
          x <- r_mortality(n[a], L$f[idx, ia], L$m72[idx, ia], kap)
          c(
            list(
              if (o24[a]) {
                hazard_stat(n[a] - x$d24, n[a])
              } else {
                hazard_stat(n[a] - x$d24 - x$d2472, n[a])
              }
            ),
            if (both[a]) list(share_stat(x$d24, x$d2472))
          )
        })
      }
      jt <- which(tr[af] == t)
      jt <- jt[K$need[kof("Feeding", jt)]]
      if (length(jt)) {
        P <- prop(c(
          r0f = zv$r0f[g],
          e0f = zv$e0f[t],
          rx = zv$rx[g],
          ex = zv$ex[t]
        ))
        L <- site_ll(P$Z, g, t, NA)
        for (j in jt) {
          ij <- match(j, L$jf)
          pick(P, L, L$llf[, ij], kof("Feeding", j), function(idx) {
            list(hazard_stat(
              r_fed(sd$n_f[j], L$pf[idx, ij], (1 - rf[j]) / rf[j]),
              sd$n_f[j]
            ))
          })
        }
      }
      for (b in unique(sd$blk_d[
        tr[ad] == t & K$need[kof("Entering", seq_len(sd$ND))]
      ])) {
        jb <- which(tr[ad] == t & sd$blk_d == b)
        P <- prop(c(
          c0 = zv$c0[b],
          cs = zv$cs[g],
          ct = zv$ct[t],
          rx = zv$rx[g],
          ex = zv$ex[t]
        ))
        L <- site_ll(P$Z, g, t, b)
        for (j in jb[K$need[kof("Entering", jb)]]) {
          ij <- match(j, L$jd)
          pick(P, L, L$lld[, ij], kof("Entering", j), function(idx) {
            list(entry_stat(
              rnbinom(RR, size = phid, mu = L$mud[idx, ij]),
              sd$off_d[j]
            ))
          })
        }
      }
    }
    list(Yr = Yr, ess = ess, zm = zm)
  }
  set.seed(2026)
  draws <- sample(sim$ndraw, S)
  t0 <- Sys.time()
  out <- mclapply(
    draws,
    function(s) tryCatch(one_draw(s), error = function(e) conditionMessage(e)),
    mc.cores = CORES,
    mc.preschedule = FALSE,
    mc.set.seed = TRUE
  )
  bad <- which(!vapply(out, is.list, logical(1)))
  if (length(bad)) {
    cat("failed draws:", draws[bad], "\n")
    print(unique(unlist(out[bad])))
    stop("draws failed")
  }
  cat(
    "draws:",
    S,
    "in",
    round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1),
    "min\n"
  )
  pit_of <- function(y, yr) (sum(yr < y) + runif(1) * sum(yr == y)) / length(yr)
  res <- map_dfr(1:2, function(mi) {
    Y <- do.call(cbind, lapply(out, function(o) o$Yr[,, mi]))
    E <- sapply(out, function(o) o$ess[, mi])
    K %>%
      mutate(
        mode = c("loo", "full")[mi],
        pit = vapply(
          seq_len(nrow(K)),
          function(i) if (K$need[i]) pit_of(yobs[i], Y[i, ]) else NA_real_,
          numeric(1)
        ),
        ess_med = apply(E, 1, median, na.rm = TRUE),
        ess_p05 = apply(E, 1, quantile, 0.05, na.rm = TRUE)
      )
  }) %>%
    filter(need) %>%
    select(-need)
  write_step(res, "loo_integrated.csv")
  options(width = 200)
  print(
    res %>%
      group_by(outcome, mode) %>%
      summarise(
        units = n(),
        sd_z = round(sd(pit_z(pit)), 2),
        ks_p = signif(ks_p(pit), 2),
        ess_median = round(median(ess_med)),
        ess_low = round(quantile(ess_med, 0.05)),
        .groups = "drop"
      ) %>%
      as.data.frame()
  )
  zmean <- Reduce(`+`, lapply(out, `[[`, "zm")) / S
  mt <- function(nm) colMeans(dr(nm, seq_len(sim$ndraw)))
  cat(
    "full-data IS vs MCMC posterior means: z_eps0 cor",
    round(cor(zmean[, 1], mt("z_eps0"), use = "complete.obs"), 3),
    "; z_epsx cor",
    round(cor(zmean[, 2], mt("z_epsx"), use = "complete.obs"), 3),
    "\n"
  )
}

# ---- check panel -------------------------------------------------------------
# Posterior predictive checks of the final hut model at the level of a new
# trial, with every replicate simulated from the full model at once. For each of
# R posterior draws: new site effects (shared by the trials of a site), trial
# and experiment-block effects drawn from their fitted distributions (product,
# k, net age and era as fitted), then every count of every arm
# (R/hut_model_functions.R). Statistics are raw-data estimates, computed in the
# same way from the observed and from each replicate dataset:
#   arm hazards: mortality -log((survivors + 0.5) / (n + 1)) at 72 h (24 h if 72
#     h not reported); feeding -log((fed + 0.5) / (n + 1)); entering
#     log((entered + 0.5) / hut-nights); feeding success (fed and alive per
#     hut-night, as the model treats them: entering rate x P(fed) x P(survive))
#     log rate = entering - feeding - mortality.
#   Families of statistics: Arm: each arm's statistic (level: site, trial and
#     exposure effects and the net together) Against control: each treated arm
#     minus its experiment's untreated arm (block; one block per trial for arms
#       with no behavioural counts): killing hazard, feeding hazard, deterrence
#       (minus the log entering ratio) and
#       log feeding-success ratio; mortality at the timepoint both arms report
#       (72 h preferred)
#     Between nets: two treated arms of different types in the same trial and of
#       the same net age: the log ratio of their insecticide hazards, first over
#       second (PBO / pyrethroid-only, dual-AI / pyrethroid-only, dual-AI /
#       PBO), each insecticide hazard the arm's hazard minus that of its
#       experiment's untreated arm (killing, feeding) or the log entering ratio
#       to it (deterrence), floored at FL = 0.02 before the log (arms doing no
#       better than their control); a ratio, so the trial's exposure, which
#       multiplies both, cancels
#     Aged vs new: the same log ratio, an aged arm over a new arm of the same
#     type and product in the same trial
#     Counts left out (the error model): each count's statistic against its
#       leave-one-out predictive distribution: PSIS (the loo stage) where the
#       count's Pareto k <= 0.7, else integrated leave-one-out (the loo stage,
#       its trial's effects redrawn and weighted by the site's other counts);
#       both must have been run. The replicates kept for these units (pred) are
#       counts given the draw's fitted effects. Leave-one-out PITs are close to
#       independent uniform under the model, so the null of these tests uses
#       independent uniforms (one per unit, shared across the tests that contain
#       it). Outcomes: mortality, feeding, entering, and the 24 h share log((24
#       h deaths + 0.5) / (24-72 h deaths + 0.5)) of arms reporting both; one
#       value per count (no averaging).
# Tests: Kolmogorov-Smirnov of the PITs of a family x outcome, overall and by
# every grouping variable (net type or pair, region, hut design, era, dominant
# species, data source, pyrethroid, net age, mortality timepoints reported,
# bioassay mortality k in thirds). Statistics of one site share its effects, so
# each test averages its statistics within site, in the observed data and in
# every replicate alike, and takes one PIT per site (randomised for ties)
# against the replicates: one conditionally independent value per site; tests
# need >= 3 sites.
# Null distribution: RN null datasets, each simulated from one posterior draw
# with new effects, its site PITs taken against M further datasets from the same
# draw (new effects each), then the same tests: it carries the overlap of groups
# and any dependence left, but not the parameter uncertainty, which every
# statistic of a dataset shares (against the posterior predictive, PITs of a
# dataset simulated from one draw all lean the same way).
# Per test, the calibrated 0.05 threshold is the 5% quantile of its null
# p-values; the familywise (min-p) threshold is the 5% quantile of the smallest
# null p-value over the primary tests (below), the others being exploratory.
# Reads temporary/hut_model/results/psis_pit.csv and loo_integrated.csv; writes
# temporary/hut_model/results/check_panel.csv (and a copy in STATS).
if (stage == "panel") {
  R <- 2000
  RN <- 500
  M <- 300
  sim$check(c(1, 4000))

  # arm and trial attributes
  tb <- hut_tables()
  arms <- tb$arms
  stopifnot(nrow(arms) == A)
  kbar <- rep(NA_real_, A)
  kbar[sd$type_a > 0] <- colMeans(sim$D$k)[sd$lat_a[sd$type_a > 0]]
  kcut <- quantile(kbar, c(1, 2) / 3, na.rm = TRUE)
  att <- arms %>%
    transmute(
      a = row_number(),
      arm_id,
      trial,
      product,
      pyrethroid = coalesce(pyrethroid, "none"),
      type = c("Untreated", "Pyrethroid-only", "PBO", "Dual-AI")[sd$type_a + 1],
      age = if_else(sd$age_a > 0, "Aged", "New"),
      reported = case_when(
        sd$has24 == 1 & sd$has72 == 1 ~ "24 and 72 h",
        sd$has72 == 1 ~ "72 h only",
        TRUE ~ "24 h only"
      ),
      kband = case_when(
        is.na(kbar) ~ "untreated",
        kbar < kcut[1] ~ "k lowest third",
        kbar < kcut[2] ~ "k middle third",
        TRUE ~ "k highest third"
      )
    ) %>%
    left_join(
      tb$trials %>% select(trial, site, year, hut_design, dominant_species),
      by = "trial"
    ) %>%
    mutate(
      region = if_else(
        sd$east_s[sd$site_t[sd$trial_a]] == 1,
        "East",
        "West and Central"
      ),
      hut = coalesce(hut_design, "Not known"),
      era = if_else(year < 2015, "Before 2015", "2015 on"),
      species = coalesce(dominant_species, "Not known"),
      source = if_else(str_detect(trial, "^Nash"), "Nash et al.", "Later")
    )
  blk <- rep(NA_integer_, A)
  blk[sd$a_f] <- sd$blk_f
  blk[sd$a_d] <- sd$blk_d
  # arms with no behavioural counts: one block per trial
  blk <- ifelse(is.na(blk), 10000L + sd$trial_a, blk)
  fi <- rep(NA_integer_, A)
  fi[sd$a_f] <- seq_len(sd$NF) # arm -> feeding observation
  di <- rep(NA_integer_, A)
  di[sd$a_d] <- seq_len(sd$ND) # arm -> entering observation

  # arm-level raw statistics from counts (d24, d72 deaths; fed; entered), NA
  # where not reported
  arm_stats <- function(d24, d72, fed, ent) {
    n <- sd$n_a
    H72 <- ifelse(sd$has72 == 1, hazard_stat(n - d72, n), NA)
    H24 <- ifelse(sd$has24 == 1, hazard_stat(n - d24, n), NA)
    Fh <- rep(NA, A)
    Fh[sd$a_f] <- hazard_stat(fed, sd$n_f)
    Er <- rep(NA, A)
    Er[sd$a_d] <- entry_stat(ent, sd$off_d)
    Sh <- ifelse(sd$has24 == 1 & sd$has72 == 1, share_stat(d24, d72 - d24), NA)
    list(H72 = H72, H24 = H24, Fh = Fh, Er = Er, Sh = Sh)
  }
  obs <- arm_stats(sd$n_a - sd$x24, sd$n_a - sd$x72, sd$y_f, sd$y_d)

  # statistic units: family, outcome, the arms (a1 minus a2 for contrasts), the
  # mortality timepoint
  units <- list()
  add <- function(fam, a1, a2 = NA_integer_) {
    tp <- if (is.na(a2)) {
      if_else(sd$has72[a1] == 1, "72", "24")
    } else {
      case_when(
        sd$has72[a1] == 1 & sd$has72[a2] == 1 ~ "72",
        sd$has24[a1] == 1 & sd$has24[a2] == 1 ~ "24",
        TRUE ~ NA_character_
      )
    }
    hasF <- !is.na(fi[a1]) & (is.na(a2) | !is.na(fi[a2]))
    hasD <- !is.na(di[a1]) & (is.na(a2) | !is.na(di[a2]))
    u <- tibble(family = fam, a1, a2, tp)
    bind_rows(
      if (!is.na(tp)) mutate(u, outcome = "Mortality"),
      if (hasF) mutate(u, outcome = "Feeding"),
      if (hasD) mutate(u, outcome = "Entering"),
      if (!is.na(tp) && hasF && hasD) mutate(u, outcome = "Feeding success")
    )
  }
  for (a in seq_len(A)) {
    units[[length(units) + 1]] <- add("Arm", a)
  }
  GF <- "Counts left out"
  for (a in seq_len(A)) {
    units[[length(units) + 1]] <- add(GF, a) %>%
      filter(outcome != "Feeding success")
    if (sd$has24[a] == 1 && sd$has72[a] == 1) {
      units[[length(units) + 1]] <- tibble(
        family = GF,
        a1 = a,
        a2 = NA_integer_,
        tp = "72",
        outcome = "24 h share"
      )
    }
  }
  # each arm's own experiment control: the untreated arm of its block, if it has
  # exactly one
  ctl <- function(a) {
    c0 <- which(blk == blk[a] & sd$type_a == 0)
    if (length(c0) == 1) c0 else NA_integer_
  }
  for (a in which(sd$type_a > 0)) {
    if (!is.na(ctl(a))) {
      units[[length(units) + 1]] <- add("Against control", a, ctl(a))
    }
  }
  pairs <- list(c(2, 1), c(3, 1), c(3, 2))
  for (j in unique(sd$trial_a)) {
    for (pp in pairs) {
      a1s <- which(sd$trial_a == j & sd$type_a == pp[1])
      a2s <- which(sd$trial_a == j & sd$type_a == pp[2])
      for (a1 in a1s) {
        for (a2 in a2s) {
          if (sd$age_a[a1] == sd$age_a[a2]) {
            units[[length(units) + 1]] <- add("Between nets", a1, a2)
          }
        }
      }
    }
  }
  for (a1 in which(sd$type_a > 0 & sd$age_a > 0)) {
    a2s <- which(
      sd$trial_a == sd$trial_a[a1] &
        sd$type_a == sd$type_a[a1] &
        sd$age_a == 0 &
        arms$product == arms$product[a1]
    )
    for (a2 in a2s) {
      units[[length(units) + 1]] <- add("Aged vs new", a1, a2)
    }
  }
  # ratio families: each arm's own experiment control, which must report the
  # same mortality timepoint and the outcome
  U <- bind_rows(units) %>%
    mutate(
      c1 = map_int(a1, ctl),
      c2 = map_int(a2, \(a) if (is.na(a)) NA_integer_ else ctl(a))
    )
  rat <- c("Between nets", "Aged vs new")
  okc <- function(c, outcome, tp) {
    !is.na(c) &
      case_when(
        outcome == "Mortality" ~ if_else(
          tp == "72",
          sd$has72[c] == 1,
          sd$has24[c] == 1
        ),
        outcome == "Feeding" ~ !is.na(fi[c]),
        outcome == "Entering" ~ !is.na(di[c]),
        TRUE ~ FALSE
      )
  }
  U <- U %>%
    filter(!family %in% rat | (okc(c1, outcome, tp) & okc(c2, outcome, tp))) %>%
    mutate(u = row_number())
  FL <- 0.02
  cat("statistics:", nrow(U), "\n")
  print(
    count(U, family, outcome) %>%
      pivot_wider(names_from = outcome, values_from = n)
  )

  # statistic of every unit from arm statistics (sign: contrasts as effects,
  # larger = stronger net effect for killing, feeding and deterrence; feeding
  # success as the log ratio, more negative = more protection)
  ustat <- function(st) {
    H <- ifelse(U$tp == "72", st$H72[U$a1], st$H24[U$a1])
    H2 <- ifelse(U$tp == "72", st$H72[U$a2], st$H24[U$a2])
    S1 <- st$Er[U$a1] - st$Fh[U$a1] - H
    S2 <- st$Er[U$a2] - st$Fh[U$a2] - H2
    lvl <- U$family %in% c("Arm", GF)
    Hc1 <- ifelse(U$tp == "72", st$H72[U$c1], st$H24[U$c1])
    Hc2 <- ifelse(U$tp == "72", st$H72[U$c2], st$H24[U$c2])
    ins <- function(x1, x2) log(pmax(x1, FL)) - log(pmax(x2, FL))
    r <- case_when(
      U$outcome == "Mortality" ~ ins(H - Hc1, H2 - Hc2),
      U$outcome == "Feeding" ~ ins(
        st$Fh[U$a1] - st$Fh[U$c1],
        st$Fh[U$a2] - st$Fh[U$c2]
      ),
      U$outcome == "Entering" ~ ins(
        st$Er[U$c1] - st$Er[U$a1],
        st$Er[U$c2] - st$Er[U$a2]
      ),
      TRUE ~ NA_real_
    )
    if_else(
      U$family %in% rat,
      r,
      case_when(
        U$outcome == "24 h share" ~ st$Sh[U$a1],
        U$outcome == "Mortality" ~ if_else(lvl, H, H - H2),
        U$outcome == "Feeding" ~ if_else(
          lvl,
          st$Fh[U$a1],
          st$Fh[U$a1] - st$Fh[U$a2]
        ),
        U$outcome == "Entering" ~ if_else(
          lvl,
          st$Er[U$a1],
          -(st$Er[U$a1] - st$Er[U$a2])
        ),
        TRUE ~ if_else(lvl, S1, S1 - S2)
      )
    )
  }
  y_obs <- ustat(obs)
  stopifnot(all(is.finite(y_obs)))

  # replicates: new sites, trials, arms and blocks for each of R posterior
  # draws, all counts simulated together
  set.seed(2026)
  draws <- sample(sim$ndraw, R)
  # (counts given fitted effects: a second dataset from the same draw with its
  # fitted effects)
  gf <- U$family == GF
  rep_one <- function(s) {
    st <- function(re) {
      x <- sim$simulate(sim$dist(s, re))
      ustat(arm_stats(x$d24, x$d24 + x$d2472, x$fed, x$ent))
    }
    ifelse(gf, st(sim$re_fit(s)), st(sim$re_new(s)))
  }
  t0 <- Sys.time()
  Y <- do.call(
    cbind,
    mclapply(draws, rep_one, mc.cores = CORES, mc.set.seed = TRUE)
  ) # units x R
  cat(
    "replicates:",
    R,
    "in",
    round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1),
    "min\n"
  )

  # tests: a family x outcome, overall and by each grouping variable. Statistics
  # of one site share its effects, so each test averages its statistics within
  # site (the same in every replicate) and takes one PIT per site: conditionally
  # independent values, one per site
  vars <- c(
    "type",
    "region",
    "hut",
    "era",
    "species",
    "source",
    "pyrethroid",
    "age",
    "reported",
    "kband",
    "untreated_hut"
  )
  U <- U %>%
    left_join(att %>% rename_with(~ paste0(.x, "1"), -a), by = c(a1 = "a")) %>%
    mutate(
      type = if_else(
        family == "Between nets",
        paste(type1, "/", att$type[a2]),
        type1
      )
    ) # net type, or pair
  for (v in setdiff(vars, c("type", "untreated_hut"))) {
    U[[v]] <- U[[paste0(v, "1")]]
  }
  U$untreated_hut <- if_else(
    U$family == "Arm" & U$type1 == "Untreated",
    U$hut1,
    NA_character_
  ) # baseline by hut design
  tests <- U %>%
    group_by(family, outcome) %>%
    group_modify(function(g, k) {
      out <- list(tibble(var = "All", level = "All", idx = list(g$u)))
      for (v in vars) {
        out <- c(
          out,
          list(
            g %>%
              group_by(level = .data[[v]]) %>%
              summarise(idx = list(u), .groups = "drop") %>%
              filter(!is.na(level)) %>%
              mutate(var = v)
          )
        )
      }
      bind_rows(out)
    }) %>%
    ungroup() %>%
    mutate(key = map_chr(idx, ~ paste(sort(.x), collapse = ","))) %>%
    distinct(family, outcome, key, .keep_all = TRUE) %>%
    # a grouping that repeats a group already tested adds nothing
    select(-key) %>%
    mutate(
      site = map(
        idx,
        ~ factor(if_else(
          U$family[.x] == GF,
          paste("arm", U$a1[.x]),
          U$site1[.x]
        ))
      ),
      n_units = lengths(idx),
      n = map_int(site, nlevels)
    ) %>%
    filter(n >= 3)
  # primary tests, one set per model component, which carry the familywise
  # threshold; the rest are exploratory (calibrated 0.05 only):
  #   error model: counts given fitted effects, each outcome (mortality, 24 h
  #   share, feeding, entering) by net type baseline: untreated arms, each
  #   outcome (mortality, feeding, entering), all sites and by hut design
  #   exposure: against control, each outcome by net type and by era
  #   net structure: between nets, each outcome by pair; aged vs new, each
  #   outcome
  o3 <- c("Mortality", "Feeding", "Entering")
  tests <- tests %>%
    mutate(
      component = case_when(
        family == GF &
          var == "type" &
          outcome %in% c(o3, "24 h share") ~ "Error model",
        family == "Arm" &
          ((var == "type" & level == "Untreated") | var == "untreated_hut") &
          outcome %in% o3 ~ "Baseline",
        family == "Against control" &
          var %in% c("type", "era") &
          outcome %in% o3 ~ "Exposure",
        family == "Between nets" &
          var == "type" &
          outcome %in% o3 ~ "Net structure",
        family == "Aged vs new" &
          var == "All" &
          outcome %in% o3 ~ "Net structure"
      ),
      primary = !is.na(component)
    )
  cat("tests:", nrow(tests), "; primary:", sum(tests$primary), "\n")
  agg <- function(v, t) {
    i <- tests$idx[[t]]
    g <- tests$site[[t]]
    rowsum(v[i, , drop = FALSE], g) / as.vector(table(g))
  }
  pit_of <- function(y, Yref) {
    (rowSums(Yref < y) + runif(length(y)) * rowSums(Yref == y)) / ncol(Yref)
  }
  set.seed(7)
  # leave-one-out PITs of the error-model units: PSIS where Pareto k <= 0.7,
  # else integrated
  lp <- read_csv(step_file("psis_pit.csv"), show_col_types = FALSE)
  li <- read_csv(step_file("loo_integrated.csv"), show_col_types = FALSE) %>%
    filter(mode == "loo")
  lk <- lp %>%
    left_join(
      li %>% select(outcome, a, pit_i = pit),
      by = c("outcome", "a")
    ) %>%
    mutate(
      pit_loo = if_else(k <= 0.7, pit, pit_i),
      method = if_else(k <= 0.7, "PSIS", "integrated")
    )
  stopifnot(!anyNA(lk$pit_loo))
  mi <- match(paste(U$outcome, U$a1), paste(lk$outcome, lk$a))
  lpit <- if_else(U$family == GF, lk$pit_loo[mi], NA_real_)
  stopifnot(!anyNA(lpit[U$family == GF]))
  cat(
    "error-model units: PSIS",
    sum(lk$method == "PSIS"),
    "; integrated (Pareto k > 0.7)",
    sum(lk$method == "integrated"),
    "\n"
  )
  gord <- function(t) {
    i <- tests$idx[[t]]
    i[order(paste("arm", U$a1[i]))]
  } # the units in the order of the test's site levels
  tests$pit <- lapply(seq_len(nrow(tests)), function(t) {
    if (tests$family[t] == GF) {
      lpit[gord(t)]
    } else {
      pit_of(agg(matrix(y_obs), t)[, 1], agg(Y, t))
    }
  })
  tests$p <- vapply(tests$pit, ks_p, numeric(1))
  # null: RN datasets, each from one posterior draw with new effects, its site
  # PITs against M datasets from the same draw
  null_one <- function(s) {
    Yr <- vapply(seq_len(M + 1), function(i) rep_one(s), numeric(nrow(U)))
    un <- runif(nrow(U))
    vapply(
      seq_len(nrow(tests)),
      function(t) {
        if (tests$family[t] == GF) {
          ks_p(un[tests$idx[[t]]])
        } else {
          a <- agg(Yr, t)
          ks_p(pit_of(a[, 1], a[, -1, drop = FALSE]))
        }
      },
      numeric(1)
    )
  }
  t0 <- Sys.time()
  Pnull <- do.call(
    cbind,
    mclapply(
      sample(sim$ndraw, RN),
      null_one,
      mc.cores = CORES,
      mc.set.seed = TRUE
    )
  ) # tests x RN
  cat(
    "null datasets:",
    RN,
    "x",
    M + 1,
    "in",
    round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1),
    "min\n"
  )
  tests$thr05 <- apply(Pnull, 1, quantile, 0.05)
  thr_adj <- unname(quantile(
    apply(Pnull[tests$primary, , drop = FALSE], 2, min),
    0.05
  )) # familywise over the primary tests
  tests <- tests %>%
    mutate(
      fail = factor(
        case_when(
          primary & p < thr_adj ~ "Fails (adjusted)",
          p < thr05 ~ "Fails (0.05, calibrated)",
          TRUE ~ "Passes"
        ),
        c("Passes", "Fails (0.05, calibrated)", "Fails (adjusted)")
      ),
      mean_z = vapply(pit, \(u) mean(pit_z(u)), numeric(1))
    )
  write_step(
    tests %>% select(-idx, -site, -pit) %>% mutate(thr_adj = thr_adj),
    "check_panel.csv"
  )
  cat(
    "\n==",
    FIT,
    ": familywise threshold",
    signif(thr_adj, 3),
    "over",
    sum(tests$primary),
    "primary tests\n"
  )
  options(width = 200)
  print(
    tests %>%
      filter(primary) %>%
      transmute(
        component,
        family,
        outcome,
        var,
        level,
        sites = n,
        p = signif(p, 2),
        thr05 = signif(thr05, 2),
        fail
      ) %>%
      as.data.frame()
  )
  print(
    tests %>%
      filter(var == "All") %>%
      transmute(
        family,
        outcome,
        sites = n,
        units = n_units,
        p = signif(p, 2),
        thr05 = signif(thr05, 2),
        fail
      ) %>%
      as.data.frame()
  )
  cat("\nfailing groups (calibrated 0.05 or adjusted):\n")
  print(
    tests %>%
      filter(fail != "Passes", var != "All") %>%
      arrange(p) %>%
      transmute(
        family,
        outcome,
        var,
        level,
        sites = n,
        units = n_units,
        mean_z = round(mean_z, 2),
        p = signif(p, 2),
        thr05 = signif(thr05, 2),
        fail
      ) %>%
      as.data.frame()
  )
}
