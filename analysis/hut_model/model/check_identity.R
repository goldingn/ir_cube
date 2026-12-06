# Identity check of model/hut_model.stan against the development model (share_v1/joint_cond.stan at commit DEV_REV of
# branch epi-impact) and its Stan data: the final fit and the four k-form fits. At NPTS posterior draws of each fit,
# both models' log density and gradient (unconstrained scale, with Jacobians) must agree:
#   lp: log density of the development model minus that of this model, less the prior (and Jacobian) of the parameters
#       the development model carries but does not use (dropped here: z_e, sigma_xi, rho_f, and eta0, eta1, eta_chl
#       where the k form does not use them), which should be 0;
#   grad: the gradient over the shared parameters, relative difference |g - g0| / (1 + |g0|);
#   tp: the transformed parameters and generated quantities of both models (absolute difference; L72 and the net
#       hazards of PBO arms are excluded for the Churcher et al. forms, whose PBO arms carry no likelihood);
#   draws: those values against the saved draws of the fit, where the draws are from this fit (relative difference;
#       the hazards and log-likelihoods only where the draws hold the resistance scaling lr_main).
# This model's data: the Stan data in CLEAN_DATA (default HUT_OUT/stan_data, <fit>.rds), with temper = 1 where absent;
# their differences from the development data with the switch fields dropped (data/FIELDS.md) and k_form from pyr_form
# and chf are listed (where they differ, the check is run with both). Parameters the saved draws do not hold (z_d, z_e; the k-form fits' resistance scaling when
# their draws are from an earlier fit) are drawn at random on the unconstrained scale.
#   Rscript analysis/hut_model/model/check_identity.R      (environment: DEV_OUT the development share_v1 output
#   folder, DEV_REV the development commit, CLEAN_DATA, NPTS)
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
source(file.path(HUT, "model/stan_model.R"))
DEV_OUT <- path.expand(Sys.getenv("DEV_OUT", "~/ir_cube_checks/2026-11-30_epi_impact/dual_ai/share_v1"))
DEV_REV <- Sys.getenv("DEV_REV", "984a2ea")
CLEAN_DATA <- path.expand(Sys.getenv("CLEAN_DATA", file.path(HUT_OUT, "stan_data")))
NPTS <- as.integer(Sys.getenv("NPTS", "300"))

# the development model, from git
dev_dir <- out_dir("models", paste0("dev_", DEV_REV))
dev_file <- file.path(dev_dir, "joint_cond.stan")
if (!file.exists(dev_file)) {
  code <- system2("git", c("-C", HUT, "show", paste0(DEV_REV, ":analysis/hut_model/share_v1/joint_cond.stan")), stdout = TRUE)
  writeLines(code, dev_file)
}
rstan_options(auto_write = TRUE)
m0 <- stan_model(dev_file)
m1 <- hut_stan_model()

fields <- c("T", "S", "site_t", "era_t", "fun_t", "east_s", "P", "year_p", "site_p", "I", "ref_i", "R", "r_s", "free_a",
            "free_b", "L", "pop_l", "pyr_l", "NB", "lat_b", "N_b", "X_b", "rho_b", "NN", "NLOC", "NG", "W_g", "grp_n",
            "loc_n", "pyr_n", "t_n", "N_n", "X_n", "rho_n", "A", "type_a", "trial_a", "lat_a", "age_a", "n_a", "has24",
            "has72", "x24", "x72", "NP", "prod_a", "k_form", "NBS", "knots_s", "c1_mean", "chf_v", "temper_pbo", "NBK",
            "NF", "a_f", "blk_f", "n_f", "y_f", "NH", "hut_f", "ND", "a_d", "blk_d", "y_d", "off_d", "temper")
fin <- readRDS(file.path(HUT_OUT, "stan_data/final_dev.rds"))
clean_data <- function(d) {
  d$k_form <- if (d$chf > 0) 2L + d$chf else if (d$pyr_form == 5) 1L else 2L
  if (length(d$fun_t) == 0) d$fun_t <- fin$fun_t
  d$temper <- 1
  d[fields]
}

fx <- function(m, d) sampling(m, data = d, chains = 1, iter = 1, algorithm = "Fixed_param", refresh = 0, seed = 1)
# names of the elements of the unconstrained parameter vector (every parameter here is real-valued, scalar or 1-d)
upar_names <- function(f) {
  n <- get_num_upars(f); out <- character(0)
  for (p in f@model_pars) {
    if (length(out) == n) break
    len <- prod(f@par_dims[[p]])
    out <- c(out, if (len == 1) p else if (len > 0) paste0(p, "[", seq_len(len), "]"))   # one element: the bare name
  }
  out
}
par_names <- function(f) unique(sub("\\[.*", "", upar_names(f)))

# log prior + log Jacobian of the development model's parameters that this model drops
dropped_lp <- function(p, nms) sum(vapply(nms, function(v) {
  x <- p[[v]]
  switch(v, z_e = sum(dnorm(x, log = TRUE)),
         sigma_xi = dnorm(x, 0, 1, log = TRUE) + log(2) + log(x),
         eta0 = , eta1 = , eta_chl = dnorm(x, 0, 1.5, log = TRUE) + log(2) + log(x),
         rho_f = dnorm(qlogis(x), qlogis(0.15), 1, log = TRUE),
         stop("unexpected dropped parameter ", v))
}, 0))

# a development-model point from draw s: parameters from the draws, raw parameters recovered from their transforms,
# the rest from the sampler's random initial values
dev_point <- function(f0, d0, dr, s) {
  p <- get_inits(f0)[[1]]                   # a valid point; z_d and z_e, which no fit saves, at random
  p$z_d[] <- rnorm(length(p$z_d)); p$z_e[] <- rnorm(length(p$z_e))
  row <- function(x) if (length(dim(x)) <= 1) x[s] else x[s, ]
  for (v in intersect(par_names(f0), names(dr))) if (length(row(dr[[v]])) == length(p[[v]])) p[[v]][] <- row(dr[[v]])
  sg <- function(v) row(dr[[v]])
  p$m_free[] <- sg("m")[-d0$ref_i]
  mu <- sg("mu"); be <- sg("beta"); ls <- sg("lev_s"); ss <- sg("slope_s")
  mr <- ifelse(d0$r_s > 0, mu[pmax(d0$r_s, 1)], mean(mu)); br <- ifelse(d0$r_s > 0, be[pmax(d0$r_s, 1)], mean(be))
  p$z_a[d0$free_a == 1] <- ((ls - mr) / sg("sigma_a"))[d0$free_a == 1]
  p$z_b[d0$free_b == 1] <- ((ss - br) / sg("sigma_g"))[d0$free_b == 1]
  if (is.null(dr$delta_E)) p$delta_E[] <- qlogis(sg("phi_E")) - qlogis(sg("phi"))
  # variance and share; the raw site and trial effects (the rotation at single-trial sites is its own inverse)
  nt <- tabulate(d0$site_t, d0$S); j1 <- sapply(seq_len(d0$S), function(s) max(c(0, which(d0$site_t == s))))
  for (h in c("0", "x")) {
    sv <- sg(paste0("sigma_", h)); se <- sg(paste0("sigma_eps", h)); V <- sv^2 + se^2; sh <- sv^2 / V
    p[[paste0("V_", h)]][] <- V; p[[paste0("s_", h)]][] <- sh
    zs <- sg(if (h == "0") "z_r0" else "z_rx"); zt <- sg(if (h == "0") "z_eps0" else "z_epsx")
    rs <- zs; rt <- zt
    for (s1 in which(nt == 1)) {
      j <- j1[s1]
      rs[s1] <- sqrt(sh) * zs[s1] + sqrt(1 - sh) * zt[j]
      rt[j] <- sqrt(1 - sh) * zs[s1] - sqrt(sh) * zt[j]
    }
    p[[if (h == "0") "z_r0_raw" else "z_rx_raw"]][] <- rs; p[[if (h == "0") "z_eps0_raw" else "z_epsx_raw"]][] <- rt
  }
  if (!is.null(dr$c_spl)) {
    cs <- sg("c_spl"); ta <- sg("tau_s")
    p$tau_s[] <- ta; p$dz_s[] <- diff(cs) / ta; p$c_anc_s[] <- cs[min(4, length(cs))]
  }
  p
}

# p's parameters of fit f (every declared parameter, empty ones included, those the development model lacks, empty
# here, too), in f's shapes
shape <- function(p, f) sapply(names(get_inits(f)[[1]]), function(v) {
  dm <- f@par_dims[[v]]; x <- as.numeric(p[[v]]); if (length(dm) == 0) x else array(x, dim = dm) }, simplify = FALSE)

check_fit <- function(name, d0, d1, draws_file, same_fit) {
  f0 <- fx(m0, d0); f1 <- fx(m1, d1)
  dr <- readRDS(draws_file)$draws
  n0 <- upar_names(f0); n1 <- upar_names(f1)
  stopifnot(all(n1 %in% n0))
  drop <- setdiff(par_names(f0), par_names(f1))
  pbo_chf <- d1$k_form >= 3 & d1$type_a == 2
  # quantities that depend on the resistance scaling, which fits saved without lr_main leave unknown
  hz <- c("L72", "Hn", "Hc", "Hf", "Hd", "lc_d", "ll_pyr", "ll_pbo", "ll_dual", "ll_untr", "ll_fed_i", "ll_det_i")
  nd <- length(dr$alpha); idx <- round(seq(1, nd, length.out = NPTS))
  set.seed(2026)
  res <- t(sapply(idx, function(s) {
    p <- dev_point(f0, d0, dr, s)
    u0 <- unconstrain_pars(f0, p)
    u1 <- unconstrain_pars(f1, shape(p, f1))
    stopifnot(max(abs(u1 - u0[match(n1, n0)])) < 1e-12)
    g0 <- grad_log_prob(f0, u0); g1 <- grad_log_prob(f1, u1)
    lp0 <- attr(g0, "log_prob"); lp1 <- attr(g1, "log_prob")
    g0s <- g0[match(n1, n0)]
    q0 <- constrain_pars(f0, u0); q1 <- constrain_pars(f1, u1)
    tp <- setdiff(intersect(names(q1), names(q0)), par_names(f1))
    dtp <- sapply(tp, function(v) {
      a <- as.vector(q1[[v]]); b <- as.vector(q0[[v]])
      if (length(a) != length(b)) return(NA)
      if (v %in% c("L72", "Hn", "Hf", "Hd") && length(a) == d1$A) { a <- a[!pbo_chf]; b <- b[!pbo_chf] }
      if (v == "ll_pbo" && any(pbo_chf)) return(0)
      max(c(0, abs(a - b)))
    })
    ddr <- if (same_fit) {
      v <- intersect(setdiff(names(dr), par_names(f1)), names(q1))
      if (!is.null(q1$lr_main) && length(q1$lr_main) && is.null(dr$lr_main)) v <- setdiff(v, hz)
      max(sapply(v, function(w) { x <- dr[[w]]; a <- if (length(dim(x)) <= 1) x[s] else x[s, ]
        b <- as.vector(q1[[w]]); if (length(a) != length(b)) return(NA)
        if (w %in% c("L72", "Hn", "Hf", "Hd")) { a <- a[!pbo_chf]; b <- b[!pbo_chf] }
        if (w == "ll_pbo" && any(pbo_chf)) return(0)
        max(abs(a - b) / (1 + abs(a))) }), na.rm = TRUE)
    } else NA
    c(lp = lp0 - lp1 - dropped_lp(p, drop), lp0 = lp0, grad = max(abs(g1 - g0s) / (1 + abs(g0s))),
      tp = max(dtp, na.rm = TRUE), draws = ddr)
  }))
  tibble::tibble(fit = name, data = attr(d1, "src"), draws = basename(draws_file), points = nrow(res), dropped = paste(drop, collapse = " "),
                 max_abs_lp = max(abs(res[, "lp"])), median_lp = median(res[, "lp0"]), max_rel_grad = max(res[, "grad"]),
                 max_abs_tp = max(res[, "tp"]), max_rel_draws = max(res[, "draws"]))
}

# the clean data: CLEAN_DATA/<fit>.rds, and the development data with the switch fields dropped where they differ
clean_sets <- function(fit, d0) {
  dd <- clean_data(d0); attr(dd, "src") <- "dev, switches dropped"
  f <- file.path(CLEAN_DATA, paste0(fit, ".rds"))
  if (!file.exists(f)) return(list(dd))
  dc <- readRDS(f)
  if (is.null(dc[["temper"]])) { cat(fit, ": no temper field in", f, "- set to 1\n"); dc$temper <- 1 }
  miss <- setdiff(fields, names(dc)); if (length(miss)) stop(fit, ": fields missing from ", f, ": ", paste(miss, collapse = " "))
  diff <- fields[!mapply(function(a, b) isTRUE(all.equal(as.vector(a), as.vector(b), tolerance = 0)), dc[fields], dd[fields])]
  cat(fit, ": clean data", f, if (length(diff)) paste("differs from the development data in:", paste(diff, collapse = " ")) else
    "identical to the development data without the switch fields", "\n")
  dc <- dc[fields]; attr(dc, "src") <- basename(dirname(dirname(f)))
  if (length(diff)) list(dc, dd) else list(dc)
}

kf <- c(kform_spline = "spl", kform_linear = "lin", kform_churcher_fixed = "cfix", kform_churcher_refit = "cfree")
out <- NULL
for (d1 in clean_sets(FIT, fin)) out <- rbind(out, check_fit(FIT, fin, d1, file.path(HUT_OUT, "fits", paste0(FIT, ".rds")), TRUE))
for (m in names(kf)) {
  d0 <- readRDS(file.path(DEV_OUT, "runpod/data", paste0("kf_", kf[[m]], "_fin.rds")))
  # draws of this fit (in the fits folder, or still in the job folder that ran it), else of the earlier k-form fit
  ff <- file.path(DEV_OUT, c("fits", "jobs/box_kform_fin/fits"), paste0("kf_", kf[[m]], "_fin.rds"))
  same <- any(file.exists(ff))
  ff <- if (same) ff[file.exists(ff)][1] else file.path(DEV_OUT, "fits", paste0("kf_", kf[[m]], "_v7.rds"))
  for (d1 in clean_sets(m, d0)) out <- rbind(out, check_fit(m, d0, d1, ff, same))
}
options(width = 250)
print(as.data.frame(out), digits = 3)
