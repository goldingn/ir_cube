# Is each greta model the Stan model? The log density the samplers target (on the free state, with the log
# Jacobians of the transforms) and its gradient, from Stan (rstan log_prob, grad_log_prob, adjust_transform = TRUE,
# on the compiled joint_cond model) and from greta (model.R), at the 200 posterior points of stan_points.R and at
# points off the posterior, for the model (weight 1) and tempered (the hut arms' likelihood to the power 0.3 and
# 0.02 in both: Stan's temper_untr, temper_pyr, temper_dual, and temper_pbo for feedfin; greta's weight).
# Both include every normalising constant except two known, parameter-free or separable differences:
#   - Stan's nearby-bioassay term is the beta-binomial kernel (q-free constants dropped); greta's is the full
#     beta-binomial, larger by sum(lchoose(N, X) + lgamma(phi_n) - lgamma(N + phi_n)), phi_n = (1 - rho_n) / rho_n;
#   - Stan's prior-only parameters, which the greta model leaves out (model.R's header), add their own normalised
#     prior (with Jacobian) at their values; greta has no such coordinates.
# So greta - (Stan - prior-only terms + nearby constant) should be rounding, and so should the gradient on the
# shared coordinates. 2 TensorFlow threads, < 3 GB.
#   Rscript analysis/hut_model/greta_final/check_density.R [fit ...]   (from the repository root)
# Writes outputs/check_density_<fit>.csv (one row per point and weight).
# With environment GRETA_POINTS=<job> (one fit), the points are instead 200 posterior draws of that greta fit (its
# traced draws, as Stan's parameters; Stan's prior-only parameters at a Stan point's values), and greta's log density
# is that job's own model.R's (outputs/check_density_<fit>_at_<job>.csv).
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
source(file.path(HUT, "..", "..", "R", "greta_setup.R"))
start_greta(threads = 2)
suppressMessages(library(rstan))
GF <- file.path(HUT_OUT, "greta_final")
greta_points <- Sys.getenv("GRETA_POINTS", "")
source(if (nzchar(greta_points)) file.path(GF, "jobs", greta_points, "model.R") else file.path(HUT, "greta_final", "model.R"))
fits <- read.csv(file.path(GF, "data", "fits.csv"))
which_fits <- if (length(commandArgs(TRUE))) commandArgs(TRUE) else fits$fit
sm <- readRDS(file.path(SV_OUT, "jobs/box_kform_fin/joint_cond.rds"))
tf <- tensorflow::tf
`%as%` <- tensorflow::`%as%`

# greta variable -> Stan parameter and elements (NULL: all), and the free-scale transform
stan_of <- list(lr_east = list("lr_main", 3), lr_funestus = list("lr_main", 4), lr_feed = list("lr_main", 1),
                lr_enter = list("lr_main", 2), logit_rho_h = list("rho_h", NULL),
                logit_rho_fed = list("rho_fed", NULL))
log_scale <- c("sigma_a", "sigma_g", "sigma_d", "sigma_c", "V_0", "V_x", "T_half", "eta_chl", "sigma_nu", "tau_s", "dz_s",
               "eta0", "eta1", "ell_B", "chf_a", "chf_b", "sigma_f", "sigma_0f", "sigma_eps0f", "lam_fed", "lam_fed_c",
               "zeta_fc", "sigma_c0", "sigma_cs", "sigma_ct", "lam_det", "lam_det_c", "zeta_dc", "isp_det")
logit_scale <- c("s_0", "s_x", "phi", "logit_rho_h", "logit_rho_fed")
# Site and trial SD pairs that greta samples as total variance V and share s, with single-trial sites' raw effects
# rotated (model.R; Stan samples the SDs and the effects): greta variables and their Stan counterparts. From Stan's
# point: V = sigma_site^2 + sigma_trial^2, s = sigma_site^2 / V, and the raw effects the inverse rotation (the rotation
# is its own inverse). On the free scales, (log V, logit s) -> (log sigma_site, log sigma_trial) has Jacobian
# determinant -1/4 and the rotation 1, so greta's log density is Stan's minus log 4 per pair.
sd_pairs <- list(list(V = "V_0f", s = "s_0f", raw_site = "z_r0f_raw", raw_trial = "z_eps0f_raw",
                      sigma_site = "sigma_0f", sigma_trial = "sigma_eps0f", z_site = "z_r0f", z_trial = "z_eps0f"),
                 list(V = "V_c", s = "s_c", raw_site = "z_cs_raw", raw_trial = "z_ct_raw",
                      sigma_site = "sigma_cs", sigma_trial = "sigma_ct", z_site = "z_cs", z_trial = "z_ct"))
pair_free <- function(pair, role, p, d) {
  s1 <- p[[pair$sigma_site]]^2
  V <- s1 + p[[pair$sigma_trial]]^2
  s <- s1 / V
  z_site <- as.vector(p[[pair$z_site]])
  z_trial <- as.vector(p[[pair$z_trial]])
  single <- which(tabulate(d$site_t, d$S) == 1)
  j1 <- match(single, d$site_t)
  switch(role,
         V = log(V), s = qlogis(s),
         raw_site = replace(z_site, single, sqrt(s) * z_site[single] + sqrt(1 - s) * z_trial[j1]),
         raw_trial = replace(z_trial, j1, sqrt(1 - s) * z_site[single] - sqrt(s) * z_trial[j1]))
}
pair_role <- function(name) {
  for (pair in sd_pairs) for (role in c("V", "s", "raw_site", "raw_trial")) if (identical(pair[[role]], name)) {
    return(list(pair = pair, role = role))
  }
  NULL
}

# Stan's prior-only parameters (left out of the greta models): their log prior on Stan's unconstrained scale
prior_only <- list(
  z_e = function(x) dnorm(x, log = TRUE), z_a = function(x) dnorm(x, log = TRUE), z_b = function(x) dnorm(x, log = TRUE),
  sigma_xi = function(x) dnorm(x, 0, 1, log = TRUE) + log(2) + log(x),
  rho_f = function(x) dnorm(qlogis(x), qlogis(0.15), 1, log = TRUE),
  eta0 = function(x) dnorm(x, 0, 1.5, log = TRUE) + log(2) + log(x),
  eta1 = function(x) dnorm(x, 0, 1.5, log = TRUE) + log(2) + log(x),
  eta_chl = function(x) dnorm(x, 0, 1.5, log = TRUE) + log(2) + log(x),
  phi = function(x) log(x) + log1p(-x), delta_E = function(x) dnorm(x, 0, 0.5, log = TRUE),
  ell_B = function(x) dlnorm(x, 0, 0.5, log = TRUE) + log(x), lr_main = function(x) dnorm(x, 0, 0.5, log = TRUE))

# Stan points from 200 draws of greta fit `job` (its traced draws): Stan's parameters from greta's variables and
# derived quantities, Stan's prior-only parameters kept at the template point's values
greta_fit_points <- function(job, template, d) {
  draws <- do.call(rbind, readRDS(file.path(GF, "jobs", job, "fit.rds"))$draws)
  rows <- round(seq(1, nrow(draws), length.out = 200))
  col <- function(name, row) {
    x <- draws[row, colnames(draws) == name | startsWith(colnames(draws), paste0(name, "["))]
    unname(x)
  }
  lapply(rows, function(row) {
    p <- template
    for (name in intersect(names(template), c(sub("\\[.*$", "", colnames(draws)), "lr_main"))) {
      if (name %in% c("z_a", "z_b", "lr_main", "rho_fed")) next
      if (length(template[[name]]) == 0) next
      p[[name]] <- if (is.null(dim(template[[name]]))) col(name, row) else array(col(name, row), dim(template[[name]]))
    }
    p$z_a[d$free_a == 1] <- col("z_a", row)
    p$z_b[d$free_b == 1] <- col("z_b", row)
    if (length(template$lr_main)) {
      p$lr_main[3:4] <- c(col("lr_east", row), col("lr_funestus", row))
      if ("lr_feed" %in% colnames(draws)) p$lr_main[1:2] <- c(col("lr_feed", row), col("lr_enter", row))
    }
    if (length(template$rho_fed)) p$rho_fed <- if (is.null(dim(template$rho_fed))) col("rho_fed", row) else
      array(col("rho_fed", row), dim(template$rho_fed))
    p
  })
}

check_fit <- function(fit_name) {
  form <- fits$k_form[fits$fit == fit_name]
  d_stan <- readRDS(file.path(GF, "data", paste0("stan_", fit_name, ".rds")))
  d <- readRDS(file.path(GF, "data", paste0(fit_name, ".rds")))
  points <- readRDS(file.path(GF, "outputs", paste0("stan_points_", fit_name, ".rds")))
  points <- lapply(points, function(p) p[seq_len(match("rho_exit", names(p)))])   # the parameters block
  if (nzchar(greta_points)) points <- greta_fit_points(greta_points, points[[1]], d)
  # off the posterior: rho_h near and below the binomial switch, and large and small exposures
  p0 <- points[[1]]
  off <- list("rho_h_1e-7" = modifyList(p0, list(rho_h = 1e-7)), "rho_h_5e-9" = modifyList(p0, list(rho_h = 5e-9)),
              "rho_h_0.9" = modifyList(p0, list(rho_h = 0.9)),
              exposure_high = modifyList(p0, list(V_x = 9, z_rx_raw = rep(2, d$S))),
              exposure_low = modifyList(p0, list(V_x = 9, z_rx_raw = rep(-4, d$S))))
  points <- c(setNames(points, paste0("draw_", seq_along(points))), off)

  # Stan's unconstrained layout: parameters in declaration order, each column-major
  sizes <- vapply(p0, length, 1L)
  ends <- cumsum(sizes)
  stan_index <- function(name, elements = NULL) {
    i <- (ends[[name]] - sizes[[name]] + 1):ends[[name]]
    if (is.null(elements)) i else i[elements]
  }
  nearby_constant <- with(d_stan, {
    phi_n <- (1 - rho_n) / rho_n
    sum(lchoose(N_n, X_n) + lgamma(phi_n) - lgamma(N_n + phi_n))
  })

  out <- list()
  for (weight in c(1, 0.3, 0.02)) {
    built <- build_hut_model(d, form, weight = weight)
    dag <- built$model$dag
    free_blocks <- dag$example_parameters(free = TRUE)
    block_size <- vapply(free_blocks, length, 1L)
    block_end <- cumsum(block_size)
    vars <- built$variables
    map <- lapply(names(vars), function(greta_name) {
      b <- match(dag$tf_name(greta:::get_node(vars[[greta_name]])), names(free_blocks))
      # a shifted variable (name_sh, model.R's d$shift): its free coordinate is the variable's minus the shift
      name <- sub("_sh$", "", greta_name)
      shift <- if (name == greta_name) 0 else d$shift[[name]] %||% d$shift[[paste0("log_", name)]] %||% 0
      pr <- pair_role(greta_name)
      if (!is.null(pr)) {
        return(list(name = greta_name, greta = (block_end[b] - block_size[b] + 1):block_end[b], stan = integer(0),
                    pair = pr, shift = 0))
      }
      s <- stan_of[[name]] %||% list(name, NULL)
      if (name == "z_a") s <- list("z_a", which(d$free_a == 1))
      if (name == "z_b") s <- list("z_b", which(d$free_b == 1))
      list(name = name, greta = (block_end[b] - block_size[b] + 1):block_end[b], stan_name = s[[1]],
           stan = stan_index(s[[1]], s[[2]]), elements = s[[2]], shift = shift)
    })
    stopifnot(sum(block_size) == sum(lengths(lapply(map, `[[`, "greta"))))
    paired <- Filter(function(m) !is.null(m$pair), map)
    pair_stan_names <- unique(unlist(lapply(paired, function(m) unlist(m$pair$pair[5:8]))))
    pair_constant <- -log(4) * length(unique(lapply(paired, function(m) m$pair$pair$V)))
    direct <- Filter(function(m) is.null(m$pair), map)
    shared_stan <- unlist(lapply(direct, `[[`, "stan"))
    greta_order <- unlist(lapply(direct, `[[`, "greta"))
    unmapped <- setdiff(seq_len(sum(sizes)), c(shared_stan, unlist(lapply(pair_stan_names, stan_index))))
    unmapped_names <- unique(rep(names(sizes), sizes)[unmapped])
    stopifnot(all(unmapped_names %in% names(prior_only)))
    greta_free <- function(p) {
      state <- numeric(sum(block_size))
      for (m in map) {
        if (!is.null(m$pair)) {
          state[m$greta] <- pair_free(m$pair$pair, m$pair$role, p, d)
          next
        }
        x <- as.vector(p[[m$stan_name]])
        if (!is.null(m$elements)) x <- x[m$elements]
        if (m$name %in% log_scale) x <- log(x)
        if (m$name %in% logit_scale) x <- qlogis(x)
        state[m$greta] <- x - m$shift
      }
      state
    }
    prior_only_lp <- function(p) {
      in_unmapped <- rep(names(sizes), sizes)
      sum(vapply(unmapped_names, function(n) {
        idx <- unmapped[in_unmapped[unmapped] == n] - (ends[[n]] - sizes[[n]])
        sum(prior_only[[n]](as.vector(p[[n]])[idx]))
      }, 1))
    }
    # Stan: tempered data, an empty fit for log_prob
    ds <- d_stan
    for (v in c("temper_untr", "temper_pyr", "temper_dual", if (d_stan$temper_pbo > 0) "temper_pbo")) ds[[v]] <- weight
    sf <- sampling(sm, data = ds, chains = 0)
    stan <- lapply(points, function(p) {
      u <- unconstrain_pars(sf, p)
      list(lp = log_prob(sf, u, adjust_transform = TRUE),
           grad = as.numeric(grad_log_prob(sf, u, adjust_transform = TRUE)), u = u)
    })
    # greta, all points as one batch
    state <- do.call(rbind, lapply(points, greta_free))
    shift_order <- unlist(lapply(direct, function(m) rep_len(m$shift, length(m$greta))))
    for (i in seq_along(points)) {
      stopifnot(isTRUE(all.equal(state[i, greta_order] + shift_order, stan[[i]]$u[shared_stan])))
    }
    x <- tf$Variable(state, dtype = tf$float64)
    with(tf$GradientTape() %as% tape, {
      lp <- dag$tf_log_prob_function(x)$adjusted
    })
    greta_lp <- as.numeric(lp)
    greta_grad <- as.matrix(tape$gradient(lp, x))
    out[[length(out) + 1]] <- do.call(rbind, lapply(seq_along(points), function(i) {
      expected <- stan[[i]]$lp - prior_only_lp(points[[i]]) + nearby_constant + pair_constant
      data.frame(fit = fit_name, weight = weight, point = names(points)[i], stan_lp = stan[[i]]$lp,
                 prior_only = prior_only_lp(points[[i]]), greta_lp = greta_lp[i], diff = greta_lp[i] - expected,
                 max_abs_grad_diff = max(abs(greta_grad[i, greta_order] - stan[[i]]$grad[shared_stan])),
                 max_abs_grad = max(abs(stan[[i]]$grad[shared_stan])))
    }))
  }
  out <- do.call(rbind, out)
  write.csv(out, file.path(GF, "outputs", paste0("check_density_", fit_name,
                                                 if (nzchar(greta_points)) paste0("_at_", greta_points), ".csv")), row.names = FALSE)
  draws <- grepl("^draw_", out$point)
  for (w in unique(out$weight)) {
    s <- out[draws & out$weight == w, ]
    cat(sprintf("%s, weight %g: %d posterior points, log density difference %.2g to %.2g, largest gradient difference %.2g (largest gradient %.3g)\n",
                fit_name, w, nrow(s), min(s$diff), max(s$diff), max(s$max_abs_grad_diff), max(s$max_abs_grad)))
  }
  options(width = 160)
  print(out[!draws, c("weight", "point", "stan_lp", "greta_lp", "diff", "max_abs_grad_diff", "max_abs_grad")], digits = 10)
}
for (fit_name in which_fits) check_fit(fit_name)
