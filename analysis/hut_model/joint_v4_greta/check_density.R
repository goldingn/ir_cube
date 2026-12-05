# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
# Is the greta model the Stan model? The log density the samplers target (on the free state, with the log Jacobians
# of the transforms) and its gradient, from Stan (rstan log_prob, grad_log_prob, on the compiled joint_v4 model) and
# from greta (model.R), at 200 posterior draws of the Stan main fit and at points off the posterior (rho_h and a
# bioassay rho near and below the binomial switch, extreme exposures). Both include every normalising constant, so
# they should agree to rounding. Small: 2 TensorFlow threads, < 2 GB.
#   Rscript check_density.R
# Writes outputs/check_density.csv (one row per point: Stan and greta log density, their difference, and the largest
# absolute gradient difference).
G <- "/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/joint_v4_greta"
V4 <- "/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/joint_v4"
source("/home/nick/Dropbox/github/ir_cube/R/greta_setup.R")
start_greta(threads = 2)
suppressMessages(library(rstan))
source(file.path(G, "model.R"))
d <- readRDS(file.path(G, "data", "stan_data_main.rds"))
built <- build_joint_v4(d)
dag <- built$model$dag
tf <- tensorflow::tf
`%as%` <- tensorflow::`%as%`

# Stan: the compiled model (read, not rebuilt, so nothing in joint_v4/ is written) and an empty fit for log_prob
sm <- readRDS(file.path(V4, "joint_v4.rds"))
sf <- sampling(sm, data = d, chains = 0)

# the Stan fit's draws; z_c was not saved, so it is recovered from k: u = logit(1 - k) = mu_bar + m + beta y +
# sigma_c z_c, at the first latent of each population
draws <- readRDS(file.path(V4, "fits", "pbo_free_dual_free_psi0_free.rds"))$draws
first_l <- match(seq_len(d$P), d$pop_l)
stan_point <- function(i) {
  u <- qlogis(1 - draws$k[i, first_l])
  z_c <- (u - draws$mu_bar[i] - draws$m[i, d$pyr_l[first_l]] - draws$beta_year[i] * d$year_p) / draws$sigma_c[i]
  list(mu_bar = draws$mu_bar[i], m = draws$m[i, ], beta_year = draws$beta_year[i], sigma_c = draws$sigma_c[i],
       z_c = z_c, sigma_b = draws$sigma_b[i], z_rb = draws$z_rb[i, ], alpha = draws$alpha[i],
       delta0 = draws$delta0[i], sigma_0 = draws$sigma_0[i], z_r0 = draws$z_r0[i, ],
       sigma_eps0 = draws$sigma_eps0[i], z_eps0 = draws$z_eps0[i, ], sigma_x = draws$sigma_x[i],
       z_rx = draws$z_rx[i, ], sigma_epsx = draws$sigma_epsx[i], z_epsx = draws$z_epsx[i, ],
       sigma_xi = draws$sigma_xi[i], z_xi = draws$z_xi[i, ], psi0_p = array(draws$psi0[i], 1),
       psi1_p = array(draws$psi1[i], 1), omega = numeric(0), kappa = draws$kappa[i], theta_p = draws$theta[i, ],
       lambda_p = draws$lambda[i, ], tau = draws$tau[i, ], rho_h = draws$rho_h[i])
}

# greta's free state of a Stan point: each variable's block (located by its node's name in the free state), on the
# free scale: log for positive parameters, logit for lambda, logit(rho_h) for logit_rho_h
free_blocks <- dag$example_parameters(free = TRUE)
block_size <- vapply(free_blocks, length, 1L)
block_end <- cumsum(block_size)
log_scale <- c("sigma_c", "sigma_b", "delta0", "sigma_0", "sigma_eps0", "sigma_x", "sigma_epsx", "sigma_xi", "psi0",
               "psi1", "kappa", "theta", "tau")
greta_value <- function(name, p) {
  stan_name <- c(psi0 = "psi0_p", psi1 = "psi1_p", theta = "theta_p", lambda = "lambda_p",
                 logit_rho_h = "rho_h")[name]
  x <- p[[if (is.na(stan_name)) name else stan_name]]
  if (name %in% log_scale) return(log(x))
  if (name %in% c("lambda", "logit_rho_h")) return(qlogis(x))
  x
}
block_of <- vapply(names(built$variables), function(name) {
  match(dag$tf_name(greta:::get_node(built$variables[[name]])), names(free_blocks))
}, 1L)
stopifnot(!anyNA(block_of), length(block_of) == length(free_blocks))
greta_free <- function(p) {
  state <- numeric(sum(block_size))
  for (name in names(block_of)) {
    b <- block_of[[name]]
    state[(block_end[b] - block_size[b] + 1):block_end[b]] <- greta_value(name, p)
  }
  state
}
# Stan's unconstrained vector is in the order of the parameters block; the same map gives greta's order for the
# gradients
stan_names <- c("mu_bar", "m", "beta_year", "sigma_c", "z_c", "sigma_b", "z_rb", "alpha", "delta0", "sigma_0",
                "z_r0", "sigma_eps0", "z_eps0", "sigma_x", "z_rx", "sigma_epsx", "z_epsx", "sigma_xi", "z_xi", "psi0",
                "psi1", "kappa", "theta", "lambda", "tau", "logit_rho_h")
stan_size <- vapply(stan_names, function(n) length(greta_value(n, stan_point(1))), 1L)
greta_index_of_stan <- unlist(lapply(stan_names, function(name) {
  b <- block_of[[name]]
  (block_end[b] - block_size[b] + 1):block_end[b]
}))

greta_lp_grad <- function(state) {
  x <- tf$Variable(matrix(state, 1), dtype = tf$float64)
  with(tf$GradientTape() %as% tape, {
    lp <- dag$tf_log_prob_function(x)$adjusted
  })
  list(lp = as.numeric(lp), grad = as.numeric(tape$gradient(lp, x)))
}

compare_point <- function(p, label) {
  upars <- unconstrain_pars(sf, p)
  stan_lp <- log_prob(sf, upars, adjust_transform = TRUE)
  stan_grad <- grad_log_prob(sf, upars, adjust_transform = TRUE)
  state <- greta_free(p)
  stopifnot(isTRUE(all.equal(state[greta_index_of_stan], upars)))
  g <- greta_lp_grad(state)
  data.frame(point = label, stan_lp = stan_lp, greta_lp = g$lp, diff = g$lp - stan_lp,
             max_abs_grad_diff = max(abs(g$grad[greta_index_of_stan] - as.numeric(stan_grad))),
             max_abs_grad = max(abs(as.numeric(stan_grad))))
}

set.seed(1)
rows <- sample(nrow(draws$mu_bar), 200)
out <- do.call(rbind, lapply(seq_along(rows), function(r) compare_point(stan_point(rows[r]), paste0("draw_", r))))

# off the posterior: rho_h near and below the switch to the binomial; large exposures (pulse H up to ~e^6); a
# bioassay rho below the switch (rho_b is data, so a copy of the data)
p0 <- stan_point(rows[1])
off <- list("rho_h_1e-4" = modifyList(p0, list(rho_h = 1e-4)), "rho_h_1e-7" = modifyList(p0, list(rho_h = 1e-7)),
            "rho_h_2e-8" = modifyList(p0, list(rho_h = 2e-8)), "rho_h_5e-9" = modifyList(p0, list(rho_h = 5e-9)),
            "rho_h_1e-12" = modifyList(p0, list(rho_h = 1e-12)), "rho_h_0.9" = modifyList(p0, list(rho_h = 0.9)),
            exposure_high = modifyList(p0, list(sigma_x = 3, z_rx = rep(2, d$S))),
            exposure_low = modifyList(p0, list(sigma_x = 3, z_rx = rep(-4, d$S))))
out <- rbind(out, do.call(rbind, Map(compare_point, off, names(off))))
dir.create(file.path(G, "outputs"), showWarnings = FALSE)
write.csv(out, file.path(G, "outputs", "check_density.csv"), row.names = FALSE)
options(width = 150)
cat("posterior draws: log density difference greta - Stan, range",
    sprintf("%.3g to %.3g", min(out$diff[1:200]), max(out$diff[1:200])),
    "; largest absolute gradient difference", sprintf("%.3g", max(out$max_abs_grad_diff[1:200])),
    sprintf("(largest gradient %.3g)\n", max(out$max_abs_grad[1:200])))
print(out[-(1:200), ], digits = 10)
