# Where does a greta hut model's log density or gradient turn non-finite near the posterior (numerical rejections in
# hmc())? At the 200 Stan posterior points (stan_points.R) moved along random directions by 0.5 to 3 posterior SDs per
# free coordinate (the points' own spread), the log density and gradient in batches; for each non-finite point, the
# density terms (each distribution's summed log density) that are non-finite, and the variables whose gradient is.
# 2 TensorFlow threads, < 3 GB.
#   Rscript analysis/hut_model/greta_final/check_rejections.R <fit>   (from the repository root)
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
source(file.path(HUT, "..", "..", "R", "greta_setup.R"))
start_greta(threads = 2)
source(file.path(HUT, "greta_final", "model.R"))
GF <- file.path(HUT_OUT, "greta_final")
fit_name <- commandArgs(TRUE)[1]
fits <- read.csv(file.path(GF, "data", "fits.csv"))
d <- readRDS(file.path(GF, "data", paste0(fit_name, ".rds")))
built <- build_hut_model(d, fits$k_form[fits$fit == fit_name])
dag <- built$model$dag
tf <- tensorflow::tf
`%as%` <- tensorflow::`%as%`
points <- readRDS(file.path(GF, "outputs", paste0("stan_points_", fit_name, ".rds")))

# greta's free state of a Stan point (as check_density.R)
log_scale <- c("sigma_a", "sigma_g", "sigma_d", "sigma_c", "V_0", "V_x", "T_half", "eta_chl", "sigma_nu", "tau_s", "dz_s",
               "eta0", "eta1", "ell_B", "chf_a", "chf_b", "sigma_f", "sigma_0f", "sigma_eps0f", "lam_fed", "lam_fed_c",
               "zeta_fc", "sigma_c0", "sigma_cs", "sigma_ct", "lam_det", "lam_det_c", "zeta_dc", "isp_det")
stan_of <- list(lr_east = list("lr_main", 3), lr_funestus = list("lr_main", 4), lr_feed = list("lr_main", 1),
                lr_enter = list("lr_main", 2), logit_rho_h = list("rho_h", NULL), logit_rho_fed = list("rho_fed", NULL),
                z_a = list("z_a", which(d$free_a == 1)), z_b = list("z_b", which(d$free_b == 1)))
free_blocks <- dag$example_parameters(free = TRUE)
block_end <- cumsum(vapply(free_blocks, length, 1L))
block_of <- vapply(built$variables, function(v) match(dag$tf_name(greta:::get_node(v)), names(free_blocks)), 1L)
index_of <- lapply(block_of, function(b) (block_end[b] - length(free_blocks[[b]]) + 1):block_end[b])
greta_free <- function(p) {
  state <- numeric(max(block_end))
  for (name in names(built$variables)) {
    s <- stan_of[[name]] %||% list(name, NULL)
    x <- as.vector(p[[s[[1]]]])
    if (!is.null(s[[2]])) x <- x[s[[2]]]
    if (name %in% log_scale) x <- log(x)
    if (name %in% c("s_0", "s_x", "phi", "logit_rho_h", "logit_rho_fed")) x <- qlogis(x)
    state[index_of[[name]]] <- x
  }
  state
}
state <- do.call(rbind, lapply(points, greta_free))
spread <- apply(state, 2, sd)
variable_of <- rep(names(index_of), lengths(index_of))[order(unlist(index_of))]

lp_grad <- function(x) {
  x <- tf$Variable(x, dtype = tf$float64)
  with(tf$GradientTape() %as% tape, {
    lp <- dag$tf_log_prob_function(x)$adjusted
  })
  list(lp = as.numeric(lp), grad = as.matrix(tape$gradient(lp, x)))
}
# each distribution's summed log density, at the rows of x
terms <- function(x) {
  tfe <- dag$tf_environment <- new.env(parent = dag$.__enclos_env__)
  tfe$free_state <- tf$constant(x, dtype = tf$float64)
  dag$define_tf()
  nodes <- dag$node_list[dag$node_types == "distribution"]
  targets <- lapply(nodes, function(n) n$get_tf_target_node())
  keep <- !vapply(targets, is.null, TRUE)
  out <- mapply(function(n, t) {
    dens <- as.array(dag$evaluate_density(n, t))
    apply(dens, 1, function(v) sum(v))
  }, nodes[keep], targets[keep])
  out <- matrix(out, nrow = nrow(x))
  colnames(out) <- paste0(vapply(nodes[keep], function(n) class(n)[1], ""), "[", vapply(targets[keep], function(t) length(t$value()), 1L), "]")
  out
}

set.seed(1)
report <- NULL
for (scale in c(0.5, 1, 2, 3)) {
  x <- state + scale * matrix(rnorm(length(state)), nrow(state)) * rep(spread, each = nrow(state))
  r <- lp_grad(x)
  bad_lp <- !is.finite(r$lp)
  bad_grad <- !bad_lp & apply(!is.finite(r$grad), 1, any)
  cat(sprintf("scale %.1f SDs: %d of %d points with non-finite log density, %d more with a non-finite gradient\n",
              scale, sum(bad_lp), nrow(x), sum(bad_grad)))
  if (any(bad_lp)) {
    tt <- terms(x[bad_lp, , drop = FALSE])
    cat("  non-finite terms (count of points):\n"); print(colSums(!is.finite(tt))[colSums(!is.finite(tt)) > 0])
  }
  if (any(bad_grad)) {
    g <- r$grad[bad_grad, , drop = FALSE]
    cat("  variables with non-finite gradient (count of points):\n")
    print(sort(table(unlist(apply(g, 1, function(v) unique(variable_of[!is.finite(v)])))), decreasing = TRUE))
  }
}
