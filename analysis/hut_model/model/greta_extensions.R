# greta extensions for the hut model (hut_model.R): two count distributions that greta does not have in the form the
# model needs, and the cubic B-spline basis as a greta operation. Both distributions take `weight`, a fixed power on
# the likelihood (the log density times weight) for the stepping stones; weight = 1 leaves the log density as it is.
# Built on greta::.internals (greta 0.6).

# probabilities are clamped to [p_floor, 1 - p_floor], so that the shapes stay positive
p_floor <- 1e-12

# a distribution's log density times `weight`, with its sampler unchanged
weighted <- function(distribution, weight) {
  list(log_prob = function(x) weight * distribution$log_prob(x), sample = distribution$sample)
}

# x of `size`, beta-binomial with mean p and intra-class correlation rho: greta's beta-binomial with shapes
# a = p (1 / rho - 1), b = (1 - p) (1 / rho - 1)
beta_binomial_icc <- function(size, p, rho, weight = 1, dim = NULL) {
  greta::.internals$nodes$constructors$distrib("beta_binomial_icc", size, p, rho, weight, dim)
}

beta_binomial_icc_distribution <- R6::R6Class(
  "beta_binomial_icc_distribution",
  inherit = greta::.internals$nodes$node_classes$distribution_node,
  public = list(
    weight = 1,
    initialize = function(size, p, rho, weight, dim) {
      stopifnot(is.numeric(weight), length(weight) == 1, weight >= 0)
      as_greta_array <- greta::.internals$greta_arrays$as.greta_array
      size <- as_greta_array(size)
      p <- as_greta_array(p)
      rho <- as_greta_array(rho)
      dim <- greta::.internals$checks$check_dims(size, p, rho, target_dim = dim)
      super$initialize("beta_binomial_icc", dim, discrete = TRUE)
      self$add_parameter(size, "size")
      self$add_parameter(p, "p")
      self$add_parameter(rho, "rho")
      self$weight <- weight
    },
    tf_distrib = function(parameters, dag) {
      tf <- tensorflow::tf
      constant <- function(x) tf$constant(x, dtype = parameters$p$dtype)
      p <- tf$clip_by_value(parameters$p, constant(p_floor), constant(1 - p_floor))
      a <- p * (1 / parameters$rho - 1)
      b <- a * (1 - p) / p
      beta_binomial <- greta::.internals$nodes$distribution_classes$beta_binomial_distribution$public_methods$
        tf_distrib(list(size = parameters$size, alpha = a, beta = b), dag)
      weighted(beta_binomial, self$weight)
    }
  )
)

# Counts x, negative binomial with log mean eta and size phi: TensorFlow Probability's negative binomial with logits
# eta - log phi. greta's negative_binomial(size, prob) takes prob = phi / (phi + exp(eta)), which rounds to 1 when a
# large insecticide term makes eta very negative, and its log density is then -Inf where the count's is finite.
negative_binomial_log <- function(eta, phi, weight = 1, dim = NULL) {
  greta::.internals$nodes$constructors$distrib("negative_binomial_log", eta, phi, weight, dim)
}

negative_binomial_log_distribution <- R6::R6Class(
  "negative_binomial_log_distribution",
  inherit = greta::.internals$nodes$node_classes$distribution_node,
  public = list(
    weight = 1,
    initialize = function(eta, phi, weight, dim) {
      stopifnot(is.numeric(weight), length(weight) == 1, weight >= 0)
      as_greta_array <- greta::.internals$greta_arrays$as.greta_array
      eta <- as_greta_array(eta)
      phi <- as_greta_array(phi)
      dim <- greta::.internals$checks$check_dims(eta, phi, target_dim = dim)
      super$initialize("negative_binomial_log", dim, discrete = TRUE)
      self$add_parameter(eta, "eta")
      self$add_parameter(phi, "phi")
      self$weight <- weight
    },
    tf_distrib = function(parameters, dag) {
      tfp <- reticulate::import("tensorflow_probability")
      phi <- parameters$phi
      negative_binomial <- tfp$distributions$NegativeBinomial(total_count = phi,
                                                              logits = parameters$eta - tensorflow::tf$math$log(phi))
      weighted(negative_binomial, self$weight)
    }
  )
)

# The cubic B-spline basis (Cox-de Boor) at each element of the column vector x, on the clamped knot vector `knots`
# (nb + 4 knots), x clamped to [knots[1], knots[nb + 4] - 1e-10]: a greta array, length(x) x nb. R/spline.R is the
# same basis in R.
bspline_basis <- function(x, knots, nb) {
  stopifnot(length(knots) == nb + 4)
  greta::.internals$nodes$constructors$op("bspline_basis", x, dim = c(length(x), nb),
                                           operation_args = list(knots = knots, nb = nb),
                                           tf_operation = "tf_bspline_basis", tf_function_env = environment())
}

# the basis in TensorFlow: x of shape (batch, n, 1), the result (batch, n, nb); the knots are data, so the tests on
# their spacing are made in R
tf_bspline_basis <- function(x, knots, nb) {
  tf <- tensorflow::tf
  constant <- function(v) tf$constant(v, dtype = x$dtype)
  nk <- length(knots)
  x <- tf$minimum(tf$maximum(x, constant(knots[1])), constant(knots[nk] - 1e-10))
  zero <- tf$zeros_like(x)
  B <- lapply(seq_len(nk - 1), function(i) {
    tf$cast(tf$logical_and(x >= constant(knots[i]), x < constant(knots[i + 1])), x$dtype)
  })
  for (p in 1:3) {
    for (i in seq_len(nk - 1 - p)) {
      left <- if (knots[i + p] > knots[i]) (x - constant(knots[i])) / constant(knots[i + p] - knots[i]) * B[[i]] else zero
      right <- if (knots[i + p + 1] > knots[i + 1]) {
        (constant(knots[i + p + 1]) - x) / constant(knots[i + p + 1] - knots[i + 1]) * B[[i + 1]]
      } else {
        zero
      }
      B[[i]] <- left + right
    }
  }
  tf$concat(B[seq_len(nb)], axis = -1L)
}
