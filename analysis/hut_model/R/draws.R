# Posterior draws of a hut-model fit (model/fit_model.R), and the product effects of a net type's products.

# the draws of a fit (HUT_OUT/fits/<fit>.rds), one-element parameters as vectors
read_draws <- function(fit = FIT) {
  draws <- readRDS(file.path(HUT_OUT, "fits", paste0(fit, ".rds")))$draws
  lapply(draws, function(x) if (length(dim(x)) == 1) as.vector(x) else x)
}

# Each product's effect nu on the whole net hazard, for draws i (draws x products, the products the rows of w, a net
# type's survey weights; index the product index): the fitted nu_p for products in the hut data, else a new draw
# N(0, sigma_nu^2) per posterior draw, from the random number stream
product_nu <- function(d, i, w, index) {
  nu <- sapply(seq_len(nrow(w)), function(q) {
    if (w$in_huts[q]) {
      d$sigma_nu[i] * d$z_nu[i, index$p[match(w$product[q], index$product)]]
    } else {
      d$sigma_nu[i] * rnorm(length(i))
    }
  })
  matrix(nu, nrow = length(i))
}
