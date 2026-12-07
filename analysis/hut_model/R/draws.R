# A hut-model fit (model/fit_model.R) and its posterior draws, the product effects of a net type's products, and the
# column of a resistance scaling in the fit's lrc.

# a fit (HUT_OUT/fits/<fit>.rds), and its draws
read_fit <- function(fit = FIT) readRDS(file.path(HUT_OUT, "fits", paste0(fit, ".rds")))
read_draws <- function(fit = FIT) read_fit(fit)$draws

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

# The survey weights (summing to 1) and product effects (product_nu(), draws x products) of the products of each net
# type, for draws i: list(W, NU), each by net type: pyr (pyrethroid-only), pbo, dual (dual-AI), in that list's order
# (dual, pbo, pyr), which is the order in which new products' effects are drawn from the random number stream
net_type_products <- function(tb, d, i) {
  key <- c(`Pyrethroid-only` = "pyr", PBO = "pbo", `Dual-AI` = "dual")
  w <- tb$weights[tb$weights$type %in% names(key), ]
  stopifnot(all(w$product[w$in_huts] %in% tb$index$product))
  by_type <- split(w, key[w$type])
  list(W = lapply(by_type, function(x) x$weight / sum(x$weight)),
       NU = lapply(by_type, function(x) product_nu(d, i, x, tb$index)))
}

# The column of the fit's lrc (log resistance scaling, log psi) of outcome o (1 killing, 2 feeding, 3 entry) at East
# African sites (east 1) or not, for An. funestus group (funestus 1) or An. gambiae complex: model/hut_model.R's cells
lrc_column <- function(o, east, funestus = 0) 1 + 4 * (o - 1) + 2 * east + funestus
