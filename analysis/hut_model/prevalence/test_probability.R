# Test the panel C probability (better_buy_probability()) and curve_draws() of
# R/fig_ento_epi_impact.R on synthetic draws against brute force over the
# draws. Run from the worktree root.
suppressPackageStartupMessages(library(tidyverse))
source("R/net_effectiveness.R")
exprs <- parse("R/fig_ento_epi_impact.R", keep.source = FALSE)
wanted <- c("curve_points", "band_curves", "curve_draws", "above_share",
            "better_buy_probability")
for (e in exprs) {
  if (is.call(e) && identical(e[[1]], as.name("<-")) &&
      as.character(e[[2]]) %in% wanted) eval(e)
}
set.seed(3)
n_draws <- 1000; n_cells <- 300; knots <- seq(0, 1, by = 0.01)
k <- matrix(plogis(rnorm(n_cells, 0, 1.5) + rnorm(n_draws * n_cells, 0, 0.6) |>
                     matrix(n_draws, byrow = TRUE)), n_draws)
band <- sample(seq_along(mint_prevalences), n_cells, TRUE)
draws <- list(knots = knots, n_draws = n_draws,
              below = t(apply(k, 2, function(v) findInterval(knots, sort(v)))),
              cells = tibble(band = band))
eval(exprs[[which(vapply(exprs, function(e) is.call(e) &&
  identical(e[[1]], as.name("<-")) &&
  identical(as.character(e[[2]]), "interval_probability"), logical(1)))]])
for (model in names(curve_points)) {
  p <- better_buy_probability(model)
  # brute force: each draw against each of its band's settings' curves
  curves <- band_curves(model, knots)
  brute <- vapply(seq_len(n_cells), function(c) {
    e <- curves[[band[c]]]
    mean(apply(e, 2, function(curve) approx(knots, curve, xout = k[, c])$y) >
           break_even)
  }, numeric(1))
  cat(sprintf("%s: max |p - brute| %.4f, mean %.5f\n", model,
              max(abs(p - brute)), mean(abs(p - brute))))
}
# single-curve models: p against the exceedance of k*
p <- better_buy_probability("churcher_cases")
cat(sprintf("churcher_cases vs P(k > k*): max diff %.4f\n",
            max(abs(p - colMeans(k > break_even_susceptibility[["churcher_cases"]])))))
# curve_draws: basis of a single year by brute force
n_knots <- length(knots)
basis <- array(0, c(n_draws, n_knots, length(mint_prevalences), 1))
w <- runif(n_cells)
for (c in seq_len(n_cells)) {
  pos <- k[, c] * (n_knots - 1); lower <- pmin(floor(pos), n_knots - 2)
  share <- pos - lower
  for (d in seq_len(n_draws)) {
    basis[d, lower[d] + 1, band[c], 1] <- basis[d, lower[d] + 1, band[c], 1] + w[c] * (1 - share[d])
    basis[d, lower[d] + 2, band[c], 1] <- basis[d, lower[d] + 2, band[c], 1] + w[c] * share[d]
  }
}
years_plot <- 2025
got <- curve_draws(basis, "churcher_cases_prevalence")
curves <- band_curves("churcher_cases_prevalence", knots)
want <- vapply(seq_len(n_draws), function(d) sum(vapply(seq_len(n_cells), function(c) {
  w[c] * approx(knots, rowMeans(curves[[band[c]]]), xout = k[d, c])$y }, 1)), 1)
cat(sprintf("curve_draws max |diff| %.2e\n", max(abs(got - want))))
