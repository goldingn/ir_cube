# share_v1: the grid for the marg24 option of joint_cond.stan. For each 24 h-only arm, k (unobserved 72 h deaths) from d24
# to n with spacing max(1, floor(h min(k - d24 + 1, n - k))), h = 0.05 (finer towards both ends), and log trapezoid weights
# (the number of integers each point stands for). Error against the exact sum below 0.001 log-likelihood per arm at the
# f3a_splP posterior. add_grid(d) returns d with NKG, k_g, lw_g, g_start, g_len.
grid_k <- function(n, d24, h = 0.05) {
  k <- d24
  while (tail(k, 1) < n) { j <- tail(k, 1); k <- c(k, min(n, j + max(1, floor(h * min(j - d24 + 1, n - j))))) }
  k
}
add_grid <- function(d) {
  g <- lapply(seq_len(d$A), function(a) {
    if (!(d$has24[a] == 1 && d$has72[a] == 0)) return(NULL)
    k <- grid_k(d$n_a[a], d$n_a[a] - d$x24[a])
    w <- c(diff(k), 0) / 2 + c(0, diff(k)) / 2; w[1] <- w[1] + 0.5; w[length(k)] <- w[length(k)] + 0.5
    if (length(k) == 1) w <- 1
    stopifnot(abs(sum(w) - (d$x24[a] + 1)) < 1e-9)
    list(k = k, lw = log(w))
  })
  len <- vapply(g, function(x) length(x$k), integer(1))
  d$NKG <- sum(len); d$k_g <- as.integer(unlist(lapply(g, `[[`, "k")))
  d$lw_g <- if (d$NKG == 0) numeric(0) else unlist(lapply(g, `[[`, "lw"))
  d$g_len <- len; d$g_start <- as.integer(pmax(1, cumsum(len) - len + 1))
  d
}
