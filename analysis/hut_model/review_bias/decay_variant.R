# Review-only copy of net_age/decay/decay.R (DECAY_FIT=net, Tan retention) for pyrethroid-only and dual-AI nets,
# with switches. Returns draw, k, m_pyr, g_pyr, m_dual, g_dual (gamman days, WLS net-attributable fit).
#   dual_product  product whose nu the dual-AI net takes (default survey weights: IG2)
#   exposure      "era0" (default), "era1" (hazards x exp(mu_x)), "remean" (mortality averaged over the
#                 log-normal exposure random effects: site + trial (+ xi for dual), Gauss-Hermite)
#   T_pyr         NULL (posterior) or a fixed half-life in years for the pyrethroid hazard (both nets)
#   abbott        TRUE: chain input is net-attributable mortality 1 - (1 - m)/(1 - m_bg); floor 0
suppressMessages({ library(tidyverse); library(parallel) })
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
D <- HUT; SV <- file.path(D, "share_v1")
source(file.path(HUT, "mint_sim/common.R"))
source(file.path(SV, "pyr_hazard.R")); source(file.path(SV, "fit_data.R"))
fit_name <- "f3a_splPDENL_v7"
fd <- readRDS(file.path(SV_OUT, "fits", paste0(fit_name, ".rds")))$draws
nd <- 200; idx <- round(seq(1, length(fd$alpha), length.out = nd))
d <- lapply(fd, function(x) if (length(dim(x)) == 2 && ncol(x) > 1) x[idx, , drop = FALSE] else as.vector(x)[idx]); rm(fd)
k_grid <- seq(0, 1, by = 0.01); t_y <- seq(0, 3, by = 0.01); nk <- length(k_grid); nt <- length(t_y)
ret_h <- 1.777518945739618; kap <- 18.602930195299088; l <- ret_h / sqrt(log(2) / (kap + log(2)))
S_ret <- function(t) { u <- pmin(t / l, 1); ifelse(u >= 1, 0, exp(kap * (1 - 1 / (1 - u^2)))) }
w <- c(0.5, rep(1, nt - 2), 0.5) * S_ret(t_y); w <- w / sum(w)
B <- exp(d$alpha)
wts <- read_csv(file.path(D, "procurement/survey_product_weights.csv"), show_col_types = FALSE)
pidx <- read_csv(fit_data(fit_name)$index, show_col_types = FALSE)
set.seed(11)
nu_of <- function(type) {
  ww <- filter(wts, type == .env$type)
  nu <- sapply(seq_len(nrow(ww)), \(q) if (ww$in_huts[q]) d$sigma_nu * d$z_nu[, pidx$p[match(ww$product[q], pidx$product)]]
               else d$sigma_nu * rnorm(nd))
  list(nu = matrix(nu, nrow = nd), w = ww$weight / sum(ww$weight))
}
NU <- list(pyr = nu_of("Pyrethroid-only"), pbo = nu_of("PBO"), dual = nu_of("Dual-AI"))
nu_product <- function(p) list(nu = matrix(d$sigma_nu * d$z_nu[, pidx$p[match(p, pidx$product)]], nrow = nd), w = 1)
t_d <- t_y * year
fit_g <- function(x) {   # x: net-attributable dn(t); WLS of x[1] exp(-t/g)
  exp(optimize(function(lg) sum(w * (x[1] * exp(-t_d / exp(lg)) - x)^2), log(c(1, 1e6)), tol = 1e-8)$minimum)
}
gh <- local({ # Gauss-Hermite nodes for N(0,1)
  n <- 20; i <- seq_len(n - 1); J <- matrix(0, n, n); J[cbind(i, i + 1)] <- sqrt(i / 2); J[cbind(i + 1, i)] <- sqrt(i / 2)
  e <- eigen(J, symmetric = TRUE); list(z = e$values * sqrt(2), w = e$vectors[1, ]^2)
})
decay_variant <- function(dual_product = NULL, exposure = "era0", T_pyr = NULL, abbott = FALSE, cores = 4) {
  Tp <- if (is.null(T_pyr)) d$T_half[, 1] else rep(T_pyr, nd)
  G <- matrix(pyr_h(d, k_grid), nd, nk)
  dk <- function(x) rep(as.vector(x), nt)
  dt <- function(Th) as.vector(outer(Th, t_y, \(a, b) 2^(-b / a))[, rep(seq_len(nt), each = nk)])
  Hp <- dk(G) * dt(Tp)
  H <- list(pyr = Hp, dual = d$ell_D * Hp + d$eta_chl * dt(d$T_half[, 3]))
  nus <- list(pyr = NU$pyr, dual = if (is.null(dual_product)) NU$dual else nu_product(dual_product))
  sd_x <- sqrt(d$sigma_x^2 + d$sigma_epsx^2)
  sd_xd <- sqrt(d$sigma_x^2 + d$sigma_epsx^2 + d$sigma_xi^2)
  out <- list()
  for (ty in names(H)) {
    x <- nus[[ty]]; h <- H[[ty]]
    if (exposure == "era1") h <- h * exp(d$mu_x)   # recycled over draws (draw fastest)
    mfun <- function(hh) { o <- 0; for (q in seq_along(x$w)) o <- o + x$w[q] * -expm1(-B - hh * exp(x$nu[, q])); o }
    m <- if (exposure == "remean") {
      s <- if (ty == "dual") sd_xd else sd_x
      Reduce(`+`, lapply(seq_along(gh$z), \(j) gh$w[j] * mfun(h * exp(s * gh$z[j]))))
    } else mfun(h)
    mbg <- -expm1(-B)
    if (abbott) { m_in <- 1 - (1 - m) / (1 - mbg); fb <- rep(0, nd * nk) } else { m_in <- m; fb <- net_params(mbg)$dn0[rep(seq_len(nd), nk)] }
    DN <- matrix(net_params(pmax(m_in, 0))$dn0, nd * nk, nt); M <- matrix(m, nd * nk, nt)
    rows <- seq_len(nd * nk)
    g <- unlist(mclapply(split(rows, cut(rows, cores, labels = FALSE)), function(rr) sapply(rr, \(r) fit_g(DN[r, ] - fb[r])), mc.cores = cores))
    out[[ty]] <- list(m0 = if (abbott) pmax(m_in, 0)[seq_len(nd * nk)] else M[, 1], g = g)
  }
  tibble(draw = rep(idx, nk), k = rep(round(k_grid, 2), each = nd),
         m_pyr = out$pyr$m0, g_pyr = out$pyr$g, m_dual = out$dual$m0, g_dual = out$dual$g) %>% arrange(draw, k)
}
cat("sigma_x, sigma_epsx, sigma_xi medians:", median(d$sigma_x), median(d$sigma_epsx), median(d$sigma_xi), "\n")
cat("exp(nu) IG2, PermaNet Dual medians:", median(exp(d$sigma_nu * d$z_nu[, pidx$p[pidx$product == "Interceptor G2"]])),
    median(exp(d$sigma_nu * d$z_nu[, pidx$p[pidx$product == "PermaNet Dual"]])), "\n")
