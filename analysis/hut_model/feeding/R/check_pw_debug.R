# Locate the gam_fed = 1 / common rho differences: new model on feedhz data with (fed_pow, fed_rho_hut) = (0,0), (1,0),
# (0,1), (1,1), all at the same constrained points (one compiled model), against (0,0).
suppressMessages(library(rstan))
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
SV <- file.path(HUT, "share_v1"); FD <- file.path(HUT, "feeding")
source(file.path(FD, "R/beh_defaults.R"))
d0 <- beh_defaults(readRDS(file.path(SV_OUT, "runpod/data/f3a_splPDENL_v7_feedhz.rds")))
m <- stan_model(file.path(FD, "stan/joint_cond_feed.stan"))
mk <- function(pw, rh) { d <- d0; d$fed_pow <- pw; d$fed_rho_hut <- rh; sampling(m, data = d, chains = 1, iter = 1, algorithm = "Fixed_param", refresh = 0, seed = 1) }
f00 <- mk(0, 0); f10 <- mk(1, 0); f01 <- mk(0, 1); f11 <- mk(1, 1)
set.seed(7); np <- get_num_upars(f00)
fz <- readRDS(file.path(SV_OUT, "fits/f3a_splPDENL_v7_feedhz.rds"))$draws
post_u <- function(k) {   # unconstrained point of posterior draw k of the feedhz fit
  p <- constrain_pars(f00, rep(0, np)); p <- p[names(p) %in% f00@model_pars]
  for (v in names(p)) if (!is.null(fz[[v]])) { x <- fz[[v]]; val <- if (is.null(dim(x)) || length(dim(x)) == 1) as.vector(x)[k] else x[k, ]
    p[[v]] <- if (is.null(dim(p[[v]]))) val else array(val, dim(p[[v]])) }
  p }
lr <- function(r) dnorm(qlogis(r), qlogis(0.15), 1, log = TRUE) - log(r) - log1p(-r)
p0 <- constrain_pars(f00, rep(0, np)); p0 <- p0[names(p0) %in% f00@model_pars]
res <- t(sapply(1:40, function(r) {
  if (r <= 20) { u <- rnorm(np, 0, if (r <= 10) 0.5 else 1); p <- constrain_pars(f00, u); p <- p[names(p) %in% f00@model_pars] }
  else p <- constrain_pars(f00, unconstrain_pars(f00, post_u(r * 150)))[names(p0)]
  rho <- p$rho_fed[1]
  u00 <- unconstrain_pars(f00, p)
  lp <- function(f, pw, rh) { q <- p; if (rh) q$rho_fed <- rep(rho, 3); if (pw) q$gam_fed <- array(1, 1)
    log_prob(f, unconstrain_pars(f, q), adjust_transform = FALSE) }
  b <- log_prob(f00, u00, adjust_transform = FALSE)
  c(pow = lp(f10, 1, 0) - b - dlnorm(1, 0, 0.5, log = TRUE), rho = lp(f01, 0, 1) - b - 2 * lr(rho),
    both = lp(f11, 1, 1) - b - dlnorm(1, 0, 0.5, log = TRUE) - 2 * lr(rho), max_Hn = max(p$Hn), rho = rho, lp = b)
}))
print(signif(res, 4))
