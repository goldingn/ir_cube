# feeding (5 Dec 2026): randomised PIT residuals of the behavioural outcomes (blood-fed counts, entering counts,
# exiting counts) of a behavioural fit, at two levels as share_v1/pit_hist.R:
#   fitted trial: each arm's own fitted effects (exposure trial/site/era/dual-AI arm effects in H_a, the block's p0 / c / e0);
#   new trial: the exposure effects (site, trial, dual-AI arm) and the block effect (feed 1) redrawn from their fitted
#     distributions (k, net age, product and era as fitted): the arm as it would come out in a new trial.
# PIT = P(X < x) + U P(X = x) over 2000 posterior draws; uniform if the model is right.
#   Rscript pit_beh.R <fit>      writes results/pit_beh_<fit>.csv
suppressMessages({library(tidyverse)})
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
SV <- file.path(HUT, "share_v1")
FD <- file.path(HUT, "feeding")
V7 <- file.path(HUT, "bioassay_audit/data_v7")
fit <- commandArgs(TRUE)[1]
source(file.path(FD, "R/fit_data.R")); arms <- read_csv(file.path(fit_data(fit)$dir, "arms.csv"), show_col_types = FALSE)
sd <- readRDS(file.path(SV_OUT, "runpod/data", paste0(fit, ".rds")))
d <- map(readRDS(file.path(SV_OUT, "fits", paste0(fit, ".rds")))$draws, ~ if (length(dim(.x)) == 1) as.vector(.x) else .x)
SEED <- as.integer(Sys.getenv("SEED", "2026")); set.seed(SEED)
i <- sample(nrow(d$Hn), 2000); n_i <- length(i)
rz <- function(n) if (is.null(d$nu_re)) rnorm(n) else rt(n, df = as.vector(d$nu_re)[i])   # new random effects: N(0, 1), or t(nu) (re_t 1)
tlab <- c("Untreated", "Pyrethroid-only", "PBO", "Dual-AI")
rbb <- function(n, p, rho) { phi <- (1 - rho) / rho; p <- pmin(pmax(p, 1e-12), 1 - 1e-12); rbinom(length(p), n, rbeta(length(p), p * phi, (1 - p) * phi)) }
pit <- function(xs, v) mean(xs < v) + runif(1) * mean(xs == v)
g <- function(v) if (is.null(d[[v]])) NULL else d[[v]][i]
logE <- function(a, new) {   # exposure log effect of arm a (fitted or redrawn), era shift kept
  j <- sd$trial_a[a]; s <- sd$site_t[j]; t <- sd$type_a[a]
  era <- if (isTRUE(sd$era_eff == 1)) d$mu_x[i] * sd$era_t[j] else 0
  if (!new) {
    x <- d$sigma_x[i] * d$z_rx[i, s] + d$sigma_epsx[i] * d$z_epsx[i, j] + era
    if (t == 3 && sd$xi_a[a] > 0) x <- x + d$sigma_xi[i] * d$z_xi[i, sd$xi_a[a]]
  } else {
    x <- era + d$sigma_x[i] * rz(n_i) + d$sigma_epsx[i] * rz(n_i) + if (t == 3 && sd$K > 0) d$sigma_xi[i] * rz(n_i) else 0
  }
  x
}
expo <- function(a, lam, lam_c, pw = FALSE, H = d$Hn) {   # exponent at the fitted and the new-trial level (H: the outcome's net hazard)
  Hf <- H[i, a]; Cf <- d$Hc[i, a]
  r <- exp(logE(a, TRUE) - logE(a, FALSE))   # new-trial exposure relative to the fitted one (H = 0 for untreated arms)
  gp <- if (isTRUE(pw) && isTRUE(sd$fed_pow == 1)) d$gam_fed[i] else if (identical(pw, "det") && isTRUE(sd$det_pow == 1)) d$zeta_d[i] else 1   # power links: feeding (pw TRUE), entering (pw "det", det_pow)
  gc <- gp   # chlorfenapyr term's power: the same, or its own (fed_pow 3, det_pow 2)
  if (isTRUE(pw) && isTRUE(sd$fed_pow == 3)) { gp <- d$zeta_fc[i, 1]; gc <- d$zeta_fc[i, 2] }
  if (identical(pw, "det") && isTRUE(sd$det_pow == 2)) { gp <- d$zeta_dc[i, 1]; gc <- d$zeta_dc[i, 2] }
  e <- function(H, C) if (is.null(lam_c)) lam * pmax(H, 0)^gp else lam * pmax(H - C, 0)^gp + lam_c * pmax(C, 0)^gc
  list(fit = e(Hf, Cf), new = e(Hf * r, Cf * r), r = r)
}
# fed_pow 2 (split power): lam_fed Xf + lam_fed_c Cf; at the new-trial level the site and trial exposure enter with
# zeta_s[1] and the dual-AI arm effect with zeta_s[3] (era, product, net and age terms as fitted)
expo_split <- function(a) {
  j <- sd$trial_a[a]; s <- sd$site_t[j]; t <- sd$type_a[a]; z <- d$zeta_s[i, , drop = FALSE]
  x_fit <- d$sigma_x[i] * d$z_rx[i, s] + d$sigma_epsx[i] * d$z_epsx[i, j]
  x_new <- d$sigma_x[i] * rz(n_i) + d$sigma_epsx[i] * rz(n_i)
  xi_fit <- if (t == 3 && sd$xi_a[a] > 0) d$sigma_xi[i] * d$z_xi[i, sd$xi_a[a]] else 0
  xi_new <- if (t == 3 && sd$K > 0) d$sigma_xi[i] * rz(n_i) else 0
  r <- exp(z[, 1] * (x_new - x_fit) + z[, 3] * (xi_new - xi_fit))
  f <- d$lam_fed[i] * d$Xf[i, a] + d$lam_fed_c[i] * d$Cf[i, a]
  list(fit = f, new = f * r, r = r)
}
out <- list()
if (isTRUE(sd$feed >= 1)) for (q in seq_len(sd$NF)) {
  a <- sd$a_f[q]; b <- sd$blk_f[q]; ex <- if (isTRUE(sd$fed_pow == 2)) expo_split(a) else expo(a, g("lam_fed"), g("lam_fed_c"), pw = TRUE, H = if (is.null(d$Hf)) d$Hn else d$Hf)   # reg_res 2: feeding hazard
  if (isTRUE(sd$feed == 2)) {   # hazard form: baseline with its own site and trial effects (redrawn at the new-trial level)
    j <- sd$trial_a[a]; s <- sd$site_t[j]; h <- sd$hut_f[q]
    lb_fit <- d$alpha_f[i, h] + d$sigma_0f[i] * d$z_r0f[i, s] + d$sigma_eps0f[i] * d$z_eps0f[i, j]
    lb_new <- d$alpha_f[i, h] + d$sigma_0f[i] * rz(n_i) + d$sigma_eps0f[i] * rz(n_i)
    bnf <- if (isTRUE(sd$nn == 1)) as.vector(d$bn_fed)[i] * sd$net_a[a] else 0   # nn: net barrier (alpha_f = no-net baseline)
    pf <- exp(-(exp(lb_fit) + bnf + ex$fit)); pn <- exp(-(exp(lb_new) + bnf + ex$new))
  } else {
    zf <- d$z_p0[i, b]; zn <- rz(n_i)
    pf <- plogis(d$mu_p0[i] + d$sigma_p0[i] * zf) * exp(-ex$fit); pn <- plogis(d$mu_p0[i] + d$sigma_p0[i] * zn) * exp(-ex$new)
  }
  rf <- if (is.matrix(d$rho_fed)) d$rho_fed[i, if (isTRUE(sd$fed_rho_hut == 1)) sd$hut_f[q] else 1] else d$rho_fed[i]
  out[[length(out) + 1]] <- tibble(quantity = "Blood-fed", a = a, y = sd$y_f[q], n = sd$n_f[q],
    pred_fit = median(pf), pred_new = median(pn),
    pit_fit = pit(rbb(sd$n_f[q], pf, rf), sd$y_f[q]), pit_new = pit(rbb(sd$n_f[q], pn, rf), sd$y_f[q]))
}
if (isTRUE(sd$deter >= 1)) for (q in seq_len(sd$ND)) {
  a <- sd$a_d[q]; b <- sd$blk_d[q]; ex <- expo(a, g("lam_det"), g("lam_det_c"), pw = "det", H = if (is.null(d$Hd)) d$Hn else d$Hd); phi <- 1 / d$isp_det[i]^2   # reg_res 2: entering hazard
  lc <- if (!is.null(d$lc_d)) d$lc_d[i, q] else d$mu_c0[i] + d$sigma_c0[i] * d$z_c0[i, b] + sd$off_d[q]
  mf <- exp(lc - ex$fit)
  mn <- exp(lc - ex$new)   # new trial: block entry rate kept (deterrence is relative to the block's untreated rate)
  out[[length(out) + 1]] <- tibble(quantity = "Entering", a = a, y = sd$y_d[q], n = NA_integer_,
    pred_fit = median(mf), pred_new = median(mn),
    pit_fit = pit(rnbinom(n_i, mu = mf, size = phi), sd$y_d[q]), pit_new = pit(rnbinom(n_i, mu = mn, size = phi), sd$y_d[q]))
}
if (isTRUE(sd$exitl == 1)) for (q in seq_len(sd$NX)) {
  a <- sd$a_x[q]; b <- sd$blk_x[q]; ex <- expo(a, g("lam_exit"), g("lam_exit_c"))
  pf <- 1 - (1 - plogis(d$mu_e0[i] + d$sigma_e0[i] * d$z_e0[i, b])) * exp(-ex$fit)
  pn <- 1 - (1 - plogis(d$mu_e0[i] + d$sigma_e0[i] * rz(n_i))) * exp(-ex$new)
  out[[length(out) + 1]] <- tibble(quantity = "Exiting", a = a, y = sd$y_x[q], n = sd$n_x[q],
    pred_fit = median(pf), pred_new = median(pn),
    pit_fit = pit(rbb(sd$n_x[q], pf, d$rho_exit[i]), sd$y_x[q]), pit_new = pit(rbb(sd$n_x[q], pn, d$rho_exit[i]), sd$y_x[q]))
}
res <- bind_rows(out) %>% mutate(arm_id = arms$arm_id[a], trial = arms$trial[a], type = if_else(if (isTRUE(sd$nn == 1)) sd$net_a[a] == 0 else rep(FALSE, n()), "No net", tlab[sd$type_a[a] + 1]),
                                 age = arms$age_years[a])
write_csv(res, file.path(FEED_OUT, "results", paste0("pit_beh_", fit, if (SEED != 2026) paste0("_s", SEED) else "", ".csv")))
print(res %>% group_by(quantity, type) %>% summarise(n = n(), mean_fit = round(mean(pit_fit), 2), mean_new = round(mean(pit_new), 2),
      tails_new = round(mean(pit_new < 0.05 | pit_new > 0.95), 2), .groups = "drop"))
