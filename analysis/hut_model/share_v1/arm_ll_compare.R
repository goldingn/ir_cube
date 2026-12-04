# share_v1: where does a conditional-share fit gain or lose against S0 (nb25w3_form3)? Posterior-mean log-likelihood of
# each hut arm's counts under each fit (all fitted effects at their draws), and the difference F - S0 (nats), summed by
# net type x age x time points reported; the arms with the largest losses listed. Not a marginal likelihood: a
# within-sample check of which data drive the log ML difference.
#   Rscript arm_ll_compare.R f2a_log
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
suppressMessages(library(tidyverse))
D <- HUT; SV <- file.path(D, "share_v1")
fm <- c(commandArgs(TRUE), "f2a_log")[1]
arms <- read_csv(file.path(D, "joint_v4/data_v6/arms.csv"), show_col_types = FALSE)
sd <- readRDS(file.path(SV_OUT, "runpod/data/f1_log.rds"))
lbb <- function(x, n, p, rho) { phi <- (1 - rho) / rho; p <- pmin(pmax(p, 1e-12), 1 - 1e-12)
  lchoose(n, x) + lbeta(x + p * phi, n - x + (1 - p) * phi) - lbeta(p * phi, (1 - p) * phi) }
vec <- function(d) { for (v in names(d)) if (length(dim(d[[v]])) == 1) d[[v]] <- as.vector(d[[v]]); d }
s0 <- vec(readRDS(file.path(HUT_OUT, "nearby_v2/stage2/fits/nb25w3_form3.rds"))$draws)
f <- vec(readRDS(file.path(SV_OUT, "fits", paste0(fm, ".rds")))$draws)
set.seed(1); i <- sample(length(s0$alpha), 1000); i2 <- sample(length(f$alpha), 1000)
out <- map_dfr(seq_len(nrow(arms)), function(a) {
  j <- sd$trial_a[a]; s <- sd$site_t[j]; t <- sd$type_a[a]; n <- arms$n[a]; x24 <- sd$x24[a]; x72 <- sd$x72[a]
  # S0
  bg <- exp(s0$alpha[i] + s0$sigma_0[i] * s0$z_r0[i, s] + s0$sigma_eps0[i] * s0$z_eps0[i, j]); H <- 0
  if (t > 0) {
    k <- s0$k[i, sd$lat_a[a]]; A <- sd$age_a[a]
    pyr <- exp(s0$a_probit[i] + s0$b_probit[i] * qnorm(k)) * 2^(-A / s0$T_half[i, 1])
    phi_a <- if (sd$east_s[s] == 1) s0$phi_E[i] else s0$phi[i]
    ins <- switch(t, pyr, s0$ell_B[i] * pyr + phi_a * s0$eta1[i] * (1 - k) * 2^(-A / s0$T_half[i, 2]),
                  s0$ell_D[i] * pyr + s0$eta_chl[i] * 2^(-A / s0$T_half[i, 3]))
    xi <- if (t == 3) s0$sigma_xi[i] * s0$z_xi[i, sd$xi_a[a]] else 0
    H <- exp(s0$sigma_x[i] * s0$z_rx[i, s] + s0$sigma_epsx[i] * s0$z_epsx[i, j] + xi) * ins
  }
  L24 <- bg - log1p(-H / (H + s0$kappa[i]) * -expm1(-H)); L72 <- (1 + s0$delta0[i]) * bg + H
  ll0 <- if (sd$has24[a] && sd$has72[a]) lbb(x24, n, exp(-L24), s0$rho_h[i]) + lbb(x72, x24, exp(-(L72 - L24)), s0$rho_h[i]) else
    if (sd$has24[a]) lbb(x24, n, exp(-L24), s0$rho_h[i]) else lbb(x72, n, exp(-L72), s0$rho_h[i])
  # conditional-share fit
  m72 <- -expm1(-f$L72[i2, a]); fa <- plogis(f$lf[i2, a])
  ll1 <- if (sd$has24[a] && sd$has72[a]) lbb(x72, n, 1 - m72, f$rho_h[i2]) + (if (n - x72 > 0) lbb(n - x24, n - x72, fa, f$rho_f[i2]) else 0) else
    if (sd$has24[a]) lbb(x24, n, 1 - fa * m72, f$rho_h[i2]) else lbb(x72, n, 1 - m72, f$rho_h[i2])
  tibble(arm = arms$arm_id[a], trial = arms$trial[a], type = arms$type[a], aged = sd$age_a[a] > 0,
         tp = if (sd$has24[a] && sd$has72[a]) "both" else if (sd$has24[a]) "24 h only" else "72 h only",
         m24 = if (sd$has24[a]) 1 - x24 / n else NA, m72 = if (sd$has72[a]) 1 - x72 / n else NA,
         ll_s0 = mean(ll0), ll_f = mean(ll1), diff = ll_f - ll_s0)
})
write_csv(out %>% mutate(across(where(is.double), ~ round(., 3))), file.path(SV_OUT, "results", paste0("arm_ll_", fm, "_vs_s0.csv")))
print(out %>% group_by(type, aged, tp) %>% summarise(arms = n(), diff = round(sum(diff), 1), .groups = "drop"), n = 30)
cat("total", round(sum(out$diff), 1), "\n")
print(out %>% arrange(diff) %>% head(15) %>% mutate(across(where(is.double), ~ round(., 2))), width = 200)
