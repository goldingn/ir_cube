# share_v1: which treated arms drive the treated-arm background holding factor delta0_T above the untreated delta0_U
# (fit s2u_log)? For each treated arm with both time points: observed deaths between 24 and 72 h among 24 h
# survivors; the fit's expected number from the insecticide alone (share pi_t) and from the background with delta0_T
# and with delta0_U; and the posterior-mean log-likelihood of the 72 | 24 h count under delta0_T minus under delta0_U
# (other parameters at their draws). Untreated arms with both time points listed the same way. Writes
# results/d0_drivers.csv.
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
suppressMessages(library(tidyverse))
D <- HUT; SV <- file.path(D, "share_v1")
arms <- read_csv(file.path(D, "joint_v4/data_v6/arms.csv"), show_col_types = FALSE)
trials <- read_csv(file.path(D, "joint_v4/data_v6/trials.csv"), show_col_types = FALSE)
fit <- c(commandArgs(TRUE), "s2u_log")[1]
sd <- readRDS(file.path(SV_OUT, "runpod/data", paste0(fit, ".rds")))
d <- map(readRDS(file.path(SV_OUT, "fits", paste0(fit, ".rds")))$draws, ~ if (length(dim(.x)) == 1) as.vector(.x) else .x)
for (v in c("phi_E", "ell_D", "a_probit", "b_probit", "delta0_T")) d[[v]] <- as.vector(d[[v]])
if (is.null(d$delta0_T)) d$delta0_T <- d$delta0   # (fits without the split: both columns the same)
set.seed(1); i <- sample(length(d$alpha), 1000)
lbb <- function(x, n, p, rho) { phi <- (1 - rho) / rho; p <- pmin(pmax(p, 1e-12), 1 - 1e-12)
  lchoose(n, x) + lbeta(x + p * phi, n - x + (1 - p) * phi) - lbeta(p * phi, (1 - p) * phi) }
out <- map_dfr(which(sd$has24 == 1 & sd$has72 == 1), function(a) {
  j <- sd$trial_a[a]; s <- sd$site_t[j]; t <- sd$type_a[a]
  bg <- exp(d$alpha[i] + d$sigma_0[i] * d$z_r0[i, s] + d$sigma_eps0[i] * d$z_eps0[i, j])
  H <- 0; late_ins <- 0
  if (t > 0) {
    k <- d$k[i, sd$lat_a[a]]; A <- sd$age_a[a]
    pyr <- exp(d$a_probit[i] + d$b_probit[i] * qnorm(k)) * 2^(-A / d$T_half[i, 1])
    phi_a <- if (sd$east_s[s] == 1) d$phi_E[i] else d$phi[i]
    ins <- switch(t, pyr, d$ell_B[i] * pyr + phi_a * d$eta1[i] * (1 - k) * 2^(-A / d$T_half[i, 2]),
                  d$ell_D[i] * pyr + d$eta_chl[i] * 2^(-A / d$T_half[i, 3]))
    xi <- if (t == 3) d$sigma_xi[i] * d$z_xi[i, sd$xi_a[a]] else 0
    H <- exp(d$sigma_x[i] * d$z_rx[i, s] + d$sigma_epsx[i] * d$z_epsx[i, j] + xi) * ins
  }
  pi <- if (t > 0) plogis(d$logit_pi[i, t]) else 0
  s24_ins <- 1 - pi * -expm1(-H)                     # insecticide survival to 24 h
  q_ins <- exp(-H) / s24_ins                         # insecticide survival 24 -> 72 h
  surv <- function(d0) exp(-d0 * bg) * q_ins         # 24 -> 72 h survival
  n24 <- sd$x24[a]; x72 <- sd$x72[a]
  tibble(arm = arms$arm_id[a], trial = arms$trial[a], type = c("untreated", "pyrethroid", "pbo", "dual")[t + 1],
         aged = arms$age_years[a] > 0, n24 = n24, late_obs = n24 - x72,
         late_ins = mean(n24 * (1 - q_ins)), late_bg_T = mean(n24 * (1 - exp(-d$delta0_T[i] * bg))),
         late_bg_U = mean(n24 * (1 - exp(-d$delta0[i] * bg))),
         dll_T_minus_U = mean(lbb(x72, n24, surv(d$delta0_T[i]), d$rho_h[i]) - lbb(x72, n24, surv(d$delta0[i]), d$rho_h[i])))
})
write_csv(out %>% mutate(across(where(is.double), ~ round(., 2))), file.path(SV_OUT, "results", paste0("d0_drivers_", fit, ".csv")))
cat("delta0_U", sprintf("%.2f (%.2f-%.2f)", median(d$delta0), quantile(d$delta0, 0.025), quantile(d$delta0, 0.975)),
    "delta0_T", sprintf("%.2f (%.2f-%.2f)", median(d$delta0_T), quantile(d$delta0_T, 0.025), quantile(d$delta0_T, 0.975)),
    "P(T > U)", mean(d$delta0_T > d$delta0), "\n")
print(out %>% filter(type != "untreated") %>% arrange(desc(dll_T_minus_U)) %>% mutate(across(where(is.double), ~ round(., 1))), n = 15, width = 200)
print(out %>% group_by(treated = type != "untreated") %>% summarise(arms = n(), n24 = sum(n24), late_obs = sum(late_obs),
  late_ins = round(sum(late_ins)), late_bg_T = round(sum(late_bg_T)), late_bg_U = round(sum(late_bg_U)), dll = round(sum(dll_T_minus_U), 1)))
print(out %>% filter(type != "untreated") %>% group_by(trial) %>% summarise(arms = n(), late_obs = sum(late_obs),
  late_ins = round(sum(late_ins)), late_bg_U = round(sum(late_bg_U)), dll = round(sum(dll_T_minus_U), 1)) %>% arrange(desc(dll)), n = 20)
print(trials %>% filter(trial %in% out$trial) %>% select(trial, any_of(c("site", "year", "source", "reference"))) %>% head(20))
