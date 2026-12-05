# same model check: posterior means of the hyperparameters in each variant against b0, in MC standard errors of the difference
suppressMessages({library(rstan); library(posterior)})
tags <- commandArgs(TRUE)
get <- function(t) as.array(readRDS(sprintf("jobs/%s/fits/f3a_splPDEN_%s.rds", t, t))$fit)
b <- get("b0")
hyp <- c("alpha", "sigma_0", "sigma_eps0", "sigma_x", "sigma_epsx", "sigma_xi", "eta_chl", "ell_B", "ell_D", "phi", "phi_E[1]",
         "c1_s[1]", "tau_s[1]", "sigma_nu[1]", "mu_x[1]", "mu_f[1]", "rho_h", "sigma_f[1]", "c_spl[12]", paste0("beta_f[", 1:4, "]"))
st <- function(a, p) { m <- a[, , p]; c(mean = mean(m), mcse = mcse_mean(m), q05 = quantile(m, .05), q95 = quantile(m, .95)) }
for (t in tags) {
  v <- get(t)
  z <- sapply(hyp, function(p) { x <- st(b, p); y <- st(v, p); (y["mean"] - x["mean"]) / sqrt(x["mcse"]^2 + y["mcse"]^2) })
  cat(t, ": z of mean differences vs b0 (|z| > 3 suspicious): max |z|", round(max(abs(z)), 2), "\n")
  print(round(z, 1))
}
