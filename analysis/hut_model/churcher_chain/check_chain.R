# Numerical checks of the hut-mortality -> (dn0, rn0, gamman) chain
# (Mosq-Net-Efficacy at 057ac81, Part 5 / Part 6) against the published tables.
# Small: reads saved extracts and tables only.

suppressPackageStartupMessages({library(dplyr); library(rstan)})
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
base <- HUT_CHECKS
repo <- file.path(base, "nash_replicate/Mosq-Net-Efficacy")
supp <- file.path(base, "churcher_check/papers/churcher2024_supp")
mint <- file.path(base, "dual_ai/mint_rerun/repos/CosmoNaught_MINT/src/collate_bednet_param")
site <- file.path(base, "dual_ai/mint_rerun/repos/site/data-raw/net_efficacy_adjusted.csv")

det <- readRDS(file.path(repo, "stan model outputs/April_2022_ento_deterrence_AllRec_extract.rds"))
fed <- readRDS(file.path(repo, "stan model outputs/April_2022_ento_feeding_0washes_AllRec_extract.rds"))
pc <- median(det$c); pd <- median(det$d); pe <- median(det$e)
pa <- median(fed$a); pb <- median(fed$b)
k0 <- 0.699

# Part 5 march 2024.R lines 244-287 (same in Part 5 median.R)
chain <- function(m, c = pc, d = pd, e = pe, a = pa, b = pb) {
  s <- 1 - m
  det_hut <- e * exp(d * (1 - exp(c * s)) / c)
  suc_hut <- 1 - exp(b * (1 - exp(a * s)) / a)
  rep_hut <- 1 - suc_hut - m
  n <- 1 - det_hut
  kp <- pmin(n * suc_hut, k0)
  lp <- n * m
  jp <- n * rep_hut + (1 - n)
  data.frame(m = m, deterred = det_hut, fed_alive = suc_hut, exit_unfed = rep_hut,
             sN0 = kp / k0,
             rN0 = (1 - kp / k0) * jp / (lp + jp),
             dN0 = (1 - kp / k0) * lp / (lp + jp))
}

cat("== A. The chain at the median Part 3 parameters ==\n")
cat("medians: c (delta3)", round(pc, 4), " d (delta2)", round(pd, 4), " e (delta1)", round(pe, 4),
    " a (theta1)", round(pa, 4), " b (theta2)", round(pb, 4), "\n")
print(round(chain(c(0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.95, 1)), 4), row.names = FALSE)
grid <- chain(seq(0, 1, by = 1e-4))
cat("max n*fed_alive over m:", round(max((1 - grid$deterred) * grid$fed_alive), 4),
    "(cap k0 = 0.699 never binds)\n")
cat("min exit_unfed over m:", round(min(grid$exit_unfed), 4), "\n")

# rn0 implied by dn0 (inverting the monotone m -> dN0 map)
rn0_from_dn0 <- function(dn0) approx(grid$dN0, grid$rN0, xout = dn0)$y

cat("\n== B. Is table rn0 the same function of dn0 for every net type? ==\n")
chk <- function(label, dn0, rn0, type) {
  pred <- rn0_from_dn0(dn0)
  d <- rn0 - pred
  cat(sprintf("%-38s %-20s n=%3d  dn0 range %.3f-%.3f  max|rn0 - g(dn0)| = %.4f\n",
              label, type, sum(!is.na(d)), min(dn0), max(dn0), max(abs(d), na.rm = TRUE)))
}
for (f in c("pyrethroid_only_nets.csv", "pyrethroid_pbo_nets.csv", "pyrethroid_pyrrole_nets.csv")) {
  t <- read.csv(file.path(repo, "parameters", f))
  chk("May 2022 medians (parameters/)", t$dn0_med, t$rn0_med, sub("_nets.csv", "", f))
}
for (f in c("mmc3.csv", "mmc4.csv", "mmc5.csv")) {
  t <- read.csv(file.path(supp, f))
  chk("Mar 2024 (Appendix 3-5, mmc3-5)", t$dn0, t$rn0, f)
}
for (f in list.files(mint, pattern = "csv$")) {
  t <- read.csv(file.path(mint, f))
  chk("Jul 2024 (MINT emulator pipeline)", t$ERG_d_ITN0, t$ERG_r_ITN0, sub("_median_july2024.csv", "", f))
}
st <- read.csv(site)
for (ty in unique(st$net_type)) {
  t <- st[st$net_type == ty, ]
  chk("site package net_efficacy", t$dn0, t$rn0, ty)
}

cat("\n== C. Durability (half-life) formula, Part 5 ==\n")
# H(m) = 2.64 * plogis(mu + rho * m_max) / plogis(mu + rho * m)
ll <- readRDS(file.path(repo, "stan model outputs/log_logistic_fit.RDS"))
llx <- rstan::extract(ll, pars = c("a", "b"))
la <- median(llx$a); lb <- median(llx$b)
hut_mort_LL <- function(x_surv, b = lb, a = la) 1 / (1 + ((1 - x_surv) / b)^(-a))
cat("log-logistic medians: a", round(la, 3), " b", round(lb, 3),
    " hut mortality at bioassay survival 0:", round(hut_mort_LL(0), 3), "\n")
H <- function(m, m_max, mu, rho) 2.64 * plogis(mu + rho * m_max) / plogis(mu + rho * m)
xs <- c(0, 0.2, 0.5, 0.8, 0.9, 1)
m <- hut_mort_LL(xs)
cat("pyrethroid-only half-life (years) at median LL, bioassay survival", xs, "\n")
cat("  May 2022 (mu 2.66157, rho -4.05578):", round(H(m, max(m), 2.66157, -4.05578), 3), "\n")
cat("  Mar 2024 (mu -2.36,   rho -3.05)   :", round(H(m, max(m), -2.36, -3.05), 3), "\n")
t22 <- read.csv(file.path(repo, "parameters/pyrethroid_only_nets.csv"))
cat("  table May 2022 gamman_med          :", round(t22$gamman_med[match(xs, t22$resistance)], 3), "\n")
t24 <- read.csv(file.path(supp, "mmc3.csv"))
cat("  table Mar 2024 gamman*log(2)       :", round(t24$gamman[match(xs, t24$resistance)] * log(2), 3), "\n")
pp22 <- read.csv(file.path(repo, "parameters/pyrethroid_pyrrole_nets.csv"))
cat("May 2022 pyrrole gamman_med identical to pyrethroid-only:",
    isTRUE(all.equal(pp22$gamman_med, t22$gamman_med)), "\n")

cat("\n== D. Mar 2024 pyrrole draws (Part 5 march 2024 merge step) ==\n")
D3 <- readRDS(file.path(repo, "parameters/pyrrole_uncertainty_using_pyrethroid_dn0_for_mn_durability_LancetGH2024"))
D1 <- readRDS(file.path(repo, "parameters/pyrethroid_uncertainty_LancetGH2024"))
cat("columns:", paste(names(D3), collapse = ", "), "\n")
for (r in c(0, 0.5, 0.8, 1)) {
  x <- D3[D3$resistance.x == r, ]
  y <- D1[D1$resistance == r, ]
  cat(sprintf("res %.1f: rows %d; matched a pyr-only dn0 %.0f%%; median own H %.2f; median mn_dur %.2f; median gamman %.3f (mmc5 %.3f); pyr-only median H %.2f\n",
              r, nrow(x), 100 * mean(!is.na(x$mean_duration.y)), median(x$mean_duration.x),
              median(x$mn_dur), median(x$mn_dur) / log(2),
              read.csv(file.path(supp, "mmc5.csv"))$gamman[match(r, seq(0, 1, 0.01))],
              median(y$mean_duration)))
}

cat("\n== E. malariasimulation decay: gamman is a mean lifetime ==\n")
# R/vector_control.R: bednet_decay <- function(t, gamma) exp(-t / gamma)
for (g in c(2.64, 2.64 / log(2))) {
  cat(sprintf("gamman = %.3f years -> dn(t)/dn0 at 2.64 years = %.3f; actual half-life = %.3f years\n",
              g, exp(-2.64 / g), g * log(2)))
}
