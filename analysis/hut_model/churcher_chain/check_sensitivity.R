# How much the chain's outputs move with (1) Part 3 posterior draws, (2) the entry ratio
# including P_control, (3) counting fed-then-dead mosquitoes as bites. Formula checks only.
source(file.path(Sys.getenv("HUT_DIR", "analysis/hut_model"), "paths.R"))
base <- HUT_CHECKS
repo <- file.path(base, "nash_replicate/Mosq-Net-Efficacy")
det <- readRDS(file.path(repo, "stan model outputs/April_2022_ento_deterrence_AllRec_extract.rds"))
fed <- readRDS(file.path(repo, "stan model outputs/April_2022_ento_feeding_0washes_AllRec_extract.rds"))
k0 <- 0.699
chain <- function(m, c, d, e, a, b, pc = 1, fed_dead_bites = FALSE) {
  s <- 1 - m
  dl <- e * exp(d * (1 - exp(c * s)) / c)
  k <- 1 - exp(b * (1 - exp(a * s)) / a)
  if (fed_dead_bites) {            # chain's own independence: fed = k/(1-m); fed&dead = k m/(1-m)
    fd <- ifelse(m < 1, k * m / (1 - m), 0)
    k <- k + fd; m <- m - fd
  }
  j <- 1 - k - m
  n <- pmin((1 - dl) / pc, 1)
  kp <- pmin(n * k, k0); lp <- n * m; jp <- n * j + (1 - n)
  sN0 <- kp / k0
  cbind(dN0 = (1 - sN0) * lp / (lp + jp), rN0 = (1 - sN0) * jp / (lp + jp), sN0 = sN0)
}
med <- function(m, ...) chain(m, median(det$c), median(det$d), median(det$e), median(fed$a), median(fed$b), ...)
ms <- c(0.2, 0.4, 0.6, 0.8, 0.9)
cat("(1) Part 3 posterior: 5/50/95% of dN0, rN0, sN0 over the 4000 joint draws, at fixed hut mortality m\n")
for (m in ms) {
  x <- chain(m, det$c, det$d, det$e, fed$a, fed$b)
  q <- apply(x, 2, quantile, c(0.05, 0.5, 0.95))
  cat(sprintf("m=%.1f  dN0 %.3f [%.3f, %.3f]  rN0 %.3f [%.3f, %.3f]  sN0 %.4f [%.4f, %.4f]\n", m,
              q[2,1], q[1,1], q[3,1], q[2,2], q[1,2], q[3,2], q[2,3], q[1,3], q[3,3]))
}
cat("\n(2) Entry ratio n = (1 - deterrence)/P_control instead of 1 - deterrence (medians)\n")
for (pc in c(1, 0.85, 0.75)) {
  x <- med(ms, pc = pc)
  cat(sprintf("P_control %.2f: dN0 %s | rN0 %s | sN0 %s\n", pc,
              paste(sprintf("%.3f", x[, 1]), collapse = " "), paste(sprintf("%.3f", x[, 2]), collapse = " "),
              paste(sprintf("%.4f", x[, 3]), collapse = " ")))
}
cat("\n(3) Fed-then-dead counted as bites that survive (chain's independence assumption), medians\n")
for (fdb in c(FALSE, TRUE)) {
  x <- med(ms, fed_dead_bites = fdb)
  cat(sprintf("%-5s: dN0 %s | rN0 %s | sN0 %s\n", fdb,
              paste(sprintf("%.3f", x[, 1]), collapse = " "), paste(sprintf("%.3f", x[, 2]), collapse = " "),
              paste(sprintf("%.4f", x[, 3]), collapse = " ")))
}
cat("m values:", ms, "\n")
