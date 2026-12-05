# Numbers for SIM_ALIGNMENT.md: retention comparisons and one-exponential approximation error (illustrative)
S_sc <- function(t, h, k) { tau <- h / sqrt(log(2) / (k + log(2))); u <- pmin(t / tau, 1); ifelse(u >= 1, 0, exp(k * (1 - 1 / (1 - u^2)))) }
S_exp <- function(t, mean) exp(-t / mean)
a <- seq(0, 3, length.out = 3001); da <- a[2] - a[1]
mage <- function(s) sum(a * s) / sum(s)
cat("mean age 0-3 y (single campaign, cases window = 0-3 y after it):\n")
cat("  exponential mean 5 y (current):", round(mage(S_exp(a, 5)), 3), " S(3) =", round(S_exp(3, 5), 3), "\n")
for (k in c(5, 20)) cat("  compact h = 1.58 y, kappa", k, ":", round(mage(S_sc(a, 1.58, k)), 3), " S(3) =", round(S_sc(3, 1.58, k), 3), "\n")
cat("mean use over 0-3 y as share of campaign coverage: exp5", round(mean(S_exp(a, 5)), 3),
    " compact(1.58, 20)", round(mean(S_sc(a, 1.58, 20)), 3), "\n")
# steady 3-year cycle, independent selection each round (malariasimulation default, no correlation):
# holding probability at time t in cycle = c * sum_j (1-c)^j S(t + 3j)
cyc <- function(c, S) { tot <- 0; for (j in 0:10) tot <- tot + c * (1 - c)^j * S(a + 3 * j); tot }
for (c in c(0.6, 0.8)) cat("cycle-mean use at campaign coverage", c, ": exp5", round(mean(cyc(c, function(t) S_exp(t, 5))), 3),
  " compact", round(mean(cyc(c, function(t) S_sc(t, 1.58, 20))), 3), "\n")
cat("campaign coverage for cycle-mean use 0.40 (compact):",
    round(uniroot(function(c) mean(cyc(c, function(t) S_sc(t, 1.58, 20))) - 0.4, c(0.01, 0.99))$root, 3), "\n")
# Illustrative: dual-AI-like killing = 1 - (1 - m_p(a)) (1 - m_c(a)), pyrethroid half-life 6 y, chlorfenapyr 1 y
# (Nick's round numbers); m_p0 = 0.3 (resistant), m_c0 = 0.6 (illustrative only). One exponential fitted to m(a)
# with weights g(a) ∝ S(a) (h = 1.58, kappa = 20) on 0-3 y, by least squares on m.
m_true <- function(a, mp0 = 0.3, mc0 = 0.6) 1 - (1 - mp0 * 2^(-a / 6)) * (1 - mc0 * 2^(-a / 1))
w <- S_sc(a, 1.58, 20); w <- w / sum(w)
fit1 <- function(mt) { o <- optim(c(log(mt[1]), log(2)), function(p) sum(w * (exp(p[1]) * exp(-a / exp(p[2])) - mt)^2)); list(m0 = exp(o$par[1]), gam = exp(o$par[2])) }
mt <- m_true(a); f <- fit1(mt); mf <- f$m0 * exp(-a / f$gam)
cat(sprintf("dual-AI-like: free m0 fit m0 %.3f (true %.3f), half-life %.2f y; max |error| %.3f; weighted mean m true %.3f fit %.3f\n",
  f$m0, mt[1], f$gam * log(2), max(abs(mf - mt)), sum(w * mt), sum(w * mf)))
# m0 fixed at the new-net value, gamman chosen so the g-weighted mean m matches
g2 <- uniroot(function(gm) sum(w * mt[1] * exp(-a / gm)) - sum(w * mt), c(0.01, 100))$root
mf2 <- mt[1] * exp(-a / g2)
cat(sprintf("  m0 = new-net value, mean-matched: half-life %.2f y; max |error| %.3f (at a = %.2f y)\n", g2 * log(2), max(abs(mf2 - mt)), a[which.max(abs(mf2 - mt))]))
# for exposure-weighted protection the relevant quantity is time-averaged killing over the cases window
# (for a single campaign: weight S(a) on 0-3 y, as above)
