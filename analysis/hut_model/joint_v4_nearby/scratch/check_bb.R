# the nearby beta-binomial as coded (lgamma form) equals the beta-binomial density (lbeta form)
set.seed(1)
N <- sample(20:300, 1000, TRUE); X <- rbinom(1000, N, runif(1000)); eta <- rnorm(1000, 0, 4); rho <- runif(1000, 0.09, 0.15)
phi <- (1 - rho) / rho; a <- (1e-12 + (1 - 2e-12) * plogis(eta)) * phi; b <- (1e-12 + (1 - 2e-12) * plogis(-eta)) * phi
coded <- sum(lchoose(N, X) + lgamma(phi) - lgamma(N + phi)) + sum(lgamma(X + a) - lgamma(a) + lgamma(N - X + b) - lgamma(b))
ref <- sum(lchoose(N, X) + lbeta(X + a, N - X + b) - lbeta(a, b))
cat("coded", coded, "reference", ref, "difference", coded - ref, "\n")
