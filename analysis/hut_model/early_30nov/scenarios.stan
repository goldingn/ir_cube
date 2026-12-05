// Dual-AI hut survival s2 against pyrethroid-only hut survival s1 (fixed, as
// observed), nesting the scenarios: s2 = min(s1, rho s1* (s1 / s1*)^gamma),
// rho the dual-AI net's survival at no resistance relative to the
// pyrethroid-only net's (s1*), gamma the share of the pyrethroid-only net's
// loss to resistance (log survival) it also suffers. Either fixed by the
// scenario or free (uniform on [0, 1]); beta-binomial dual-AI counts
data {
  int<lower = 1> N;
  array[N] int<lower = 0> n;
  array[N] int<lower = 0> d;
  vector<lower = 0, upper = 1>[N] x;
  real<lower = 0, upper = 1> s1_star;
  int<lower = 0, upper = 1> rho_free;
  real rho_fixed;
  int<lower = 0, upper = 1> gamma_free;
  real gamma_fixed;
}
parameters {
  array[rho_free] real<lower = 0, upper = 1> rho_p;
  array[gamma_free] real<lower = 0, upper = 1> gamma_p;
  real<lower = 0> k;
}
transformed parameters {
  real rho = rho_free ? rho_p[1] : rho_fixed;
  real gamma = gamma_free ? gamma_p[1] : gamma_fixed;
  vector[N] mu;
  for (i in 1:N) {
    real s1 = 1 - x[i];
    real s2 = fmin(s1, rho * s1_star * pow(s1 / s1_star, gamma));
    mu[i] = fmin(fmax(1 - s2, 1e-9), 1 - 1e-9);
  }
}
model {
  k ~ lognormal(1, 1.5);
  d ~ beta_binomial(n, k * mu, k * (1 - mu));
}
generated quantities {
  vector[N] log_lik;
  for (i in 1:N) {
    log_lik[i] = beta_binomial_lpmf(d[i] | n[i], k * mu[i], k * (1 - mu[i]));
  }
}
