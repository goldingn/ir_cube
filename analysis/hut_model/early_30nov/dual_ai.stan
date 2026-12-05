// Dual-AI hut mortality against pyrethroid-only hut mortality (Churcher et
// al. 2024's model): d ~ beta-binomial(n, k mu, k (1 - mu)), with
// logit(mu) = alpha_1 + alpha_2 x, x the pyrethroid-only mortality or its
// logit (logit_x); their priors. double_count adds their extra binomial
// likelihood of the same counts, to reproduce their fit
data {
  int<lower = 1> N;
  array[N] int<lower = 0> n;
  array[N] int<lower = 0> d;
  vector<lower = 0, upper = 1>[N] x;
  int<lower = 0, upper = 1> logit_x;
  int<lower = 0, upper = 1> double_count;
}
transformed data {
  vector[N] predictor = logit_x ? logit(x) : x;
}
parameters {
  real alpha_1;
  real alpha_2;
  real<lower = 0> k;
}
transformed parameters {
  vector[N] alpha = alpha_1 + alpha_2 * predictor;
}
model {
  alpha_1 ~ normal(0, 10);
  alpha_2 ~ normal(0, 10);
  k ~ lognormal(1, 1.5);
  if (double_count) {
    d ~ binomial_logit(n, alpha);
  }
  d ~ beta_binomial(n, k * inv_logit(alpha), k * (1 - inv_logit(alpha)));
}
