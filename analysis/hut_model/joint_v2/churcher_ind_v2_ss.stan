// churcher_ind_v2_ss: churcher_ind_v2.stan for stepping-stone estimates (power pw on the dual-AI
// arms' likelihood, ll2 its full log likelihood).
// joint/ml/churcher_ind.stan (Churcher et al.'s dual-AI model with independent
// parameters, on the dual-AI trials alone), indexed by trial j (pyrethroid-only
// arm, latent mortality m1) and dual-AI arm k (pointer trial_k), as joint_v2:
// a pyrethroid-only arm compared with two dual-AI nets enters once. The
// dual-AI counts are beta-binomial around their logistic in m1 (probability
// scale). Their priors (2024 fit); a hierarchical prior for logit m1. Every
// density in full, for marginal likelihoods
data {
  int J;
  array[J] int n1;
  array[J] int y1;                        // pyrethroid-only hut deaths
  int K;
  array[K] int<lower = 1, upper = J> trial_k;
  array[K] int n2;
  array[K] int y2;                        // dual-AI hut deaths
  real<lower = 0, upper = 1> pw;
  real<lower = 0> beta_sd;
}
parameters {
  real beta_1;
  real beta_2;
  real<lower = 0> phi;
  real mu_1;
  real<lower = 0> sigma_1;
  vector[J] z_1;
}
transformed parameters {
  vector[J] m1 = inv_logit(mu_1 + sigma_1 * z_1);
  vector[K] mu = inv_logit(beta_1 + beta_2 * m1[trial_k]);
}
model {
  target += normal_lpdf(beta_1 | 0, beta_sd);
  target += normal_lpdf(beta_2 | 0, beta_sd);
  target += lognormal_lpdf(phi | 1, 1.5);
  target += normal_lpdf(mu_1 | 0, 2);
  target += normal_lpdf(sigma_1 | 0, 2) + log(2);
  target += std_normal_lpdf(z_1);
  target += binomial_lpmf(y1 | n1, m1);
  target += pw * beta_binomial_lpmf(y2 | n2, phi * mu, phi * (1 - mu));
}
generated quantities {
  real ll2 = beta_binomial_lpmf(y2 | n2, phi * mu, phi * (1 - mu));
}
