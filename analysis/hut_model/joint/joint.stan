// Joint model: Churcher et al. 2024's bioassay-hut fit (their v1 model, on
// survival, 51 trials) with a population for the latent bioassay survival,
// and the dual-AI trials, whose latent bioassay survival w and site effect
// share that structure. Dual-AI hut survival: logit s2 = logit s1 -
// (theta_0 + lambda Delta) exp(zeta), Delta = logit g(w) - logit g(0) =
// -a log(1 - w), the pyrethroid-only net's loss to resistance at the site
// (the site terms cancel). Scenario flags fix theta_0 = 0 and/or lambda.
// form selects Nash's functional form for the bioassay-hut curve, as logit
// hut survival against bioassay survival v (k = 1 - v the mortality):
// 0 log-logistic (Churcher's), a (log b - log k); 1 logistic (Nash's
// Supplementary file 5), b (a - k)
functions {
  real logit_g(real v, real a, real b, int form) {
    if (form == 0) {
      return a * (log(b) - log1m(v));
    }
    return b * (a - (1 - v));
  }
}
data {
  int S;                                  // Churcher's trials
  array[S] int N_b;
  array[S] int N_h;
  array[S] int X_b;                       // bioassay survivors
  array[S] int X_h;                       // hut survivors
  int nsite;                              // sites: Churcher's, then new ones
  int nsite_churcher;
  array[S] int site;
  int J;                                  // dual-AI trials
  array[J] int n1;
  array[J] int y1;                        // pyrethroid-only hut survivors
  array[J] int n2;
  array[J] int y2;                        // dual-AI hut survivors
  array[J] int site_j;
  int<lower = 0, upper = 1> form;
  int<lower = 0, upper = 1> theta_free;
  int<lower = 0, upper = 1> lambda_free;
  real lambda_fixed;
}
parameters {
  vector[S] logit_v;                      // latent bioassay survival
  array[S] real theta_h_logit;
  real<lower = 0> b;
  real<lower = (form == 0 ? 0 : negative_infinity())> a;
  real<lower = 0> sigma;
  vector[nsite_churcher] r_b;
  vector[nsite] z_h;                      // site effects on hut survival
  real<lower = 0> sigma_b;
  real<lower = 0> sigma_h;
  real mu_v;
  real<lower = 0> sigma_v;
  real delta;                             // dual-AI trials' shift in logit w
  vector[J] z_w;
  vector[J] z_eps;
  vector[J] z_zeta;
  array[theta_free] real<lower = 0> theta_p;
  array[lambda_free] real<lower = 0, upper = 1> lambda_p;
  real<lower = 0> tau;
}
transformed parameters {
  real theta_0 = theta_free ? theta_p[1] : 0;
  real lambda = lambda_free ? lambda_p[1] : lambda_fixed;
  vector[nsite] r_h = sigma_h * z_h;
  vector[J] logit_w = mu_v + delta + sigma_v * z_w;
  vector[J] Delta;
  vector[J] logit_s1;
  vector[J] logit_s2;
  for (j in 1:J) {
    real w = inv_logit(logit_w[j]);
    Delta[j] = logit_g(w, a, b, form) - logit_g(0, a, b, form);
    logit_s1[j] = logit_g(w, a, b, form) + sigma * z_eps[j] + r_h[site_j[j]];
    logit_s2[j] = logit_s1[j] - (theta_0 + lambda * Delta[j]) * exp(tau * z_zeta[j]);
  }
}
model {
  // Churcher's trials (their model, but a common population for logit v)
  vector[S] theta_h_bar_logit;
  for (i in 1:S) {
    theta_h_bar_logit[i] = logit_g(inv_logit(logit_v[i]), a, b, form);
  }
  X_b ~ binomial_logit(N_b, logit_v + r_b[site]);
  X_h ~ binomial_logit(N_h, to_vector(theta_h_logit) + r_h[site]);
  theta_h_logit ~ normal(theta_h_bar_logit, sigma);
  logit_v ~ normal(mu_v, sigma_v);
  b ~ cauchy(0, 1);
  a ~ normal(0, 2);
  sigma ~ normal(0, 2);
  r_b ~ normal(0, sigma_b);
  z_h ~ std_normal();
  sigma_b ~ normal(0, 1);
  sigma_h ~ normal(0, 1);
  mu_v ~ normal(0, 2);
  sigma_v ~ normal(0, 2);
  // dual-AI trials
  delta ~ normal(0, 1);
  z_w ~ std_normal();
  z_eps ~ std_normal();
  z_zeta ~ std_normal();
  theta_p ~ normal(0, 3);
  tau ~ normal(0, 1);
  y1 ~ binomial_logit(n1, logit_s1);
  y2 ~ binomial_logit(n2, logit_s2);
}
generated quantities {
  // dual-AI hut mortality at bioassay mortality k for a new trial at the
  // population mean site (no site effect), as MINT reads it: k = 0.01, 0.2,
  // ..., 1 (k = 0 is Delta = infinity)
  vector[6] k_grid = [0.01, 0.2, 0.4, 0.6, 0.8, 1]';
  vector[6] m1_grid;
  vector[6] m2_grid;
  for (g in 1:6) {
    real l1 = logit_g(1 - k_grid[g], a, b, form);
    m1_grid[g] = 1 - inv_logit(l1);
    m2_grid[g] = 1 - inv_logit(l1 - (theta_0 + lambda * (l1 - logit_g(0, a, b, form))));
  }
}
