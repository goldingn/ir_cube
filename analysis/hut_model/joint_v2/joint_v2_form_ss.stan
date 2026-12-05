// joint_v2_form_ss: joint_v2.stan without the dual-AI arms, for stepping-stone estimates of
// p(new data | Churcher's 51 rows, form): the likelihood of the data added in joint_v2 (pyrethroid-only
// rows after the first S0, the dual-AI trials' bioassays and pyrethroid-only arms) enters to the power
// pw; ll_new is its full log likelihood. At pw = 0 the marginal likelihood is p(Churcher's 51 | form),
// since every other parameter then has only its proper prior. Run with K = 0, theta_0 and lambda fixed.
// joint_v2: joint/ml/joint_ml.stan (Churcher et al. 2024's bioassay-hut fit
// with a population for the latent bioassay survival, plus the dual-AI
// trials), with three changes for the extended data:
// 1. the pyrethroid-only part has Churcher's 51 rows plus new rows (same
//    likelihood; new sites get new site effects);
// 2. the dual-AI part is indexed by trial j (one pyrethroid-only arm, latent
//    bioassay survival w_j, residual eps_j) and dual-AI arm k (each with its
//    own zeta_k and a pointer to its trial), so a pyrethroid-only arm compared
//    with two dual-AI nets enters once;
// 3. a dual-AI trial's site bioassay, where there is one, is a binomial
//    observation of its latent bioassay survival with the site's bioassay
//    effect r_b. No bioassay is used twice: trials whose only bioassay is the
//    same one (e.g. one baseline test for three yearly rounds) share one
//    latent value (index wi), and a dual-AI trial whose pyrethroid-only arm
//    and bioassay are already one of Churcher's 51 rows takes that row's
//    latent bioassay survival (link).
// Dual-AI hut survival: logit s2 = logit s1 - (theta_0 + lambda Delta) exp(zeta),
// Delta = logit g(w) - logit g(0). Every density in full (target +=, with its
// normalising constant, and log 2 for half-distributions) for marginal
// likelihoods. form: 0 log-logistic, a (log b - log k); 1 logistic, b (a - k)
functions {
  real logit_g(real v, real a, real b, int form) {
    if (form == 0) {
      return a * (log(b) - log1m(v));
    }
    return b * (a - (1 - v));
  }
}
data {
  int S;                                  // pyrethroid-only rows (Churcher's 51 first)
  int S0;                                 // Churcher's rows
  real<lower = 0, upper = 1> pw;          // power on the new data's likelihood
  array[S] int N_b;
  array[S] int N_h;
  array[S] int X_b;                       // bioassay survivors
  array[S] int X_h;                       // hut survivors
  int nsite;                              // all sites
  int nsite_b;                            // sites with a bioassay: indices 1..nsite_b
  array[S] int<lower = 1, upper = nsite_b> site;
  int J;                                  // dual-AI trials (pyrethroid-only arms)
  array[J] int n1;
  array[J] int y1;                        // pyrethroid-only hut survivors
  array[J] int<lower = 1, upper = nsite> site_j;
  array[J] int<lower = 0, upper = S> link;  // row of the pyrethroid-only part with this trial's bioassay (0: none)
  int W;                                  // latent bioassay survivals of the other dual-AI trials
  array[J] int<lower = 0, upper = W> wi;  // each trial's (0 when linked)
  int Wb;                                 // those with a bioassay
  array[Wb] int<lower = 1, upper = W> wb;
  array[Wb] int N_bw;
  array[Wb] int X_bw;                     // bioassay survivors
  array[Wb] int<lower = 1, upper = nsite_b> site_w;
  int K;                                  // dual-AI arms
  array[K] int<lower = 1, upper = J> trial_k;
  array[K] int n2;
  array[K] int y2;                        // dual-AI hut survivors
  int<lower = 0, upper = 1> form;
  real<lower = 0> ab_scale;               // multiplier on the prior scales of a and b
  real<lower = 0> theta_sd;               // prior SD of theta_0 (half-normal)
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
  vector[nsite_b] r_b;
  vector[nsite] z_h;                      // site effects on hut survival
  real<lower = 0> sigma_b;
  real<lower = 0> sigma_h;
  real mu_v;
  real<lower = 0> sigma_v;
  real delta;                             // dual-AI trials' shift in logit w
  vector[W] z_w;
  vector[J] z_eps;
  vector[K] z_zeta;
  array[theta_free] real<lower = 0> theta_p;
  array[lambda_free] real<lower = 0, upper = 1> lambda_p;
  real<lower = 0> tau;
}
transformed parameters {
  real theta_0 = theta_free ? theta_p[1] : 0;
  real lambda = lambda_free ? lambda_p[1] : lambda_fixed;
  vector[nsite] r_h = sigma_h * z_h;
  vector[W] logit_wl = mu_v + delta + sigma_v * z_w;
  vector[J] logit_w;
  vector[J] Delta;
  vector[J] logit_s1;
  vector[K] logit_s2;
  for (j in 1:J) {
    logit_w[j] = link[j] > 0 ? logit_v[link[j]] : logit_wl[wi[j]];
  }
  for (j in 1:J) {
    real w = inv_logit(logit_w[j]);
    Delta[j] = logit_g(w, a, b, form) - logit_g(0, a, b, form);
    logit_s1[j] = logit_g(w, a, b, form) + sigma * z_eps[j] + r_h[site_j[j]];
  }
  real ll_new = binomial_logit_lpmf(X_b[(S0 + 1):S] | N_b[(S0 + 1):S], logit_v[(S0 + 1):S] + r_b[site[(S0 + 1):S]])
                + binomial_logit_lpmf(X_h[(S0 + 1):S] | N_h[(S0 + 1):S], to_vector(theta_h_logit[(S0 + 1):S]) + r_h[site[(S0 + 1):S]])
                + binomial_logit_lpmf(X_bw | N_bw, logit_wl[wb] + r_b[site_w])
                + binomial_logit_lpmf(y1 | n1, logit_s1);
  for (k in 1:K) {
    int j = trial_k[k];
    logit_s2[k] = logit_s1[j] - (theta_0 + lambda * Delta[j]) * exp(tau * z_zeta[k]);
  }
}
model {
  vector[S] theta_h_bar_logit;
  for (i in 1:S) {
    theta_h_bar_logit[i] = logit_g(inv_logit(logit_v[i]), a, b, form);
  }
  // pyrethroid-only trials
  target += binomial_logit_lpmf(X_b[1:S0] | N_b[1:S0], logit_v[1:S0] + r_b[site[1:S0]]);
  target += binomial_logit_lpmf(X_h[1:S0] | N_h[1:S0], to_vector(theta_h_logit[1:S0]) + r_h[site[1:S0]]);
  target += normal_lpdf(theta_h_logit | theta_h_bar_logit, sigma);
  target += normal_lpdf(logit_v | mu_v, sigma_v);
  target += cauchy_lpdf(b | 0, ab_scale) + log(2);
  target += normal_lpdf(a | 0, 2 * ab_scale) + (form == 0 ? log(2) : 0);
  target += normal_lpdf(sigma | 0, 2) + log(2);
  target += normal_lpdf(r_b | 0, sigma_b);
  target += std_normal_lpdf(z_h);
  target += normal_lpdf(sigma_b | 0, 1) + log(2);
  target += normal_lpdf(sigma_h | 0, 1) + log(2);
  target += normal_lpdf(mu_v | 0, 2);
  target += normal_lpdf(sigma_v | 0, 2) + log(2);
  // dual-AI trials' priors (no dual-AI arms here); the new data's likelihood to the power pw
  target += normal_lpdf(delta | 0, 1);
  target += std_normal_lpdf(z_w);
  target += std_normal_lpdf(z_eps);
  target += std_normal_lpdf(z_zeta);
  if (theta_free) {
    target += normal_lpdf(theta_p[1] | 0, theta_sd) + log(2);
  }
  target += normal_lpdf(tau | 0, 1) + log(2);
  target += pw * ll_new;
}
generated quantities {
  // dual-AI hut mortality at bioassay mortality k for a new trial at the
  // population mean site (no site effect), as MINT reads it
  vector[6] k_grid = [0.01, 0.2, 0.4, 0.6, 0.8, 1]';
  vector[6] m1_grid;
  vector[6] m2_grid;
  for (g in 1:6) {
    real l1 = logit_g(1 - k_grid[g], a, b, form);
    m1_grid[g] = 1 - inv_logit(l1);
    m2_grid[g] = 1 - inv_logit(l1 - (theta_0 + lambda * (l1 - logit_g(0, a, b, form))));
  }
}
