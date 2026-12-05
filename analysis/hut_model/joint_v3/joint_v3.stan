// joint_v3: pyrethroid-only, PBO and dual-AI hut trials against site bioassays (agreed 1 Dec 2026).
// Latent logit bioassay survival of trial j's mosquitoes to pyrethroid i:
//   u_ji = mu_i + beta (year_j - 2015)/10 + c_j + e_ji,   c_j ~ N(0, sigma_c),  e_ji ~ N(0, sigma_e)
// Bioassay survivors: beta-binomial, mean logit^-1(u + r_b[site]), rho FIXED per insecticide (rho analysis).
// Hut survivors, every arm: beta-binomial with one FREE rho_h. Logit 24 h survival of an arm with net
// pyrethroid i in trial j:  logit g(v_ji) + eps + r_h[site] - [treatment] (theta_t + lambda_t Delta_ji) exp(zeta)
// (eps: the arm's own residual, or its pyrethroid-only comparator's); 72 h survival: 24 h logit minus omega.
// An arm with both timepoints enters as its 24 h survivors and, of those, its 72 h survivors.
// Scenarios per net type t (1 PBO, 2 dual-AI): reversion-only (theta 0, lambda free), superiority-only
// (lambda 0, theta free), free (both). temper_pbo, temper_dual raise those arms' likelihoods to a power
// (stepping-stone marginal likelihoods); every density in full.
functions {
  real logit_g(real v, real a, real b, int form) {
    if (form == 0) {
      return a * (log(b) - log1m(v));
    }
    return b * (a - (1 - v));
  }
  real bb_lpmf(int x, int n, real p, real rho) {
    real phi = (1 - rho) / rho;
    real q = fmin(fmax(p, 1e-12), 1 - 1e-12);
    return beta_binomial_lpmf(x | n, q * phi, (1 - q) * phi);
  }
  real arm_ll(int has24, int has72, int n, int x24, int x72, real eta24, real omega, real rho_h) {
    real ll = 0;
    if (has24) {
      ll += bb_lpmf(x24 | n, inv_logit(eta24), rho_h);
      if (has72) {
        // survival to 72 h of the 24 h survivors
        ll += bb_lpmf(x72 | x24, exp(log_inv_logit(eta24 - omega) - log_inv_logit(eta24)), rho_h);
      }
    } else {
      ll += bb_lpmf(x72 | n, inv_logit(eta24 - omega), rho_h);
    }
    return ll;
  }
}
data {
  int<lower = 0, upper = 1> form;           // 0 log-logistic, 1 logistic
  int T;                                    // trials
  vector[T] year_c;                         // (year - 2015) / 10
  int S;                                    // sites
  array[T] int<lower = 1, upper = S> site_t;
  int I;                                    // pyrethroids
  int L;                                    // latent (trial, pyrethroid) pairs
  array[L] int<lower = 1, upper = T> trial_l;
  array[L] int<lower = 1, upper = I> pyr_l;
  int NB;                                   // bioassays
  array[NB] int<lower = 1, upper = L> lat_b;
  array[NB] int N_b;
  array[NB] int X_b;                        // survivors
  vector<lower = 0, upper = 1>[NB] rho_b;
  int A;                                    // hut arms
  array[A] int<lower = 1, upper = L> lat_a; // the arm's trial and net pyrethroid
  array[A] int<lower = 1, upper = 3> type_a;  // 1 pyrethroid-only, 2 PBO, 3 dual-AI
  int P;                                    // pyrethroid-only arms
  array[A] int<lower = 1, upper = P> eps_a; // own residual, or the comparator's
  int K;                                    // treatment arms
  array[A] int<lower = 0, upper = K> zeta_a;
  array[A] int n_a;
  array[A] int<lower = 0, upper = 1> has24;
  array[A] int<lower = 0, upper = 1> has72;
  array[A] int x24;
  array[A] int x72;
  array[2] int<lower = 0, upper = 1> theta_free;   // [PBO, dual-AI]
  array[2] int<lower = 0, upper = 1> lambda_free;
  real<lower = 0, upper = 1> temper_pbo;
  real<lower = 0, upper = 1> temper_dual;
}
parameters {
  real<lower = (form == 0 ? 0 : negative_infinity())> a;
  real<lower = 0> b;
  vector[I] mu;
  real beta_year;
  real<lower = 0> sigma_c;
  real<lower = 0> sigma_e;
  vector[T] z_c;
  vector[L] z_e;
  real<lower = 0> sigma_b;
  real<lower = 0> sigma_h;
  vector[S] z_rb;
  vector[S] z_rh;
  real<lower = 0> sigma;
  vector[P] z_eps;
  real<lower = 0> omega;
  real<lower = 0, upper = 1> rho_h;
  array[2] real<lower = 0> theta_p;
  array[2] real<lower = 0, upper = 1> lambda_p;
  vector<lower = 0>[2] tau;
  vector[K] z_zeta;
}
transformed parameters {
  array[2] real theta;
  array[2] real lambda;
  vector[L] u;
  vector[A] eta24;
  for (t in 1:2) {
    theta[t] = theta_free[t] ? theta_p[t] : 0;
    lambda[t] = lambda_free[t] ? lambda_p[t] : 0;
  }
  for (l in 1:L) {
    u[l] = mu[pyr_l[l]] + beta_year * year_c[trial_l[l]] + sigma_c * z_c[trial_l[l]] + sigma_e * z_e[l];
  }
  {
    real lg0 = logit_g(0, a, b, form);
    for (k in 1:A) {
      real lg = logit_g(inv_logit(u[lat_a[k]]), a, b, form);
      eta24[k] = lg + sigma * z_eps[eps_a[k]] + sigma_h * z_rh[site_t[trial_l[lat_a[k]]]];
      if (type_a[k] > 1) {
        int t = type_a[k] - 1;
        eta24[k] -= (theta[t] + lambda[t] * (lg - lg0)) * exp(tau[t] * z_zeta[zeta_a[k]]);
      }
    }
  }
}
model {
  for (o in 1:NB) {
    target += bb_lpmf(X_b[o] | N_b[o], inv_logit(u[lat_b[o]] + sigma_b * z_rb[site_t[trial_l[lat_b[o]]]]), rho_b[o]);
  }
  for (k in 1:A) {
    real ll = arm_ll(has24[k], has72[k], n_a[k], x24[k], x72[k], eta24[k], omega, rho_h);
    target += (type_a[k] == 1 ? 1 : (type_a[k] == 2 ? temper_pbo : temper_dual)) * ll;
  }
  target += normal_lpdf(a | 0, 2) + (form == 0 ? log(2) : 0);
  target += cauchy_lpdf(b | 0, 1) + log(2);
  target += normal_lpdf(mu | 0, 2);
  target += normal_lpdf(beta_year | 0, 1);
  target += normal_lpdf(sigma_c | 0, 2) + log(2);
  target += normal_lpdf(sigma_e | 0, 1) + log(2);
  target += std_normal_lpdf(z_c);
  target += std_normal_lpdf(z_e);
  target += normal_lpdf(sigma_b | 0, 1) + log(2);
  target += normal_lpdf(sigma_h | 0, 1) + log(2);
  target += std_normal_lpdf(z_rb);
  target += std_normal_lpdf(z_rh);
  target += normal_lpdf(sigma | 0, 2) + log(2);
  target += std_normal_lpdf(z_eps);
  target += normal_lpdf(omega | 0, 1) + log(2);
  target += normal_lpdf(theta_p | 0, 3) + 2 * log(2);
  target += normal_lpdf(tau | 0, 1) + 2 * log(2);
  target += std_normal_lpdf(z_zeta);
  // rho_h and lambda_p: uniform(0, 1), density 1
}
generated quantities {
  real ll_pbo = 0;
  real ll_dual = 0;
  for (k in 1:A) {
    if (type_a[k] > 1) {
      real ll = arm_ll(has24[k], has72[k], n_a[k], x24[k], x72[k], eta24[k], omega, rho_h);
      if (type_a[k] == 2) ll_pbo += ll; else ll_dual += ll;
    }
  }
}
