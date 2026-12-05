// Discriminating-dose bioassay survival vs experimental hut (EHT) survival
// for pyrethroid-only nets: Nash et al. 2021 (Curr Res Parasitol Vector-Borne
// Dis 1:100047) eqs 1-7, as in their Supplementary files 4 (log-logistic) and
// 5 (logistic), with a choice of bioassay measurement model.
//
// Nash's model is form 1 or 2 with bioassay_model 1, latent_prior 1 and
// bioassay_location 1. bioassay_location 0 drops the location effect on
// bioassay survival (a sensitivity check, not in Nash).
//
// Indexes: population p (one latent bioassay survival each), bioassay j, hut
// arm k. Nash's own handling has one population, one bioassay and one hut arm
// per data row (pop_b[j] = j, pop_h[k] = k, P = B = K = rows).
//
// Equivalences with Nash's code:
// - the latent survival theta_b ~ U(0, 1) is written on the logit scale,
//   logit_theta_b ~ logistic(0, 1), which is the same distribution;
// - logit f is computed in closed form (functions below), which is
//   algebraically identical to Nash's logit(f(.));
// - logit latent hut survival ~ N(logit f, sigma) is written non-centred,
//   theta_h_logit = logit f + sigma * z_h with z_h ~ N(0, 1), which is the
//   same distribution. With the beta-binomial the posterior of sigma reaches
//   down to 0 (the latent bioassay values can absorb the scatter about the
//   curve), and in Nash's centred form that funnel gives divergences.

functions {
  // Logit hut survival on the logistic curve (Nash eq 6), given the logit of
  // latent bioassay survival x:
  //   f = 1 - 1 / (1 + exp(-((1 - x) - a) * b))
  //   logit f = (a - (1 - x)) * b
  real logit_hut_survival_logistic(real logit_x, real a, real b) {
    return (a - inv_logit(-logit_x)) * b;
  }

  // Logit hut survival on the log-logistic curve (Nash eq 7):
  //   f = 1 - 1 / (1 + ((1 - x) / b)^(-a))
  //   logit f = a * (log(b) - log(1 - x))
  // log(1 - x) = log_inv_logit(-logit_x) keeps precision when x is near 1.
  real logit_hut_survival_loglogistic(real logit_x, real a, real b) {
    return a * (log(b) - log_inv_logit(-logit_x));
  }
}

data {
  int<lower=1, upper=2> form;            // 1 logistic (eq 6), 2 log-logistic (eq 7)
  int<lower=1, upper=2> bioassay_model;  // 1 binomial (Nash), 2 beta-binomial
  int<lower=1, upper=2> latent_prior;    // 1 U(0, 1) (Nash), 2 normal on logit
  real latent_prior_mu;                  // used if latent_prior == 2
  real<lower=0> latent_prior_sd;         // used if latent_prior == 2
  int<lower=0, upper=1> bioassay_location; // 1 location effect on bioassay survival (Nash), 0 none

  int<lower=1> P;                        // populations (latent bioassay values)
  int<lower=1> nsite;                    // locations

  int<lower=1> B;                        // bioassays
  array[B] int<lower=1> N_b;             // mosquitoes tested
  array[B] int<lower=0> X_b;             // mosquitoes alive
  array[B] int<lower=1, upper=P> pop_b;
  array[B] int<lower=1, upper=nsite> site_b;
  vector<lower=0, upper=1>[B] rho_b;     // beta-binomial ICC, fixed

  int<lower=1> K;                        // hut arms
  array[K] int<lower=1> N_h;             // mosquitoes collected
  array[K] int<lower=0> X_h;             // mosquitoes alive
  array[K] int<lower=1, upper=P> pop_h;
  array[K] int<lower=1, upper=nsite> site_h;
}

transformed data {
  // beta-binomial precision: for true survival t, alive ~
  // BetaBinomial(n, t * phi, (1 - t) * phi), variance n t (1 - t) (1 + (n - 1) rho)
  vector[B] phi_b = 1 ./ rho_b - 1;
}

parameters {
  vector[P] logit_theta_b;               // logit latent bioassay survival
  vector[K] z_h;                         // standardised hut residual
  real<lower=0> b;
  real<lower=(form == 2 ? 0 : negative_infinity())> a;
  real<lower=0> sigma;
  vector[bioassay_location ? nsite : 0] r_b;
  vector[nsite] r_h;
  array[bioassay_location] real<lower=0> sigma_b;
  real<lower=0> sigma_h;
}

transformed parameters {
  vector[K] theta_h_bar_logit;           // logit f at the latent bioassay value
  for (k in 1:K) {
    if (form == 1)
      theta_h_bar_logit[k] = logit_hut_survival_logistic(logit_theta_b[pop_h[k]], a, b);
    else
      theta_h_bar_logit[k] = logit_hut_survival_loglogistic(logit_theta_b[pop_h[k]], a, b);
  }
  vector[K] theta_h_logit = theta_h_bar_logit + sigma * z_h;  // logit latent hut survival
}

model {
  // bioassay survival with location effect, eqs 1-2
  vector[B] logit_theta_obs = logit_theta_b[pop_b];
  if (bioassay_location) {
    logit_theta_obs += r_b[site_b];
    r_b ~ normal(0, sigma_b[1]);
    sigma_b ~ normal(0, 1);
  }
  if (bioassay_model == 1) {
    X_b ~ binomial_logit(N_b, logit_theta_obs);
  } else {
    X_b ~ beta_binomial(N_b, inv_logit(logit_theta_obs) .* phi_b,
                        inv_logit(-logit_theta_obs) .* phi_b);
  }

  // hut survival with location effect, eqs 3-5
  X_h ~ binomial_logit(N_h, theta_h_logit + r_h[site_h]);
  z_h ~ std_normal();                    // theta_h_logit ~ N(logit f, sigma)

  // prior on latent bioassay survival
  if (latent_prior == 1)
    logit_theta_b ~ logistic(0, 1);      // theta_b ~ U(0, 1)
  else
    logit_theta_b ~ normal(latent_prior_mu, latent_prior_sd);

  // priors as Nash
  b ~ cauchy(0, 1);
  a ~ normal(0, 2);
  sigma ~ normal(0, 2);
  r_h ~ normal(0, sigma_h);
  sigma_h ~ normal(0, 1);
}

generated quantities {
  vector[P] mort_latent = inv_logit(-logit_theta_b);  // latent bioassay mortality
}
