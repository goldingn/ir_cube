// joint_v4_nearby (2 Dec 2026): joint_v4.stan unchanged, plus bioassays from the region around each hut site
// (IR cube bioassay set, located hut sites only). A nearby bioassay o, at IR cube grid cell (location) l, in year y_o,
// with pyrethroid i, is attached to a set G(o) of hut populations (common.R: nearby_data()); its logit survival is the
// population latent for pyrethroid i at year y_o plus a location deviation (and, with loc_slope = 1, a location slope):
//   logit q_o = mu_bar + m_i + beta (y_o - 2015)/10 + mean_{p in G(o)} c_p + d_l [+ g_l (y_o - ybar_G(o))/10],
//   d_l ~ N(0, sigma_loc^2), g_l ~ N(0, sigma_slope^2); survivors beta-binomial with rho fixed per insecticide.
// Nearby bioassays do not carry the hut site's bioassay effect r_b. With NN = 0 the model is joint_v4.stan.
// Below: the joint_v4 header.
// joint_v4: additive-hazard model of experimental hut trial mortality against site bioassays (1 Dec 2026;
// notation as doc/supp_hut_trial_model.md on branch epi-impact).
// Survival p = exp(-Lambda0) S: background Lambda0 (x (1 + delta0) at 72 h) and the insecticide pulse
// H = E [d_P(A) Lambda_P + d_t(A) Lambda_t], which kills F = 1 - exp(-H) by 72 h, the share H / (H + kappa) of these
// by 24 h. Lambda_P = psi0 + psi1 g(k), g(k) = k^gamma (gamma = 1 in the main model); Delta = psi1 (1 - g(k));
// Lambda_t = theta_t + lambda_t Delta (t: 1 PBO, 2 dual-AI); d_x(A) = 2^(-A / tau_x). Exposure E: site, trial and,
// for dual-AI arms only, arm effects.
// Bioassays: beta-binomial, rho fixed per insecticide; logit q = u + r_b; u = mu_bar + m_i + beta (y - 2015)/10 + c_p,
// one latent per (population, pyrethroid): trials sharing a bioassay test form one population. Hut counts
// beta-binomial with one free rho_h; an arm with both timepoints enters as its 24 h survivors and, of those, its 72 h
// survivors.
// Options (data): theta_free / lambda_free fix theta_t or lambda_t at 0 (scenarios); theta_scale sets the prior scale
// of theta_t; concave = 1 frees gamma = exp(-omega) <= 1 (sensitivity test); churcher = 1 fixes Churcher et al.'s
// (2024) chain: psi0 = 0, psi1 and gamma fixed, dual-AI Lambda_D = a_C + (b_C - 1) Lambda_P. temper_pyr,
// temper_pbo, temper_dual raise the arms' likelihoods to a power (stepping-stone marginal likelihoods); every density
// in full.
functions {
  // beta-binomial with mean p and intra-class correlation rho. It tends to the binomial as rho -> 0, and below
  // rho = 1e-8 Stan's beta_binomial_lpmf loses all precision (the lbeta terms grow like 1 / rho and cancel), so the
  // binomial limit is used there; the two differ by O(n rho), negligible at these arm sizes
  real bb_lpmf(int x, int n, real p, real rho) {
    real q = fmin(fmax(p, 1e-12), 1 - 1e-12);
    if (rho < 1e-8) {
      return binomial_lpmf(x | n, q);
    } else {
      real phi = (1 - rho) / rho;
      return beta_binomial_lpmf(x | n, q * phi, (1 - q) * phi);
    }
  }
  // log-likelihood of one hut arm from its cumulative hazards to 24 and 72 h
  real arm_ll(int has24, int has72, int n, int x24, int x72, real L24, real L72, real rho_h) {
    real ll = 0;
    if (has24) {
      ll += bb_lpmf(x24 | n, exp(-L24), rho_h);
      if (has72) {
        ll += bb_lpmf(x72 | x24, exp(-(L72 - L24)), rho_h);
      }
    } else {
      ll += bb_lpmf(x72 | n, exp(-L72), rho_h);
    }
    return ll;
  }
}
data {
  int T;                                    // trials
  int S;                                    // sites
  array[T] int<lower = 1, upper = S> site_t;
  int P;                                    // populations (trials sharing a bioassay test)
  vector[P] year_p;                         // (year - 2015) / 10
  array[P] int<lower = 1, upper = S> site_p;
  int I;                                    // pyrethroids
  int L;                                    // latent (population, pyrethroid) pairs
  array[L] int<lower = 1, upper = P> pop_l;
  array[L] int<lower = 1, upper = I> pyr_l;
  int NB;                                   // bioassays
  array[NB] int<lower = 1, upper = L> lat_b;
  array[NB] int N_b;
  array[NB] int X_b;                        // survivors
  vector<lower = 0, upper = 1>[NB] rho_b;
  int A;                                    // hut arms
  array[A] int<lower = 0, upper = 3> type_a;  // 0 untreated, 1 pyrethroid-only, 2 PBO, 3 dual-AI
  array[A] int<lower = 1, upper = T> trial_a;
  array[A] int<lower = 0, upper = L> lat_a; // the arm's population and net pyrethroid (0: untreated)
  vector<lower = 0>[A] age_a;               // years of household use
  int K;                                    // dual-AI arms
  array[A] int<lower = 0, upper = K> xi_a;  // index of the arm effect (0: not dual-AI)
  array[A] int n_a;
  array[A] int<lower = 0, upper = 1> has24;
  array[A] int<lower = 0, upper = 1> has72;
  array[A] int x24;                         // survivors
  array[A] int x72;
  int<lower = 0, upper = 1> psi0_free;
  array[2] int<lower = 0, upper = 1> theta_free;   // [PBO, dual-AI]
  array[2] int<lower = 0, upper = 1> lambda_free;
  array[2] real<lower = 0> theta_scale;
  int<lower = 0, upper = 1> concave;
  int<lower = 0, upper = 1> churcher;
  real<lower = 0> psi1_fix;                 // churcher = 1: fixed values
  real<lower = 0> gamma_fix;
  real<lower = 0> a_C;
  real<lower = 0> b_C;
  real<lower = 0, upper = 1> temper_pyr;
  real<lower = 0, upper = 1> temper_pbo;
  real<lower = 0, upper = 1> temper_dual;
  // nearby bioassays
  int<lower = 0> NN;                        // nearby bioassays (0: none)
  int<lower = 0> NLOC;                      // nearby locations (IR cube grid cells)
  int<lower = 0> NG;                        // anchor groups: sets of hut populations a nearby bioassay is attached to
  matrix[NG, P] W_g;                        // equal weights over each group's populations (rows sum to 1)
  array[NN] int<lower = 1, upper = NLOC> loc_n;
  array[NN] int<lower = 1, upper = NG> grp_n;
  array[NN] int<lower = 1, upper = I> pyr_n;
  vector[NN] year_n;                        // (year - 2015) / 10
  vector[NN] dt_n;                          // (year - mean year of the anchor group) / 10
  array[NN] int N_n;
  array[NN] int X_n;                        // survivors
  vector<lower = 0, upper = 1>[NN] rho_n;
  int<lower = 0, upper = 1> loc_slope;
}
transformed data {
  int psi_free = 1 - churcher;
  // nearby bioassays: beta-binomial with a = q phi, b = (1 - q) phi, phi = (1 - rho) / rho fixed, so a + b = phi and
  // log p(X | N) = lchoose(N, X) + lgamma(phi) - lgamma(N + phi) + lgamma(X + a) - lgamma(a) + lgamma(N - X + b)
  // - lgamma(b): the same density as beta_binomial_lpmf, with the terms free of q computed once here
  vector[NN] phi_n = (1 - rho_n) ./ rho_n;
  vector[NN] X_v = to_vector(X_n);
  vector[NN] D_v = to_vector(N_n) - to_vector(X_n);
  real bb_const = 0;
  for (o in 1:NN) {
    bb_const += lchoose(N_n[o], X_n[o]) + lgamma(phi_n[o]) - lgamma(N_n[o] + phi_n[o]);
  }
}
parameters {
  real mu_bar;
  vector[I] m;
  real beta_year;
  real<lower = 0> sigma_c;
  vector[P] z_c;
  real<lower = 0> sigma_b;
  vector[S] z_rb;
  real alpha;                               // log background cumulative hazard to 24 h
  real<lower = 0> delta0;                   // background holding factor 1 + delta0 at 72 h
  real<lower = 0> sigma_0;
  vector[S] z_r0;
  real<lower = 0> sigma_eps0;
  vector[T] z_eps0;
  real<lower = 0> sigma_x;
  vector[S] z_rx;
  real<lower = 0> sigma_epsx;
  vector[T] z_epsx;
  real<lower = 0> sigma_xi;                 // dual-AI arms
  vector[K] z_xi;
  array[psi0_free * psi_free] real<lower = 0> psi0_p;
  array[psi_free] real<lower = 0> psi1_p;
  array[concave] real<lower = 0> omega;
  real<lower = 0> kappa;                    // pulse at which half the insecticide deaths occur by 24 h
  array[2] real<lower = 0> theta_p;
  array[2] real<lower = 0, upper = 1> lambda_p;
  vector<lower = 0>[3] tau;                 // half-lives, years: pyrethroid, PBO, dual-AI
  real<lower = 0, upper = 1> rho_h;
  // nearby bioassays
  array[NN > 0] real<lower = 0> sigma_loc;
  vector[NLOC] z_loc;
  array[(NN > 0) * loc_slope] real<lower = 0> sigma_slope;
  vector[NLOC * loc_slope] z_slope;
}
transformed parameters {
  real psi0 = (psi0_free && psi_free) ? psi0_p[1] : 0;
  real psi1 = psi_free ? psi1_p[1] : psi1_fix;
  real gamma = churcher ? gamma_fix : (concave ? exp(-omega[1]) : 1);
  array[2] real theta;
  array[2] real lambda;
  vector[L] k;
  vector[A] L24;
  vector[A] L72;
  for (t in 1:2) {
    theta[t] = theta_free[t] ? theta_p[t] : 0;
    lambda[t] = lambda_free[t] ? lambda_p[t] : 0;
  }
  for (l in 1:L) {
    k[l] = 1 - inv_logit(mu_bar + m[pyr_l[l]] + beta_year * year_p[pop_l[l]] + sigma_c * z_c[pop_l[l]]);
  }
  for (a in 1:A) {
    int j = trial_a[a];
    real bg = exp(alpha + sigma_0 * z_r0[site_t[j]] + sigma_eps0 * z_eps0[j]);   // to 24 h
    L24[a] = bg;
    L72[a] = (1 + delta0) * bg;
    if (type_a[a] > 0) {
      real g = pow(k[lat_a[a]], gamma);
      real hp = psi0 + psi1 * g;            // pyrethroid hazard of an unused net
      real ins = exp2(-age_a[a] / tau[1]) * hp;
      real log_E = sigma_x * z_rx[site_t[j]] + sigma_epsx * z_epsx[j];
      if (type_a[a] == 3) {
        log_E += sigma_xi * z_xi[xi_a[a]];
      }
      if (type_a[a] > 1) {
        int t = type_a[a] - 1;
        real ht = (churcher && t == 2) ? a_C + (b_C - 1) * hp : theta[t] + lambda[t] * psi1 * (1 - g);
        ins += exp2(-age_a[a] / tau[type_a[a]]) * ht;
      }
      // pulse H kills 1 - exp(-H) by 72 h; the share H / (H + kappa) of these by 24 h
      real H = exp(log_E) * ins;
      L24[a] -= log1m(H / (H + kappa) * -expm1(-H));
      L72[a] += H;
    }
  }
}
model {
  for (o in 1:NB) {
    target += bb_lpmf(X_b[o] | N_b[o], inv_logit(logit(1 - k[lat_b[o]]) + sigma_b * z_rb[site_p[pop_l[lat_b[o]]]]),
                      rho_b[o]);
  }
  for (a in 1:A) {
    real ll = arm_ll(has24[a], has72[a], n_a[a], x24[a], x72[a], L24[a], L72[a], rho_h);
    target += (type_a[a] == 1 ? temper_pyr : (type_a[a] == 2 ? temper_pbo : (type_a[a] == 3 ? temper_dual : 1))) * ll;
  }
  // priors (normalised; half-normals carry log 2)
  target += normal_lpdf(mu_bar | 0, 2);
  target += normal_lpdf(m | 0, 1);
  target += normal_lpdf(beta_year | 0, 2);
  target += normal_lpdf(sigma_c | 0, 1) + log(2);
  target += std_normal_lpdf(z_c);
  target += normal_lpdf(sigma_b | 0, 2) + log(2);   // scale 1 constrained it (prior check, 1 Dec)
  target += std_normal_lpdf(z_rb);
  target += normal_lpdf(alpha | -2.8, 1.5);
  target += normal_lpdf(delta0 | 2, 1.5) - normal_lccdf(0 | 2, 1.5);   // truncated at 0
  target += normal_lpdf(sigma_0 | 0, 1) + log(2);
  target += std_normal_lpdf(z_r0);
  target += normal_lpdf(sigma_eps0 | 0, 1) + log(2);
  target += std_normal_lpdf(z_eps0);
  target += normal_lpdf(sigma_x | 0, 1) + log(2);
  target += std_normal_lpdf(z_rx);
  target += normal_lpdf(sigma_epsx | 0, 1) + log(2);
  target += std_normal_lpdf(z_epsx);
  target += normal_lpdf(sigma_xi | 0, 1) + log(2);
  target += std_normal_lpdf(z_xi);
  if (psi0_free && psi_free) {
    target += normal_lpdf(psi0_p[1] | 0, 1.5) + log(2);
  }
  if (psi_free) {
    target += normal_lpdf(psi1_p[1] | 0, 1.5) + log(2);
  }
  if (concave) {
    target += normal_lpdf(omega[1] | 0, 1) + log(2);   // = gamma ~ lognormal(0, 1) truncated to gamma <= 1
  }
  target += normal_lpdf(kappa | 0, 1.5) + log(2);
  for (t in 1:2) {
    target += normal_lpdf(theta_p[t] | 0, theta_scale[t]) + log(2);
  }
  target += lognormal_lpdf(tau | log(2), 1);
  // rho_h: logit-normal, as the mean of the bioassay rho model (with the Jacobian of the logit)
  target += normal_lpdf(logit(rho_h) | logit(0.15), 1) - log(rho_h) - log1m(rho_h);
  // lambda_p: uniform(0, 1), density 1
  // nearby bioassays
  if (NN > 0) {
    vector[NG] c_g = W_g * (sigma_c * z_c);
    vector[NN] eta = mu_bar + m[pyr_n] + beta_year * year_n + c_g[grp_n] + sigma_loc[1] * z_loc[loc_n];
    if (loc_slope) {
      eta += sigma_slope[1] * z_slope[loc_n] .* dt_n;
    }
    {
      // q and 1 - q kept off 0 and 1, as bb_lpmf; a + b = phi
      vector[NN] a = (1e-12 + (1 - 2e-12) * inv_logit(eta)) .* phi_n;
      vector[NN] b = (1e-12 + (1 - 2e-12) * inv_logit(-eta)) .* phi_n;
      target += bb_const + sum(lgamma(X_v + a) - lgamma(a) + lgamma(D_v + b) - lgamma(b));
    }
    target += normal_lpdf(sigma_loc[1] | 0, 2) + log(2);
    if (loc_slope) {
      target += normal_lpdf(sigma_slope[1] | 0, 1) + log(2);
    }
  }
  target += std_normal_lpdf(z_loc);
  target += std_normal_lpdf(z_slope);
}
generated quantities {
  real ll_pyr = 0;
  real ll_pbo = 0;
  real ll_dual = 0;
  for (a in 1:A) {
    if (type_a[a] >= 1) {
      real ll = arm_ll(has24[a], has72[a], n_a[a], x24[a], x72[a], L24[a], L72[a], rho_h);
      if (type_a[a] == 1) ll_pyr += ll; else if (type_a[a] == 2) ll_pbo += ll; else ll_dual += ll;
    }
  }
}
