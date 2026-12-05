// nearby_v2e (stage 2 e-test, #75, 2 Dec 2026): stage 1's nearby_v2.stan plus a (population, pyrethroid)
// deviation e_{p,i} ~ N(0, sigma_e^2), sigma_e ~ N+(0, 1), on the pairs with own bioassays in the fit. Otherwise as
// stage 1: pyrethroid bioassay model for the hut sites, own and nearby bioassays only
// (no hut data). u = logit survival, k = 1 - inv_logit(u).
//   site trajectory     u_{s,i}(y) = mu_{r(s)} + m_i + (beta_{r(s)} + b_s) (y - 2015)/10 + a_s
//   own bioassay o      logit q_o = u_{s(p),i}(y(p)) + c_p + e_{p,i}
//   nearby bioassay o   logit q_o = mean_{s in G(o)} u_{s,i}(y(o)) + d_l
// G(o) is the nearest located site (all tied sites with equal weights: Muheza and Zeneti share a station).
// a_s ~ N(0, sigma_a^2), b_s ~ N(0, sigma_g^2), c_p ~ N(0, sigma_c^2), d_l ~ N(0, sigma_d^2), non-centred;
// a_s = b_s = 0 for the Ethiopian site (free_s = 0). m_1 (deltamethrin) = 0, N(0, 1) on the rest.
// Survivors beta-binomial with rho fixed per insecticide, in lgamma form with the q-free terms precomputed
// (same density as beta_binomial_lpmf with a = q phi, b = (1 - q) phi, phi = (1 - rho) / rho).
functions {
  // beta-binomial log density without the q-free constant; eta = logit q
  real bb_kernel(vector X, vector D, vector eta, vector phi) {
    vector[rows(eta)] a = inv_logit(eta) .* phi;
    vector[rows(eta)] b = inv_logit(-eta) .* phi;  // (1 - q) phi without cancellation near q = 1
    return sum(lgamma(X + a) - lgamma(a) + lgamma(D + b) - lgamma(b));
  }
}
data {
  int R;                                    // regions
  int S;                                    // located hut sites
  array[S] int<lower = 1, upper = R> r_s;
  array[S] int<lower = 0, upper = 1> free_s; // 0: a_s = b_s = 0 (Ethiopia)
  int I;                                    // pyrethroids (1 = deltamethrin, reference)
  int P;                                    // populations with own bioassays
  array[P] int<lower = 1, upper = S> site_p;
  vector[P] t_p;                            // (year - 2015) / 10
  int NB;                                   // own bioassays in this fit
  array[NB] int<lower = 1, upper = P> pop_b;
  array[NB] int<lower = 1, upper = I> pyr_b;
  array[NB] int N_b;
  array[NB] int X_b;                        // survivors
  vector<lower = 0, upper = 1>[NB] rho_b;
  int<lower = 1> Q;                         // (population, pyrethroid) pairs with own bioassays in the fit
  array[NB] int<lower = 1, upper = Q> pair_b;
  int<lower = 0> NN;                        // nearby bioassays
  int<lower = 0> NLOC;                      // IR cube grid cells
  int<lower = 0> NG;                        // site groups (single sites or tied sites)
  matrix[NG, S] W_g;                        // equal weights over each group's sites
  array[NN] int<lower = 1, upper = NG> grp_n;
  array[NN] int<lower = 1, upper = NLOC> loc_n;
  array[NN] int<lower = 1, upper = I> pyr_n;
  vector[NN] t_n;                           // (year - 2015) / 10
  array[NN] int N_n;
  array[NN] int X_n;                        // survivors
  vector<lower = 0, upper = 1>[NN] rho_n;
}
transformed data {
  vector[NB] phi_b = (1 - rho_b) ./ rho_b;
  vector[NB] Xb = to_vector(X_b);
  vector[NB] Db = to_vector(N_b) - Xb;
  vector[NN] phi_n = (1 - rho_n) ./ rho_n;
  vector[NN] Xn = to_vector(X_n);
  vector[NN] Dn = to_vector(N_n) - Xn;
  real bb_const = 0;
  for (o in 1:NB) bb_const += lchoose(N_b[o], X_b[o]) + lgamma(phi_b[o]) - lgamma(N_b[o] + phi_b[o]);
  for (o in 1:NN) bb_const += lchoose(N_n[o], X_n[o]) + lgamma(phi_n[o]) - lgamma(N_n[o] + phi_n[o]);
  vector[S] free_v = to_vector(free_s);
}
parameters {
  vector[R] mu;
  vector[R] beta;
  vector[I - 1] m_free;
  real<lower = 0> sigma_a;
  real<lower = 0> sigma_g;
  real<lower = 0> sigma_c;
  real<lower = 0> sigma_d;
  real<lower = 0> sigma_e;
  vector[S] z_a;
  vector[S] z_b;
  vector[P] z_c;
  vector[NLOC] z_d;
  vector[Q] z_e;
}
transformed parameters {
  vector[I] m = append_row(0, m_free);
  vector[S] a = sigma_a * z_a .* free_v;
  vector[S] b = sigma_g * z_b .* free_v;
  vector[S] lev_s = mu[r_s] + a;            // site level at 2015 (deltamethrin)
  vector[S] slope_s = beta[r_s] + b;        // site trend per decade
  vector[P] c = sigma_c * z_c;
  vector[Q] e = sigma_e * z_e;
}
model {
  mu ~ normal(0, 2);
  beta ~ normal(0, 2);
  m_free ~ normal(0, 1);
  sigma_a ~ normal(0, 1);
  sigma_g ~ normal(0, 0.5);
  sigma_c ~ normal(0, 1);
  sigma_d ~ normal(0, 1);
  sigma_e ~ normal(0, 1);
  z_e ~ std_normal();
  z_a ~ std_normal();
  z_b ~ std_normal();
  z_c ~ std_normal();
  z_d ~ std_normal();
  {
    vector[NB] eta_b = lev_s[site_p[pop_b]] + m[pyr_b] + slope_s[site_p[pop_b]] .* t_p[pop_b] + c[pop_b] + e[pair_b];
    target += bb_kernel(Xb, Db, eta_b, phi_b);
  }
  if (NN > 0) {
    vector[NG] lev_g = W_g * lev_s;
    vector[NG] slope_g = W_g * slope_s;
    vector[NN] eta_n = lev_g[grp_n] + m[pyr_n] + slope_g[grp_n] .* t_n + sigma_d * z_d[loc_n];
    target += bb_kernel(Xn, Dn, eta_n, phi_n);
  }
  target += bb_const;
}
