// nearby_smooth (stage 1, #75, 3 Dec 2026): nearby_v2.stan with the linear site deviation a_s + b_s t replaced by a
// smooth site deviation f_s(y), a Gaussian process in year per site. u = logit survival, k = 1 - inv_logit(u).
//   site trajectory     u_{s,i}(y) = mu_{r(s)} + m_i + beta_{r(s)} (y - 2015)/10 + f_s(y)
//   own bioassay o      logit q_o = u_{s(p),i}(y(p)) + c_p
//   nearby bioassay o   logit q_o = mean_{s in G(o)} u_{s,i}(y(o)) + d_l
// f_s ~ GP(0, alpha_f^2 exp(-(y - y')^2 / (2 ell^2))), independent across sites, shared alpha_f and ell; evaluated
// only at each site's distinct years (own populations of all folds, and its nearby bioassays), non-centred:
// f_s = alpha_f L_s z_s, L_s = cholesky(correlation + 1e-6 I). f_s = 0 for the Ethiopian site (free_s = 0).
// G(o): nearest located site; tied sites (Muheza, Zeneti) with weights 1/2 each (two grid indices per record;
// a single site repeats its index). c_p ~ N(0, sigma_c^2), d_l ~ N(0, sigma_d^2), non-centred.
functions {
  real bb_kernel(vector X, vector D, vector eta, vector phi) {
    vector[rows(eta)] a = inv_logit(eta) .* phi;
    vector[rows(eta)] b = inv_logit(-eta) .* phi;
    return sum(lgamma(X + a) - lgamma(a) + lgamma(D + b) - lgamma(b));
  }
}
data {
  int R;
  int S;
  array[S] int<lower = 1, upper = R> r_s;
  array[S] int<lower = 0, upper = 1> free_s;
  int I;
  int G;                                    // grid points (site, distinct year), contiguous by site
  array[S] int<lower = 0> n_s;              // grid points per site
  array[S] int<lower = 1> start_s;          // first grid point of each site
  array[G] real yr_g;                       // year of each grid point
  int P;
  array[P] int<lower = 1, upper = S> site_p;
  array[P] int<lower = 1, upper = G> grid_p;
  vector[P] t_p;
  int NB;
  array[NB] int<lower = 1, upper = P> pop_b;
  array[NB] int<lower = 1, upper = I> pyr_b;
  array[NB] int N_b;
  array[NB] int X_b;
  vector<lower = 0, upper = 1>[NB] rho_b;
  int<lower = 0> NN;
  int<lower = 0> NLOC;
  array[NN] int<lower = 1, upper = R> reg_n;   // region of the record's site(s) (tied sites share a region)
  array[NN] int<lower = 1, upper = G> g1_n;    // grid points of the record's site(s) at its year
  array[NN] int<lower = 1, upper = G> g2_n;
  array[NN] int<lower = 1, upper = NLOC> loc_n;
  array[NN] int<lower = 1, upper = I> pyr_n;
  vector[NN] t_n;
  array[NN] int N_n;
  array[NN] int X_n;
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
  real jitter = 1e-6;
}
parameters {
  vector[R] mu;
  vector[R] beta;
  vector[I - 1] m_free;
  real<lower = 0> alpha_f;
  real<lower = 0> ell;
  real<lower = 0> sigma_c;
  real<lower = 0> sigma_d;
  vector[G] z_f;
  vector[P] z_c;
  vector[NLOC] z_d;
}
transformed parameters {
  vector[I] m = append_row(0, m_free);
  vector[G] f = rep_vector(0, G);
  for (s in 1:S) {
    if (free_s[s] == 1 && n_s[s] > 0) {
      int a = start_s[s];
      int e = start_s[s] + n_s[s] - 1;
      matrix[n_s[s], n_s[s]] L = cholesky_decompose(add_diag(gp_exp_quad_cov(yr_g[a:e], 1.0, ell), jitter));
      f[a:e] = alpha_f * (L * z_f[a:e]);
    }
  }
  vector[P] c = sigma_c * z_c;
}
model {
  mu ~ normal(0, 2);
  beta ~ normal(0, 2);
  m_free ~ normal(0, 1);
  alpha_f ~ normal(0, 1);
  ell ~ lognormal(log(5), 0.5);
  sigma_c ~ normal(0, 1);
  sigma_d ~ normal(0, 1);
  z_f ~ std_normal();
  z_c ~ std_normal();
  z_d ~ std_normal();
  {
    vector[NB] eta_b = mu[r_s[site_p[pop_b]]] + beta[r_s[site_p[pop_b]]] .* t_p[pop_b] + m[pyr_b]
                       + f[grid_p[pop_b]] + c[pop_b];
    target += bb_kernel(Xb, Db, eta_b, phi_b);
  }
  if (NN > 0) {
    vector[NN] eta_n = mu[reg_n] + beta[reg_n] .* t_n + m[pyr_n] + 0.5 * (f[g1_n] + f[g2_n]) + sigma_d * z_d[loc_n];
    target += bb_kernel(Xn, Dn, eta_n, phi_n);
  }
  target += bb_const;
}
