// nearby_smooth (stage 1, #75, 3 Dec 2026): nearby_v2.stan with the linear site trajectory replaced by a MONOTONE
// smooth one: logit survival non-decreasing in year at every site (resistance only rises). k = 1 - inv_logit(u).
//   site trajectory     u_{s,i}(y) = m_i + lev_s + sum_j (B_j(y) - B_j(2015)) theta_{s,j}
//   own bioassay o      logit q_o = u_{s(p),i}(y(p)) + c_p
//   nearby bioassay o   logit q_o = mean_{s in G(o)} u_{s,i}(y(o)) + d_l
// B_j: cubic B-splines on year (K functions, Greville abscissae xi_j). theta_{s,1} = 0 (level carried by lev_s, the
// site level at 2015), theta_{s,j} = theta_{s,j-1} + delta_{s,j}, delta_{s,j} = rate_{s,j} (xi_j - xi_{j-1}) / 10 >= 0,
//   log rate_{s,j} = lambda_{r(s)} + sigma_w w_{r(s),j} + sigma_e e_{s,j}      (rate in logit per decade)
//   lev_s = mu_{r(s)} + sigma_a z_s
// With sigma_w = sigma_e = 0 the trajectory is exactly linear with slope exp(lambda_r) per decade (B-splines with
// coefficients linear in the Greville abscissae reproduce a line). Ethiopian site (free_s = 0): z_s = e_s = 0, it
// follows its region's curve (as nearby_v2's a_s = b_s = 0). G(o): tied sites (Muheza, Zeneti) weights 1/2.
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
  int K;                                    // B-spline functions
  vector[K - 1] dxi;                        // Greville spacing xi_j - xi_{j-1}, years
  int Y;                                    // distinct years
  matrix[Y, K] Bc;                          // B(y) - B(2015)
  int P;
  array[P] int<lower = 1, upper = S> site_p;
  array[P] int<lower = 1, upper = Y> yi_p;
  int NB;
  array[NB] int<lower = 1, upper = P> pop_b;
  array[NB] int<lower = 1, upper = I> pyr_b;
  array[NB] int N_b;
  array[NB] int X_b;
  vector<lower = 0, upper = 1>[NB] rho_b;
  int<lower = 0> NN;
  int<lower = 0> NLOC;
  array[NN] int<lower = 1, upper = S> s1_n;  // site(s) of the record (s1 = s2 unless tied)
  array[NN] int<lower = 1, upper = S> s2_n;
  array[NN] int<lower = 1, upper = Y> yi_n;
  array[NN] int<lower = 1, upper = NLOC> loc_n;
  array[NN] int<lower = 1, upper = I> pyr_n;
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
  vector[S] free_v = to_vector(free_s);
  row_vector[K - 1] dxi10 = (dxi / 10)';
}
parameters {
  vector[R] mu;
  vector[R] lambda;
  vector[I - 1] m_free;
  real<lower = 0> sigma_a;
  real<lower = 0> sigma_w;
  real<lower = 0> sigma_e;
  real<lower = 0> sigma_c;
  real<lower = 0> sigma_d;
  vector[S] z_a;
  matrix[R, K - 1] w;
  matrix[S, K - 1] e;
  vector[P] z_c;
  vector[NLOC] z_d;
}
transformed parameters {
  vector[I] m = append_row(0, m_free);
  vector[S] lev = mu[r_s] + sigma_a * z_a .* free_v;
  matrix[S, Y] U;                           // site trajectory (deltamethrin) at each distinct year
  {
    matrix[R, K - 1] lrate_r = rep_matrix(lambda, K - 1) + sigma_w * w;
    matrix[S, K] theta = rep_matrix(0, S, K);
    for (s in 1:S) {
      row_vector[K - 1] delta = exp(lrate_r[r_s[s]] + free_s[s] * sigma_e * e[s]) .* dxi10;
      theta[s, 2:K] = cumulative_sum(delta);
    }
    U = rep_matrix(lev, Y) + theta * Bc';
  }
  vector[P] c = sigma_c * z_c;
}
model {
  mu ~ normal(0, 2);
  lambda ~ normal(0, 1.5);
  m_free ~ normal(0, 1);
  sigma_a ~ normal(0, 1);
  sigma_w ~ normal(0, 1);
  sigma_e ~ normal(0, 1);
  sigma_c ~ normal(0, 1);
  sigma_d ~ normal(0, 1);
  z_a ~ std_normal();
  to_vector(w) ~ std_normal();
  to_vector(e) ~ std_normal();
  z_c ~ std_normal();
  z_d ~ std_normal();
  {
    vector[NB] eta_b;
    for (o in 1:NB) eta_b[o] = U[site_p[pop_b[o]], yi_p[pop_b[o]]];
    eta_b += m[pyr_b] + c[pop_b];
    target += bb_kernel(Xb, Db, eta_b, phi_b);
  }
  if (NN > 0) {
    vector[NN] eta_n;
    for (o in 1:NN) eta_n[o] = 0.5 * (U[s1_n[o], yi_n[o]] + U[s2_n[o], yi_n[o]]);
    eta_n += m[pyr_n] + sigma_d * z_d[loc_n];
    target += bb_kernel(Xn, Dn, eta_n, phi_n);
  }
  target += bb_const;
}
generated quantities {
  vector[P] u_p;                            // trajectory at each own population (site, year), deltamethrin
  for (p in 1:P) u_p[p] = U[site_p[p], yi_p[p]];
}
