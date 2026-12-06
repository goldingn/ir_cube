// Joint model of experimental hut trials (mortality, blood feeding, entry) and the bioassays of the local mosquitoes
// (doc/supp_hut_trial_model.md). Arm a of trial j at site s, net type t (0 untreated, 1 pyrethroid-only, 2 PBO,
// 3 dual-AI), net age A years, bioassay mortality k of its population to the net's pyrethroid.
//
// Mortality. 72 h mortality m72 = 1 - exp(-L72), L72 = background exp(alpha + site + trial) + H, H the net hazard
// (0 untreated); 24 h mortality f m72, logit f = beta_f[t] + gamma_f[t] A + mu_f era_j + sigma_f z_f[j]. Counts (dead by
// 24 h, dead 24-72 h, alive at 72 h) Dirichlet-multinomial with concentration (1 - rho_h) / rho_h, evaluated as the
// 72 h beta-binomial times the 24 h | 72 h beta-binomial; arms with one timepoint enter as its margin.
// Net hazard H_a = E_a exp(nu_p) H0_a: exposure E_a = exp(mu_x era_j + site + trial), product effect nu_p on the whole
// net hazard, and the unused-net hazards decaying with net age at half-lives T_half (pyrethroid, PBO, chlorfenapyr):
//   pyrethroid-only  g(1) R(k) 2^(-A / T_pyr)
//   PBO              ell_B g(1) R(k) 2^(-A / T_pyr) + phi_g g(1) (1 - R(k)) 2^(-A / T_PBO)
//   dual-AI          g(1) R(k) 2^(-A / T_pyr) + eta_chl 2^(-A / T_chl)
// g(k) the pyrethroid hazard of an unused net against bioassay mortality k (the k form), R(k) = exp(psi (log g(k) -
// log g(1))) the share left by resistance, log psi = lrc[cell] by outcome (killing, feeding, entry), East Africa and
// An. funestus group dominance, additive (lr_main; psi = 1 for killing of the An. gambiae complex in West and Central
// Africa). phi_g: the PBO share, logit phi_E = logit phi + delta_E at East African sites.
// Feeding. fed ~ BB(n, exp(-(exp(alpha_f[h] + site + trial) + lam_fed X^zeta_fc[1] + lam_fed_c C^zeta_fc[2])),
// rho_fed[h]), h the hut design, X = Hf - Hc the pyrethroid and PBO part of the net hazard with the feeding scaling psi,
// C = Hc its chlorfenapyr part.
// Entry. collected ~ NegBin2(exp(log c - lam_det X^zeta_dc[1] - lam_det_c C^zeta_dc[2]), 1 / isp_det^2), log c = mu_c0 +
// site + trial + block effects + log hut-nights, X = Hd - Hc with the entry scaling psi.
// Feeding and entry drop out of fits whose data have no such counts (NF = ND = 0).
//
// k form (k_form):
//   1 spline: log g(k) = sum_j B_j(k) c_j, cubic B-splines on [0, 1] with clamped knots (knots_s), non-decreasing
//     coefficients c_j = c_{j-1} + tau_s dz_j, dz_j ~ N+(0, 1) (shrinking towards a flat curve), c_1 ~ N(c1_mean, 1.5^2)
//   2 linear: g(k) = eta0 + eta1 k
//   3, 4 Churcher et al. (2024): pyrethroid-only hut mortality P(k) = 1 / (1 + (k / b)^-a), dual-AI D(k) =
//     inv_logit(alpha_1 + alpha_2 P(k)), as hazards H_P = -log(1 - P), H_D = -log(1 - D); a dual-AI net's hazard splits
//     into min(H_P, H_D), decaying at T_pyr, and the rest, at T_chl. Their curves are total hut mortality, so treated
//     arms have no background hazard, and they have no resistance scaling or product effects. 3: a, b, alpha_1,
//     alpha_2 fixed at their medians (chf_v); 4: estimated with their priors. PBO arms, for which the curves have no
//     form, take the pyrethroid-only hazard times ell_B; fits with these forms exclude PBO arms (temper_pbo 0).
//   5 Nash et al. (2021) logistic: as 4, with the pyrethroid-only hut mortality P(k) = inv_logit(nash_beta (k -
//     nash_alpha)) in place of the log-logistic (their eq. 6, written as mortality), estimated with their priors.
//
// Bioassays (u logit survival, k = 1 - inv_logit(u)): site trajectory u_{s,i}(y) = mu_r + m_i + (beta_r + b_s)(y - 2015)
// / 10 + a_s (region r of the site; unlocated sites the mean of the regions; Ethiopia a_s = b_s = 0); population u_{p,i}
// = u_{s,i}(y_p) + c_p; own bioassays logit q = u_{p,i}, beta-binomial with fixed rho; nearby IR cube bioassays logit q =
// mean over the site group of u_{s,i}(y) + d_l (grid cell l).
//
// Sampling: the site and trial SDs of the background and exposure as total variance V ~ Gamma(1, 1/2) and share
// s ~ Beta(1/2, 1/2) (the same prior as two N+(0, 1) SDs); at a site with one trial the raw site and trial effects are
// rotated so that one carries their identified sum; the spline is sampled through c_anc_s, its coefficient m_anc. Both
// leave the model unchanged (unit Jacobians).
// temper_pbo (0 or 1) multiplies the PBO arms' mortality log-likelihood; temper multiplies every hut-trial
// log-likelihood (1 in fits, the power of a stepping-stone rung in marginal-likelihood runs).
functions {
  // x^g for x >= 0, with 0 at x = 0 (pow(0, g) has an undefined derivative in g)
  real powz(real x, real g) {
    return x > 0 ? pow(x, g) : 0;
  }
  // cubic B-spline basis at x (Cox-de Boor) on the clamped knot vector kn (nb + 4 knots); x clamped to [0, 1)
  vector bspline3(real x0, vector kn, int nb) {
    int nk = num_elements(kn);
    real x = fmin(fmax(x0, kn[1]), kn[nk] - 1e-10);
    vector[nk - 1] B;
    for (i in 1:(nk - 1)) B[i] = (x >= kn[i] && x < kn[i + 1]) ? 1 : 0;
    for (p in 1:3) {
      for (i in 1:(nk - 1 - p)) {
        real a = kn[i + p] > kn[i] ? (x - kn[i]) / (kn[i + p] - kn[i]) * B[i] : 0;
        real b = kn[i + p + 1] > kn[i + 1] ? (kn[i + p + 1] - x) / (kn[i + p + 1] - kn[i + 1]) * B[i + 1] : 0;
        B[i] = a + b;
      }
    }
    return B[1:nb];
  }
  // beta-binomial with mean p and intra-class correlation rho. It tends to the binomial as rho -> 0, and below
  // rho = 1e-8 Stan's beta_binomial_lpmf loses all precision (the lbeta terms grow like 1 / rho and cancel), so the
  // binomial limit is used there
  real bb_lpmf(int x, int n, real p, real rho) {
    real q = fmin(fmax(p, 1e-12), 1 - 1e-12);
    if (rho < 1e-8) {
      return binomial_lpmf(x | n, q);
    } else {
      real phi = (1 - rho) / rho;
      return beta_binomial_lpmf(x | n, q * phi, (1 - q) * phi);
    }
  }
  // hazard of a net of type t (1 pyrethroid-only, 2 PBO, 3 dual-AI) from its chemicals' hazards
  real net_hazard(int t, real pyr, real pbo, real chl, real ell_B) {
    if (t == 1) return pyr;
    if (t == 2) return ell_B * pyr + pbo;
    return pyr + chl;
  }
  // log-likelihood of one hut arm's mortality from its 72 h cumulative hazard L72 and 24 h share f (survivor counts
  // x24, x72): Dirichlet-multinomial counts, whose 24 h | 72 h overdispersion is 1 / (1 + phi_h m72), phi_h = (1 -
  // rho_h) / rho_h
  real arm_ll(int has24, int has72, int n, int x24, int x72, real L72, real f, real rho_h) {
    real ll = 0;
    real m72 = -expm1(-L72);
    real rho_c = 1 / (1 + (1 - rho_h) / rho_h * m72);
    if (has24 && has72) {
      ll += bb_lpmf(x72 | n, exp(-L72), rho_h);
      if (n - x72 > 0) ll += bb_lpmf(n - x24 | n - x72, f, rho_c);
    } else if (has24) {
      ll += bb_lpmf(x24 | n, 1 - f * m72, rho_h);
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
  array[T] int<lower = 0, upper = 1> era_t;  // 1: trial before 2015
  array[T] int<lower = 0, upper = 1> fun_t;  // 1: An. funestus group dominant
  array[S] int<lower = 0, upper = 1> east_s; // 1: East African site
  int P;                                    // populations (trials sharing a bioassay test)
  vector[P] year_p;                         // (year - 2015) / 10
  array[P] int<lower = 1, upper = S> site_p;
  // bioassays
  int I;                                    // pyrethroids
  int<lower = 1, upper = I> ref_i;          // reference pyrethroid (deltamethrin), m = 0
  int R;                                    // bioassay regions
  array[S] int<lower = 0, upper = R> r_s;   // 0: mean of the regions (unlocated sites)
  array[S] int<lower = 0, upper = 1> free_a; // 0: a_s = 0 (Ethiopia)
  array[S] int<lower = 0, upper = 1> free_b; // 0: b_s = 0 (Ethiopia; unlocated sites)
  int L;                                    // latent (population, pyrethroid) pairs
  array[L] int<lower = 1, upper = P> pop_l;
  array[L] int<lower = 1, upper = I> pyr_l;
  int NB;                                   // trial bioassays
  array[NB] int<lower = 1, upper = L> lat_b;
  array[NB] int N_b;
  array[NB] int X_b;                        // survivors
  vector<lower = 0, upper = 1>[NB] rho_b;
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
  // hut arms: mortality
  int A;
  array[A] int<lower = 0, upper = 3> type_a;  // 0 untreated, 1 pyrethroid-only, 2 PBO, 3 dual-AI
  array[A] int<lower = 1, upper = T> trial_a;
  array[A] int<lower = 0, upper = L> lat_a; // the arm's population and net pyrethroid (0: untreated)
  vector<lower = 0>[A] age_a;               // years of household use
  array[A] int n_a;
  array[A] int<lower = 0, upper = 1> has24;
  array[A] int<lower = 0, upper = 1> has72;
  array[A] int x24;                         // survivors
  array[A] int x72;
  int<lower = 0> NP;                        // products
  array[A] int<lower = 0, upper = NP> prod_a;  // 0: untreated
  // k form
  int<lower = 1, upper = 5> k_form;         // 1 spline, 2 linear, 3 Churcher et al. fixed, 4 Churcher et al. refitted,
                                            // 5 Nash et al. logistic
  int<lower = 1> NBS;                       // spline basis functions
  vector[NBS + 4] knots_s;                  // clamped knot vector on [0, 1]
  real c1_mean;                             // prior mean of c_1 (log pyrethroid hazard at k = 0)
  vector[4] chf_v;                          // Churcher et al.'s a, b, alpha_1, alpha_2 (k_form 3)
  real<lower = 0, upper = 1> temper_pbo;
  real<lower = 0, upper = 1> temper;
  // feeding and entry
  int<lower = 0> NBK;                       // experiment blocks
  int<lower = 0> NF;                        // arms with blood-fed counts
  array[NF] int<lower = 1, upper = A> a_f;
  array[NF] int<lower = 0> n_f;             // denominator (collected)
  array[NF] int<lower = 0> y_f;             // blood-fed (alive + dead)
  int<lower = 0> NH;                        // hut designs
  array[NF] int<lower = 1, upper = NH> hut_f;
  int<lower = 0> ND;                        // arms with entry counts and hut-nights
  array[ND] int<lower = 1, upper = A> a_d;
  array[ND] int<lower = 1, upper = NBK> blk_d;
  array[ND] int<lower = 0> y_d;             // collected (entered)
  vector[ND] off_d;                         // log hut-nights
}
transformed data {
  int spl = k_form == 1;
  int lin = k_form == 2;
  int chf = k_form >= 3;
  int feed = NF > 0;
  int enter = ND > 0;
  vector[NN] phi_n = (1 - rho_n) ./ rho_n;
  vector[NN] Xn = to_vector(X_n);
  vector[NN] Dn = to_vector(N_n) - Xn;
  vector[S] fa = to_vector(free_a);
  vector[S] fb = to_vector(free_b);
  // sites with a single trial, whose site and trial effects enter only as their sum
  array[S] int nt_s = rep_array(0, S);
  array[S] int j1_s = rep_array(0, S);
  for (j in 1:T) { nt_s[site_t[j]] += 1; j1_s[site_t[j]] = j; }
  int m_anc = min(4, NBS);                  // spline coefficient sampled directly
}
parameters {
  vector[R] mu;
  vector[R] beta;
  vector[I - 1] m_free;
  real<lower = 0> sigma_a;
  real<lower = 0> sigma_g;
  real<lower = 0> sigma_d;
  vector[S] z_a;
  vector[S] z_b;
  vector[NLOC] z_d;
  real<lower = 0> sigma_c;
  vector[P] z_c;
  real alpha;                               // log background cumulative hazard to 72 h (night + holding)
  vector[S] z_r0_raw;
  vector[T] z_eps0_raw;
  vector[S] z_rx_raw;
  vector[T] z_epsx_raw;
  real<lower = 0> V_0;                      // sigma_0^2 + sigma_eps0^2
  real<lower = 0, upper = 1> s_0;           // sigma_0^2 / V_0
  real<lower = 0> V_x;                      // sigma_x^2 + sigma_epsx^2
  real<lower = 0, upper = 1> s_x;           // sigma_x^2 / V_x
  array[lin] real<lower = 0> eta0;          // linear: pyrethroid hazard of an unused net at k = 0
  array[lin] real<lower = 0> eta1;          // linear: gain in pyrethroid hazard from k = 0 to k = 1
  array[!chf] real<lower = 0> eta_chl;      // chlorfenapyr hazard of an unused net
  real<lower = 0, upper = 1> phi;           // share of the pyrethroid hazard lost to resistance that PBO restores
  real<lower = 0> ell_B;                    // pyrethroid level of PBO nets relative to pyrethroid-only nets
  array[k_form == 4] real<lower = 0> chf_a; // Churcher et al.'s parameters, estimated
  array[k_form == 4] real<lower = 0> chf_b;
  array[k_form >= 4] real chf_al1;          // and the dual-AI logistic's, estimated (k_form 4, 5)
  array[k_form >= 4] real chf_al2;
  array[!chf] real<lower = 0> sigma_nu;     // SD of the products' log net-hazard multipliers
  vector[chf ? 0 : NP] z_nu;
  real mu_x;                                // early-era shift of the trial exposure effect (log)
  real mu_f;                                // early-era shift of the trial share effect (logit)
  real delta_E;                             // East African deviation of the logit PBO share
  array[spl] real c_anc_s;                  // spline coefficient m_anc
  vector<lower = 0>[spl ? NBS - 1 : 0] dz_s;   // spline: standardised increments
  array[spl] real<lower = 0> tau_s;         // spline: scale of the increments (smoothness)
  vector<lower = 0>[3] T_half;              // half-lives, years: pyrethroid, PBO, chlorfenapyr
  vector[4] beta_f;                         // logit share of 72 h deaths dead by 24 h: untreated, pyr-only, PBO, dual-AI
  vector[3] gamma_f;                        // change in logit share per year of use, by treated type
  real<lower = 0> sigma_f;                  // between-trial SD of logit share
  vector[T] z_f;
  real<lower = 0, upper = 1> rho_h;
  // feeding
  array[feed] real<lower = 0> lam_fed;      // scaling of the pyrethroid term
  array[feed] real<lower = 0> lam_fed_c;    // scaling of the chlorfenapyr term
  vector[feed ? NH : 0] alpha_f;            // log baseline hazard of failing to feed, by hut design
  array[feed] real<lower = 0> sigma_0f;     // site SD of the log baseline feeding hazard
  array[feed] real<lower = 0> sigma_eps0f;  // trial SD
  vector[feed ? S : 0] z_r0f;
  vector[feed ? T : 0] z_eps0f;
  array[feed ? NH : 0] real<lower = 0, upper = 1> rho_fed;   // by hut design
  vector<lower = 0>[feed ? 2 : 0] zeta_fc;  // powers of the pyrethroid and chlorfenapyr terms
  // entry
  array[enter] real<lower = 0> lam_det;
  array[enter] real<lower = 0> lam_det_c;
  vector<lower = 0>[enter ? 2 : 0] zeta_dc;
  array[enter] real mu_c0;
  array[enter] real<lower = 0> sigma_c0;
  vector[enter ? NBK : 0] z_c0;
  array[enter] real<lower = 0> isp_det;     // 1 / sqrt(phi_det)
  array[enter] real<lower = 0> sigma_cs;    // site SD of log entry rate
  array[enter] real<lower = 0> sigma_ct;    // trial SD
  vector[enter ? S : 0] z_cs;
  vector[enter ? T : 0] z_ct;
  // resistance scaling: b_feed, b_enter, East, An. funestus (log psi, additive)
  vector[chf ? 0 : 4] lr_main;
  // Nash et al.'s pyrethroid-only logistic (k_form 5)
  array[k_form == 5] real<lower = 0> nash_beta;   // slope
  array[k_form == 5] real nash_alpha;             // location: bioassay mortality at which P = 1/2
}
transformed parameters {
  vector[chf ? 0 : 12] lrc;                 // log psi by outcome (kill, feed, enter), East, An. funestus: 1 + 4 (o - 1) + 2 E + F
  if (!chf) for (o in 1:3) for (e in 0:1) for (f in 0:1)
    lrc[1 + 4 * (o - 1) + 2 * e + f] = (o == 2 ? lr_main[1] : (o == 3 ? lr_main[2] : 0)) + lr_main[3] * e + lr_main[4] * f;
  real<lower = 0, upper = 1> phi_E = inv_logit(logit(phi) + delta_E);   // PBO share at East African sites
  real sigma_0 = sqrt(V_0 * s_0);
  real sigma_eps0 = sqrt(V_0 * (1 - s_0));
  real sigma_x = sqrt(V_x * s_x);
  real sigma_epsx = sqrt(V_x * (1 - s_x));
  // at a single-trial site s with trial j, (z_s, z_j) is the rotation of the raw pair by the angle of (sigma_site,
  // sigma_trial), so the first raw coordinate carries the identified sum, sigma_site z_s + sigma_trial z_j = sqrt(V) raw_s
  vector[S] z_r0 = z_r0_raw;
  vector[T] z_eps0 = z_eps0_raw;
  vector[S] z_rx = z_rx_raw;
  vector[T] z_epsx = z_epsx_raw;
  for (s in 1:S) {
    if (nt_s[s] == 1) {
      int j = j1_s[s];
      z_r0[s] = sqrt(s_0) * z_r0_raw[s] + sqrt(1 - s_0) * z_eps0_raw[j];
      z_eps0[j] = sqrt(1 - s_0) * z_r0_raw[s] - sqrt(s_0) * z_eps0_raw[j];
      z_rx[s] = sqrt(s_x) * z_rx_raw[s] + sqrt(1 - s_x) * z_epsx_raw[j];
      z_epsx[j] = sqrt(1 - s_x) * z_rx_raw[s] - sqrt(s_x) * z_epsx_raw[j];
    }
  }
  vector[spl ? NBS : 0] c_spl;              // spline coefficients, non-decreasing
  array[spl] real c1_s;                     // spline: log pyrethroid hazard at k = 0
  if (spl) {
    c1_s[1] = c_anc_s[1] - (m_anc > 1 ? tau_s[1] * sum(dz_s[1:(m_anc - 1)]) : 0);
    c_spl = c1_s[1] + append_row(0, cumulative_sum(tau_s[1] * dz_s));
  }
  vector[L] u_lat;                          // latent logit bioassay survival
  vector[L] k;
  vector[I] m;
  vector[S] lev_s;                          // site level at 2015 (deltamethrin)
  vector[S] slope_s;                        // site trend per decade
  {
    int j = 0;
    for (i in 1:I) {
      if (i == ref_i) m[i] = 0; else { j += 1; m[i] = m_free[j]; }
    }
    for (s in 1:S) {
      lev_s[s] = (r_s[s] > 0 ? mu[r_s[s]] : mean(mu)) + sigma_a * z_a[s] * fa[s];
      slope_s[s] = (r_s[s] > 0 ? beta[r_s[s]] : mean(beta)) + sigma_g * z_b[s] * fb[s];
    }
  }
  vector[A] L72;                            // 72 h cumulative hazard
  vector[A] lf;                             // logit share dead by 24 h
  vector[A] Hn = rep_vector(0, A);          // net hazard (killing): L72 minus background
  vector[A] Hc = rep_vector(0, A);          // its chlorfenapyr part
  vector[A] Hf = rep_vector(0, A);          // net hazard with the feeding resistance scaling
  vector[A] Hd = rep_vector(0, A);          // net hazard with the entry resistance scaling
  for (l in 1:L) {
    int p = pop_l[l];
    u_lat[l] = lev_s[site_p[p]] + m[pyr_l[l]] + slope_s[site_p[p]] * year_p[p] + sigma_c * z_c[p];
    k[l] = 1 - inv_logit(u_lat[l]);
  }
  for (a in 1:A) {
    int j = trial_a[a];
    int t = type_a[a];
    L72[a] = exp(alpha + sigma_0 * z_r0[site_t[j]] + sigma_eps0 * z_eps0[j]);   // background to 72 h
    lf[a] = beta_f[t + 1] + sigma_f * z_f[j] + mu_f * era_t[j];
    if (t > 0) {
      real ka = k[lat_a[a]];
      real d_pyr = exp2(-age_a[a] / T_half[1]);
      real d_pbo = exp2(-age_a[a] / T_half[2]);
      real phi_a = east_s[site_t[j]] ? phi_E : phi;
      real log_E = sigma_x * z_rx[site_t[j]] + sigma_epsx * z_epsx[j] + mu_x * era_t[j];
      real f_net = 1;                       // product effect on the whole net hazard
      real pyr;                             // pyrethroid hazard, and with the feeding and entry scalings
      real pyr_f;
      real pyr_d;
      real pbo = 0;                         // PBO-restored hazard, and with the feeding and entry scalings
      real pbo_f = 0;
      real pbo_d = 0;
      real chl;
      if (age_a[a] > 0) lf[a] += gamma_f[t] * age_a[a];
      if (chf) {
        real Pk;                            // pyrethroid-only hut mortality
        if (k_form == 5) {
          Pk = inv_logit(nash_beta[1] * (ka - nash_alpha[1]));
        } else {
          real ca = k_form == 4 ? chf_a[1] : chf_v[1];
          real cb = k_form == 4 ? chf_b[1] : chf_v[2];
          Pk = inv(1 + pow(ka / cb, -ca));
        }
        real HP = -log1m(Pk);
        real HD = -log1m(inv_logit((k_form >= 4 ? chf_al1[1] : chf_v[3]) + (k_form >= 4 ? chf_al2[1] : chf_v[4]) * Pk));
        L72[a] = 0;                         // total hut mortality: no background on treated arms
        pyr = (t == 3 ? fmin(HP, HD) : HP) * d_pyr;
        pyr_f = pyr;
        pyr_d = pyr;
        chl = (HD - fmin(HP, HD)) * exp2(-age_a[a] / T_half[3]);
      } else {
        int ce = 2 * east_s[site_t[j]] + fun_t[j];   // the arm's region and species cell of lrc
        real lg;                            // log g(k)
        real l1;                            // log g(1)
        real g1;                            // g(1)
        if (spl) {
          lg = dot_product(bspline3(ka, knots_s, NBS), c_spl);
          l1 = c_spl[NBS];
          g1 = exp(c_spl[NBS]);
        } else {
          lg = log(eta0[1] + eta1[1] * ka);
          l1 = log(eta0[1] + eta1[1]);
          g1 = eta0[1] + eta1[1];
        }
        // g(1) R(k) = exp(log g(k) + (psi - 1) (log g(k) - log g(1)))
        pyr = exp(lg + expm1(lrc[1 + ce]) * (lg - l1)) * d_pyr;
        pyr_f = exp(lg + expm1(lrc[5 + ce]) * (lg - l1)) * d_pyr;
        pyr_d = exp(lg + expm1(lrc[9 + ce]) * (lg - l1)) * d_pyr;
        pbo = phi_a * (g1 - pyr / d_pyr) * d_pbo;
        pbo_f = phi_a * (g1 - pyr_f / d_pyr) * d_pbo;
        pbo_d = phi_a * (g1 - pyr_d / d_pyr) * d_pbo;
        chl = eta_chl[1] * exp2(-age_a[a] / T_half[3]);
        f_net = exp(sigma_nu[1] * z_nu[prod_a[a]]);
      }
      Hn[a] = exp(log_E) * f_net * net_hazard(t, pyr, pbo, chl, ell_B);
      L72[a] += Hn[a];
      if (t == 3) Hc[a] = exp(log_E) * f_net * chl;
      Hf[a] = exp(log_E) * f_net * net_hazard(t, pyr_f, pbo_f, chl, ell_B);
      Hd[a] = exp(log_E) * f_net * net_hazard(t, pyr_d, pbo_d, chl, ell_B);
    }
  }
  vector[ND] lc_d;                          // log expected entry with no net effect (rate x hut-nights)
  for (i in 1:ND) {
    int j = trial_a[a_d[i]];
    lc_d[i] = mu_c0[1] + sigma_c0[1] * z_c0[blk_d[i]] + off_d[i] + sigma_cs[1] * z_cs[site_t[j]] + sigma_ct[1] * z_ct[j];
  }
  vector[NF] pf_f;                          // probability of feeding
  for (i in 1:NF) {
    int a = a_f[i];
    real ex = lam_fed[1] * powz(Hf[a] - Hc[a], zeta_fc[1]) + lam_fed_c[1] * powz(Hc[a], zeta_fc[2]);
    pf_f[i] = exp(-(exp(alpha_f[hut_f[i]] + sigma_0f[1] * z_r0f[site_t[trial_a[a]]] + sigma_eps0f[1] * z_eps0f[trial_a[a]]) + ex));
  }
}
model {
  for (o in 1:NB) {
    target += bb_lpmf(X_b[o] | N_b[o], inv_logit(u_lat[lat_b[o]]), rho_b[o]);
  }
  if (NN > 0) {
    // nearby bioassays: beta-binomial kernel (q-free constants dropped), mean q = inv_logit(eta), ICC rho_n
    vector[NG] lev_g = W_g * lev_s;
    vector[NG] slope_g = W_g * slope_s;
    vector[NN] eta_n = lev_g[grp_n] + m[pyr_n] + slope_g[grp_n] .* t_n + sigma_d * z_d[loc_n];
    vector[NN] a_n = inv_logit(eta_n) .* phi_n;
    vector[NN] b_n = inv_logit(-eta_n) .* phi_n;
    target += sum(lgamma(Xn + a_n) - lgamma(a_n) + lgamma(Dn + b_n) - lgamma(b_n));
  }
  for (a in 1:A) {
    real ll = arm_ll(has24[a], has72[a], n_a[a], x24[a], x72[a], L72[a], inv_logit(lf[a]), rho_h);
    target += temper * (type_a[a] == 2 ? temper_pbo : 1) * ll;
  }
  for (i in 1:NF) target += temper * bb_lpmf(y_f[i] | n_f[i], pf_f[i], rho_fed[hut_f[i]]);
  for (i in 1:ND) {
    int a = a_d[i];
    real ex = lam_det[1] * powz(Hd[a] - Hc[a], zeta_dc[1]) + lam_det_c[1] * powz(Hc[a], zeta_dc[2]);
    target += temper * neg_binomial_2_log_lpmf(y_d[i] | lc_d[i] - ex, inv_square(isp_det[1]));
  }
  // priors (normalised; half-normals carry log 2)
  target += normal_lpdf(mu | 0, 2);
  target += normal_lpdf(beta | 0, 2);
  target += normal_lpdf(m_free | 0, 1);
  target += normal_lpdf(sigma_a | 0, 1) + log(2);
  target += normal_lpdf(sigma_g | 0, 2) + log(2);
  target += normal_lpdf(sigma_d | 0, 1) + log(2);
  target += std_normal_lpdf(z_a);           // z_a, z_b of sites with a_s, b_s = 0 keep their prior, unused
  target += std_normal_lpdf(z_b);
  target += std_normal_lpdf(z_d);
  target += normal_lpdf(sigma_c | 0, 1) + log(2);
  target += std_normal_lpdf(z_c);
  target += normal_lpdf(alpha | -2.8, 1.5);
  target += exponential_lpdf(V_0 | 0.5) + beta_lpdf(s_0 | 0.5, 0.5);
  target += std_normal_lpdf(z_r0);
  target += std_normal_lpdf(z_eps0);
  target += exponential_lpdf(V_x | 0.5) + beta_lpdf(s_x | 0.5, 0.5);
  target += std_normal_lpdf(z_rx);
  target += std_normal_lpdf(z_epsx);
  if (lin) {
    target += normal_lpdf(eta0[1] | 0, 1.5) + log(2);
    target += normal_lpdf(eta1[1] | 0, 1.5) + log(2);
  }
  if (!chf) {
    target += normal_lpdf(eta_chl[1] | 0, 1.5) + log(2);
    target += normal_lpdf(lr_main | 0, 0.5);
    target += normal_lpdf(sigma_nu[1] | 0, 0.5) + log(2);
    target += std_normal_lpdf(z_nu);
  }
  target += lognormal_lpdf(ell_B | 0, 0.5);
  target += std_normal_lpdf(mu_x) + std_normal_lpdf(mu_f);
  if (k_form == 4) {                        // Churcher et al.'s own priors (Mosq-Net-Efficacy Stan models), normalised
    target += normal_lpdf(chf_a[1] | 0, 2) + log(2);
    target += cauchy_lpdf(chf_b[1] | 0, 1) + log(2);
  }
  if (k_form == 5) {                        // Nash et al.'s own priors (their eq. 6; Supplementary file 5), normalised
    target += cauchy_lpdf(nash_beta[1] | 0, 1) + log(2);
    target += normal_lpdf(nash_alpha[1] | 0, 2);
  }
  if (k_form >= 4) {                        // the dual-AI logistic: Churcher et al.'s priors, as in 4
    target += normal_lpdf(chf_al1[1] | 0, 10);
    target += normal_lpdf(chf_al2[1] | 0, 10);
  }
  if (spl) {
    target += normal_lpdf(c1_s[1] | c1_mean, 1.5);
    target += normal_lpdf(dz_s | 0, 1) + (NBS - 1) * log(2);
    target += normal_lpdf(tau_s[1] | 0, 1) + log(2);
  }
  target += lognormal_lpdf(T_half | log(3), 1.5);
  target += normal_lpdf(beta_f | 1.5, 1);
  target += normal_lpdf(gamma_f | 0, 1);
  target += normal_lpdf(sigma_f | 0, 1) + log(2);
  target += std_normal_lpdf(z_f);
  // rho_h: logit-normal, as the mean of the bioassay rho model (with the Jacobian of the logit)
  target += normal_lpdf(logit(rho_h) | logit(0.15), 1) - log(rho_h) - log1m(rho_h);
  // phi: uniform(0, 1), density 1
  target += normal_lpdf(delta_E | 0, 0.5);
  if (feed) {
    target += lognormal_lpdf(lam_fed[1] | 0, 1);
    target += lognormal_lpdf(lam_fed_c[1] | 0, 1);
    target += normal_lpdf(alpha_f | log(0.7), 1);
    target += normal_lpdf(sigma_0f[1] | 0, 1) + log(2) + normal_lpdf(sigma_eps0f[1] | 0, 1) + log(2);
    target += std_normal_lpdf(z_r0f) + std_normal_lpdf(z_eps0f);
    for (h in 1:NH) target += normal_lpdf(logit(rho_fed[h]) | logit(0.15), 1) - log(rho_fed[h]) - log1m(rho_fed[h]);
    target += lognormal_lpdf(zeta_fc | 0, 0.5);
  }
  if (enter) {
    target += lognormal_lpdf(lam_det[1] | 0, 1);
    target += lognormal_lpdf(lam_det_c[1] | 0, 1);
    target += lognormal_lpdf(zeta_dc | 0, 0.5);
    target += normal_lpdf(mu_c0[1] | 1.5, 2) + normal_lpdf(sigma_c0[1] | 0, 2) + log(2) + std_normal_lpdf(z_c0);
    target += normal_lpdf(isp_det[1] | 0, 1) + log(2);
    target += normal_lpdf(sigma_cs[1] | 0, 2) + log(2) + normal_lpdf(sigma_ct[1] | 0, 2) + log(2);
    target += std_normal_lpdf(z_cs) + std_normal_lpdf(z_ct);
  }
}
generated quantities {
  // log-likelihoods: mortality summed by net type; feeding and entry pointwise
  real ll_pyr = 0;
  real ll_pbo = 0;
  real ll_dual = 0;
  real ll_untr = 0;
  vector[NF] ll_fed_i;
  vector[ND] ll_det_i;
  for (i in 1:NF) ll_fed_i[i] = bb_lpmf(y_f[i] | n_f[i], pf_f[i], rho_fed[hut_f[i]]);
  for (i in 1:ND) {
    int a = a_d[i];
    real ex = lam_det[1] * powz(Hd[a] - Hc[a], zeta_dc[1]) + lam_det_c[1] * powz(Hc[a], zeta_dc[2]);
    ll_det_i[i] = neg_binomial_2_log_lpmf(y_d[i] | lc_d[i] - ex, inv_square(isp_det[1]));
  }
  for (a in 1:A) {
    real ll = arm_ll(has24[a], has72[a], n_a[a], x24[a], x72[a], L72[a], inv_logit(lf[a]), rho_h);
    if (type_a[a] == 0) ll_untr += ll; else if (type_a[a] == 1) ll_pyr += ll; else if (type_a[a] == 2) ll_pbo += ll; else ll_dual += ll;
  }
}
