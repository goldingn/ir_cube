// joint_v5_nearby (2 Dec 2026): joint_v5.stan unchanged, plus bioassays from the region around each hut site, as
// joint_v4_nearby.stan (IR cube bioassay set, located hut sites only). A nearby bioassay o, at IR cube grid cell
// (location) l, in year y_o, with pyrethroid i, is attached to a set G(o) of hut populations (common.R:
// nearby_records()); its logit survival is the population latent for pyrethroid i at year y_o plus a location
// deviation (and, with loc_slope = 1, a location slope):
//   logit q_o = mu_bar + m_i + beta (y_o - 2015)/10 + mean_{p in G(o)} c_p + d_l [+ g_l (y_o - ybar_G(o))/10],
//   d_l ~ N(0, sigma_loc^2), g_l ~ N(0, sigma_slope^2); survivors beta-binomial with rho fixed per insecticide.
// Nearby bioassays do not carry the hut site's bioassay effect r_b, and are never tempered. With NN = 0 the model is
// joint_v5.stan. Below: the joint_v5 header.
// joint_v5: per-chemical hazard model of experimental hut trial mortality against site bioassays (2 Dec 2026;
// notation as doc/supp_hut_trial_model.md on branch epi-impact).
// Survival p = exp(-Lambda0) S: background Lambda0 (x (1 + delta0) at 72 h) and the insecticide pulse
// H = E Lambda^t(k, A), which kills F = 1 - exp(-H) by 72 h, the share H / (H + kappa) of these by 24 h.
// Chemical hazards, against bioassay mortality k at net age A (years):
//   pyrethroid   lambda_pyr(k, A) = (eta0 + eta1 k) 2^(-A / T_pyr)
//   PBO          lambda_PBO(k, A) = phi eta1 (1 - k) 2^(-A / T_PBO)
//   chlorfenapyr lambda_chl(A)    = eta_chl 2^(-A / T_chl)
// Net hazards: Lambda^P = lambda_pyr; Lambda^B = ell_B lambda_pyr + lambda_PBO; Lambda^D = ell_D lambda_pyr +
// lambda_chl. Exposure E: site, trial and, for dual-AI arms only, arm effects.
// Bioassays: beta-binomial, rho fixed per insecticide; logit q = u + r_b; u = mu_bar + m_i + beta (y - 2015)/10 + c_p,
// one latent per (population, pyrethroid): trials sharing a bioassay test form one population. Hut counts
// beta-binomial with one free rho_h; an arm with both timepoints enters as its 24 h survivors and, of those, its 72 h
// survivors.
// Options (data): ell_dual_free = 0 fixes ell_D = 1. phi_region = 1 gives East African sites (east_s) their own
// PBO share phi_E, phi then being the West and Central African share (target-site resistance more common in the west). pyr_form sets how the pyrethroid hazard depends on k (sensitivity
// tests): 0 linear (above); 1 mixture: a share k of the mosquitoes is susceptible, with pyrethroid hazard
// (eta0 + eta1) 2^(-A / T_pyr), the rest resistant, with eta0 2^(-A / T_pyr) and PBO hazard phi eta1 2^(-A / T_PBO);
// each type's survival from its own net hazard, and the arm's survival their mixture; 2 equal resistance: k enters as
// the bioassay hazard -log(1 - k) in place of k (PBO hazard as in 0); 3 probit tolerance: tolerances normally
// distributed, so that an unused net's pyrethroid alone kills Phi(a + b Phi^-1(k)) of the mosquitoes, hazard
// -log(1 - Phi(a + b Phi^-1(k))) 2^(-A / T_pyr) (eta0 unused, prior only; PBO hazard as in 0). temper_pyr, temper_pbo, temper_dual raise the
// arms' likelihoods to a power (stepping-stone marginal likelihoods); every density in full.
functions {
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
  real net_hazard(int t, real pyr, real pbo, real chl, real ell_B, real ell_D) {
    if (t == 1) return pyr;
    if (t == 2) return ell_B * pyr + pbo;
    return ell_D * pyr + chl;
  }
  // survival to 24 h of a pulse H that kills 1 - exp(-H) by 72 h, the share H / (H + kappa) of these by 24 h
  real s24(real H, real kappa) {
    return 1 - H / (H + kappa) * -expm1(-H);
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
  int<lower = 0, upper = 1> ell_dual_free;
  int<lower = 0, upper = 1> phi_region;
  array[S] int<lower = 0, upper = 1> east_s; // East African site
  int<lower = 0, upper = 3> pyr_form;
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
  real<lower = 0> eta0;                     // pyrethroid hazard of an unused net against a fully resistant population
  real<lower = 0> eta1;                     // gain in pyrethroid hazard from k = 0 to k = 1
  real<lower = 0> eta_chl;                  // chlorfenapyr hazard of an unused net
  real<lower = 0, upper = 1> phi;           // share of the pyrethroid hazard lost to resistance that PBO restores
  real<lower = 0> ell_B;                    // pyrethroid level of PBO nets relative to pyrethroid-only nets
  array[ell_dual_free] real<lower = 0> ell_D_p;
  array[phi_region] real<lower = 0, upper = 1> phi_E;   // PBO share at East African sites
  array[pyr_form == 3] real a_probit;       // probit form: probit of the unused net's pyrethroid kill at k = 50%
  array[pyr_form == 3] real<lower = 0> b_probit;   // probit form: slope against probit(k)
  vector<lower = 0>[3] T_half;              // half-lives, years: pyrethroid, PBO, chlorfenapyr
  real<lower = 0> kappa;                    // pulse at which half the insecticide deaths occur by 24 h
  real<lower = 0, upper = 1> rho_h;
  // nearby bioassays
  array[NN > 0] real<lower = 0> sigma_loc;
  vector[NLOC] z_loc;
  array[(NN > 0) * loc_slope] real<lower = 0> sigma_slope;
  vector[NLOC * loc_slope] z_slope;
}
transformed parameters {
  real ell_D = ell_dual_free ? ell_D_p[1] : 1;
  vector[L] u_lat;                          // latent logit bioassay survival
  vector[L] k;
  vector[A] L24;
  vector[A] L72;
  for (l in 1:L) {
    u_lat[l] = mu_bar + m[pyr_l[l]] + beta_year * year_p[pop_l[l]] + sigma_c * z_c[pop_l[l]];
    k[l] = 1 - inv_logit(u_lat[l]);
  }
  for (a in 1:A) {
    int j = trial_a[a];
    real bg = exp(alpha + sigma_0 * z_r0[site_t[j]] + sigma_eps0 * z_eps0[j]);   // to 24 h
    L24[a] = bg;
    L72[a] = (1 + delta0) * bg;
    if (type_a[a] > 0) {
      int t = type_a[a];
      real ka = k[lat_a[a]];
      real d_pyr = exp2(-age_a[a] / T_half[1]);
      real d_pbo = exp2(-age_a[a] / T_half[2]);
      real chl = eta_chl * exp2(-age_a[a] / T_half[3]);
      real phi_a = (phi_region && east_s[site_t[j]]) ? phi_E[1] : phi;
      real log_E = sigma_x * z_rx[site_t[j]] + sigma_epsx * z_epsx[j];
      if (t == 3) {
        log_E += sigma_xi * z_xi[xi_a[a]];
      }
      if (pyr_form == 1) {
        // susceptible (share ka) and resistant mosquitoes, each with its own pulse
        real HS = exp(log_E) * net_hazard(t, (eta0 + eta1) * d_pyr, 0, chl, ell_B, ell_D);
        real HR = exp(log_E) * net_hazard(t, eta0 * d_pyr, phi_a * eta1 * d_pbo, chl, ell_B, ell_D);
        L24[a] -= log(ka * s24(HS, kappa) + (1 - ka) * s24(HR, kappa));
        L72[a] -= log_sum_exp(log(ka) - HS, log1m(ka) - HR);
      } else {
        real pyr;
        if (pyr_form == 0) {
          pyr = (eta0 + eta1 * ka) * d_pyr;
        } else if (pyr_form == 2) {
          pyr = (eta0 + eta1 * log1p_exp(-u_lat[lat_a[a]])) * d_pyr;   // bioassay hazard -log(1 - k)
        } else {
          pyr = -std_normal_lcdf(-(a_probit[1] + b_probit[1] * inv_Phi(ka))) * d_pyr;
        }
        real H = exp(log_E) * net_hazard(t, pyr, phi_a * eta1 * (1 - ka) * d_pbo, chl, ell_B, ell_D);
        L24[a] -= log(s24(H, kappa));
        L72[a] += H;
      }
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
  target += normal_lpdf(sigma_b | 0, 2) + log(2);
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
  target += normal_lpdf(eta0 | 0, 1.5) + log(2);
  target += normal_lpdf(eta1 | 0, 1.5) + log(2);
  target += normal_lpdf(eta_chl | 0, 1.5) + log(2);
  target += lognormal_lpdf(ell_B | 0, 0.5);
  if (ell_dual_free) {
    target += lognormal_lpdf(ell_D_p[1] | 0, 0.5);
  }
  if (pyr_form == 3) {
    target += normal_lpdf(a_probit[1] | 0, 1.5);
    target += lognormal_lpdf(b_probit[1] | 0, 0.5);
  }
  target += lognormal_lpdf(T_half | log(2), 1);
  target += normal_lpdf(kappa | 0, 1.5) + log(2);
  // rho_h: logit-normal, as the mean of the bioassay rho model (with the Jacobian of the logit)
  target += normal_lpdf(logit(rho_h) | logit(0.15), 1) - log(rho_h) - log1m(rho_h);
  // phi, phi_E: uniform(0, 1), density 1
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
