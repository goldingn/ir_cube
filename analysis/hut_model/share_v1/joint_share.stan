// joint_share (share_v1, #75, 2 Dec 2026): joint_nb.stan (nearby_v2 stage 2) with the 24 h / 72 h split as options:
//   kappa_trial 1 (share_form 0): log kappa_j = log kappa + sigma_k z_j, one per trial (S0t).
//   share_form 0: share H / (H + kappa) of insecticide kills dead by 24 h (joint_nb); 1: one share pi (all net types);
//     2: a share per net type pi_t (pyrethroid-only, PBO, dual-AI); 3: as 2 plus a shift gamma on logit pi for
//     field-aged or washed nets (age > 0). Priors logit pi ~ N(1.5, 1), gamma ~ N(0, 1).
//   d0_trial 1: the background holding factor per trial, log delta0_t ~ N(log delta0, sigma_d0^2), sigma_d0 ~ N+(0, 1).
//   d0_split 1: the treated arms' background has its own holding factor delta0_T (same prior as delta0, which then
//     applies to the untreated arms only). d0_prior 0: delta0 ~ N+(2, 1.5) (joint_v5); 1: N+(0, 2) (both delta0s).
//   temper_untr: power on the untreated arms' likelihood (stepping stones over all hut arms); ll_untr in output.
// Below: the joint_nb header.
// joint_nb (nearby_v2 stage 2, #75, 2 Dec 2026): joint_v5.stan with its bioassay latent replaced by nearby_v2's site
// trajectories and nearby IR cube bioassays; the hut part is unchanged. Bioassay part (u = logit survival, k = 1 - inv_logit(u)):
//   site trajectory     u_{s,i}(y) = mu_{r(s)} + m_i + (beta_{r(s)} + b_s) (y - 2015)/10 + a_s   (5 regions r)
//   population latent   u_{p,i} = u_{s(p),i}(y(p)) + c_p (+ e_{p,i} on pairs with own bioassays, if use_e)
//   own bioassay o      logit q_o = u_{p,i}            (no site bioassay effect r_s)
//   nearby bioassay o   logit q_o = mean_{s in G(o)} u_{s,i}(y(o)) + d_l   (l = IR cube grid cell)
// Sites with r_s = 0 (the Churcher compilation trials: no location) take the mean of the regional mu and beta, own
// a_s, b_s = 0; free_s = 0 (Ethiopia): a_s = b_s = 0. m = 0 for deltamethrin (ref_i).
// Below: the joint_v5 header, whose bioassay line no longer applies.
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
// the bioassay hazard -log(1 - k) in place of k (PBO hazard as in 0); 3 log hazard linear in Phi^-1(k): hazard
// exp(a + b Phi^-1(k)) 2^(-A / T_pyr), a power law in the ratio of the net's dose to the population's typical
// tolerance, with log-normal tolerances (eta0 unused, prior only; PBO hazard as in 0). temper_pyr, temper_pbo, temper_dual raise the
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
  // survival to 24 h of a pulse H that kills 1 - exp(-H) by 72 h, the share `share` of these by 24 h
  real s24(real H, real share) {
    return 1 - share * -expm1(-H);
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
  // nearby_v2 bioassay structure
  int R;                                    // bioassay regions
  array[S] int<lower = 0, upper = R> r_s;   // 0: mean of the regions (unlocated Churcher trials)
  array[S] int<lower = 0, upper = 1> free_a; // 0: a_s = 0 (Ethiopia)
  array[S] int<lower = 0, upper = 1> free_b; // 0: b_s = 0 (Ethiopia; Churcher trials)
  int<lower = 1, upper = I> ref_i;          // reference pyrethroid (deltamethrin), m = 0
  int<lower = 0, upper = 1> use_e;          // (population, pyrethroid) deviation e on pairs with own bioassays
  array[L] int<lower = 0> e_l;              // index of the pair's e (0: none)
  int<lower = 0> NE;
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
  int<lower = 0, upper = 1> ell_dual_free;
  int<lower = 0, upper = 1> phi_region;
  array[S] int<lower = 0, upper = 1> east_s; // East African site
  int<lower = 0, upper = 3> pyr_form;
  real<lower = 0, upper = 1> temper_pyr;
  real<lower = 0, upper = 1> temper_pbo;
  real<lower = 0, upper = 1> temper_dual;
  real<lower = 0, upper = 1> temper_untr;
  int<lower = 0, upper = 3> share_form;
  int<lower = 0, upper = 1> d0_trial;
  int<lower = 0, upper = 1> d0_split;
  int<lower = 0, upper = 1> d0_prior;
  int<lower = 0, upper = 1> kappa_trial;
}
transformed data {
  vector[NN] phi_n = (1 - rho_n) ./ rho_n;
  vector[NN] Xn = to_vector(X_n);
  vector[NN] Dn = to_vector(N_n) - Xn;
  vector[S] fa = to_vector(free_a);
  vector[S] fb = to_vector(free_b);
  int n_pi = share_form == 0 ? 0 : (share_form == 1 ? 1 : 3);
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
  array[use_e] real<lower = 0> sigma_e;
  vector[NE] z_e;
  real<lower = 0> sigma_c;
  vector[P] z_c;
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
  array[pyr_form == 3] real a_probit;       // log-hazard form: log pyrethroid hazard of an unused net at k = 50%
  array[pyr_form == 3] real<lower = 0> b_probit;   // log-hazard form: slope against Phi^-1(k)
  vector<lower = 0>[3] T_half;              // half-lives, years: pyrethroid, PBO, chlorfenapyr
  array[share_form == 0] real<lower = 0> kappa;   // pulse at which half the insecticide deaths occur by 24 h
  vector[n_pi] logit_pi;                    // logit share of insecticide kills dead by 24 h (one, or by net type)
  array[share_form == 3] real gamma_aged;   // shift on logit share for field-aged or washed nets
  array[d0_trial] real<lower = 0> sigma_d0; // between-trial SD of log delta0
  vector[d0_trial ? T : 0] z_d0;
  array[d0_split] real<lower = 0> delta0_T;
  array[kappa_trial] real<lower = 0> sigma_k;   // between-trial SD of log kappa (kappa_trial)
  vector[kappa_trial ? T : 0] z_k; // background holding factor of treated arms (d0_split)
  real<lower = 0, upper = 1> rho_h;
}
transformed parameters {
  real ell_D = ell_dual_free ? ell_D_p[1] : 1;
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
  vector[A] L24;
  vector[A] L72;
  vector[A] H_a = rep_vector(0, A);         // insecticide dose by 72 h (pyr_form != 1)
  for (l in 1:L) {
    int p = pop_l[l];
    u_lat[l] = lev_s[site_p[p]] + m[pyr_l[l]] + slope_s[site_p[p]] * year_p[p] + sigma_c * z_c[p];
    if (use_e && e_l[l] > 0) u_lat[l] += sigma_e[1] * z_e[e_l[l]];
    k[l] = 1 - inv_logit(u_lat[l]);
  }
  for (a in 1:A) {
    int j = trial_a[a];
    real bg = exp(alpha + sigma_0 * z_r0[site_t[j]] + sigma_eps0 * z_eps0[j]);   // to 24 h
    L24[a] = bg;
    real d0_a = (d0_split && type_a[a] > 0) ? delta0_T[1] : delta0;
    L72[a] = (1 + (d0_trial ? d0_a * exp(sigma_d0[1] * z_d0[j]) : d0_a)) * bg;
    if (type_a[a] > 0) {
      int t = type_a[a];
      real ka = k[lat_a[a]];
      real d_pyr = exp2(-age_a[a] / T_half[1]);
      real d_pbo = exp2(-age_a[a] / T_half[2]);
      real chl = eta_chl * exp2(-age_a[a] / T_half[3]);
      real phi_a = (phi_region && east_s[site_t[j]]) ? phi_E[1] : phi;
      real log_E = sigma_x * z_rx[site_t[j]] + sigma_epsx * z_epsx[j];
      real kap = share_form == 0 ? kappa[1] * (kappa_trial ? exp(sigma_k[1] * z_k[j]) : 1) : 0;
      real lp_share = 0;                    // logit share (share_form > 0)
      if (share_form > 0) {
        lp_share = logit_pi[share_form == 1 ? 1 : t];
        if (share_form == 3 && age_a[a] > 0) lp_share += gamma_aged[1];
      }
      if (t == 3) {
        log_E += sigma_xi * z_xi[xi_a[a]];
      }
      if (pyr_form == 1) {
        // susceptible (share ka) and resistant mosquitoes, each with its own pulse
        real HS = exp(log_E) * net_hazard(t, (eta0 + eta1) * d_pyr, 0, chl, ell_B, ell_D);
        real HR = exp(log_E) * net_hazard(t, eta0 * d_pyr, phi_a * eta1 * d_pbo, chl, ell_B, ell_D);
        L24[a] -= log(ka * s24(HS, share_form == 0 ? HS / (HS + kap) : inv_logit(lp_share))
                      + (1 - ka) * s24(HR, share_form == 0 ? HR / (HR + kap) : inv_logit(lp_share)));
        L72[a] -= log_sum_exp(log(ka) - HS, log1m(ka) - HR);
      } else {
        real pyr;
        if (pyr_form == 0) {
          pyr = (eta0 + eta1 * ka) * d_pyr;
        } else if (pyr_form == 2) {
          pyr = (eta0 + eta1 * log1p_exp(-u_lat[lat_a[a]])) * d_pyr;   // bioassay hazard -log(1 - k)
        } else {
          pyr = exp(a_probit[1] + b_probit[1] * inv_Phi(ka)) * d_pyr;
        }
        real H = exp(log_E) * net_hazard(t, pyr, phi_a * eta1 * (1 - ka) * d_pbo, chl, ell_B, ell_D);
        L24[a] -= log(s24(H, share_form == 0 ? H / (H + kap) : inv_logit(lp_share)));
        L72[a] += H;
        H_a[a] = H;
      }
    }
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
    real ll = arm_ll(has24[a], has72[a], n_a[a], x24[a], x72[a], L24[a], L72[a], rho_h);
    target += (type_a[a] == 1 ? temper_pyr : (type_a[a] == 2 ? temper_pbo : (type_a[a] == 3 ? temper_dual : temper_untr))) * ll;
  }
  // priors (normalised; half-normals carry log 2)
  target += normal_lpdf(mu | 0, 2);
  target += normal_lpdf(beta | 0, 2);
  target += normal_lpdf(m_free | 0, 1);
  target += normal_lpdf(sigma_a | 0, 1) + log(2);
  target += normal_lpdf(sigma_g | 0, 1) + log(2);
  target += normal_lpdf(sigma_d | 0, 1) + log(2);
  target += std_normal_lpdf(z_a);           // z_a, z_b of masked sites keep their prior, unused
  target += std_normal_lpdf(z_b);
  target += std_normal_lpdf(z_d);
  if (use_e) target += normal_lpdf(sigma_e[1] | 0, 1) + log(2);
  target += std_normal_lpdf(z_e);
  target += normal_lpdf(sigma_c | 0, 1) + log(2);
  target += std_normal_lpdf(z_c);
  target += normal_lpdf(alpha | -2.8, 1.5);
  if (d0_prior == 0) {
    target += normal_lpdf(delta0 | 2, 1.5) - normal_lccdf(0 | 2, 1.5);   // truncated at 0
    if (d0_split) target += normal_lpdf(delta0_T[1] | 2, 1.5) - normal_lccdf(0 | 2, 1.5);
  } else {
    target += normal_lpdf(delta0 | 0, 2) + log(2);
    if (d0_split) target += normal_lpdf(delta0_T[1] | 0, 2) + log(2);
  }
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
  if (share_form == 0) target += normal_lpdf(kappa[1] | 0, 1.5) + log(2);
  target += normal_lpdf(logit_pi | 1.5, 1);
  if (share_form == 3) target += normal_lpdf(gamma_aged[1] | 0, 1);
  if (d0_trial) target += normal_lpdf(sigma_d0[1] | 0, 1) + log(2);
  target += std_normal_lpdf(z_d0);
  if (kappa_trial) target += normal_lpdf(sigma_k[1] | 0, 1) + log(2);
  target += std_normal_lpdf(z_k);
  // rho_h: logit-normal, as the mean of the bioassay rho model (with the Jacobian of the logit)
  target += normal_lpdf(logit(rho_h) | logit(0.15), 1) - log(rho_h) - log1m(rho_h);
  // phi, phi_E: uniform(0, 1), density 1
}
generated quantities {
  real ll_pyr = 0;
  real ll_pbo = 0;
  real ll_dual = 0;
  real ll_untr = 0;
  for (a in 1:A) {
    real ll = arm_ll(has24[a], has72[a], n_a[a], x24[a], x72[a], L24[a], L72[a], rho_h);
    if (type_a[a] == 0) ll_untr += ll; else if (type_a[a] == 1) ll_pyr += ll; else if (type_a[a] == 2) ll_pbo += ll; else ll_dual += ll;
  }
}
