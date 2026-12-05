// joint_cond (share_v1, #75, 2 Dec 2026): joint_share.stan with the 24 h / 72 h split replaced by a conditional share
// (no background/insecticide split, no delta0). Arm a in trial j, net type t (0 untreated, 1 pyrethroid-only, 2 PBO,
// 3 dual-AI): 72 h mortality m72 = 1 - exp(-(Lambda0 + H)), Lambda0 the background hazard by 72 h (night + holding,
// exp(alpha + site + trial effects)), H the insecticide pulse of the night (0 untreated); 24 h mortality m24 = f m72 with
//   logit f = beta_f[t] + gamma_f * 1[aged or washed, treated] (+ sigma_f z_f[j] if trial_f).
// gamma_by_type 0: one gamma (F1); 1: gamma per treated type (F2). trial_f 1: trial effect on logit f shared by every arm
// of the trial, untreated included (F3). Likelihood: both counts: d72 ~ BB(n, m72; rho_h), d24 | d72 ~ BB(d72, f; rho_f);
// 24 h only: d24 ~ BB(n, f m72; rho_h) (marg24 = 0) or, with marg24 = 1 (4 Dec 2026), the marginal of the both-counts
// model over the unobserved d72, P(d24) = sum_k BB(k | n, m72; rho_h) BB(d24 | k, f; rho_f), summed over a grid of k from
// d24 to n with spacing max(1, floor(0.05 min(k - d24 + 1, n - k))) and trapezoid weights (k_g, lw_g; error below 0.001
// log-likelihood per arm at the f3a_splP posterior); 72 h only: d72 ~ BB(n, m72; rho_h). dm = 1 (4 Dec 2026):
// Dirichlet-multinomial counts (died by 24 h, died 24-72 h, alive at 72 h) ~ DirMult(n; phi_h [f m72, (1 - f) m72, 1 - m72]),
// phi_h = (1 - rho_h) / rho_h, whose margins are the same beta-binomials with rho_f replaced by 1 / (1 + phi_h m72); rho_f
// is then unused. Priors beta_f ~ N(1.5, 1), gamma_f ~ N(0, 1),
// sigma_f ~ N+(0, 1), rho_f logit-normal as rho_h; alpha keeps its N(-2.8, 1.5) prior (now the 72 h background).
// age_lin 1: the aged term is gamma times net age in years (linear) instead of the aged-or-washed indicator.
// pyr_form 1 (mixture) is not supported here. pyr_form 4 (power form): pyrethroid hazard (eta0 + eta1 k^gamma_k) 2^(-A/T_pyr),
// PBO hazard phi eta1 (1 - k^gamma_k) 2^(-A/T_PBO), gamma_k ~ lognormal(0, 1); gamma_k = 1 is the linear form 0.
// pyr_form 5 (monotone penalised spline): log lambda_pyr(k) = s(k) = sum_j B_j(k) c_j, cubic B-splines on [0, 1] with
// NBS basis functions (clamped knots, uniform interior knots: data knots_s); c_1 ~ N(c1_mean, 1.5), c_j = c_{j-1} + d_j,
// d_j = tau_s dz_j, dz_j ~ N+(0, 1) (non-decreasing in k; d_j ~ N+(0, tau_s), shrinking towards a flat curve),
// tau_s ~ N+(0, 1). PBO hazard phi (lambda_pyr(1) - lambda_pyr(k)) 2^(-A/T_PBO). eta0, eta1 unused (prior only).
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
// prod_net = 1 (4 Dec 2026, with product_eff): exp(nu_p) multiplies the whole net hazard H of product p's arms (all
// components, chlorfenapyr included) instead of the pyrethroid and PBO-restored hazards: the product's overall
// effectiveness relative to its net type.
// Options (data): product_eff = 1 multiplies the pyrethroid and PBO-restored hazards of arms of product p (prod_a,
// products/product_key.csv) by exp(nu_p), nu_p = sigma_nu z_nu[p], z_nu ~ N(0, 1), sigma_nu ~ N+(0, 0.5) (3 Dec 2026);
// net-type means stay with ell_B, ell_D. pyr_eff = 1 (4 Dec 2026) also multiplies them, for arms whose net carries
// pyrethroid i (pyr_a: 1 alpha-cypermethrin, the reference, 2 deltamethrin, 3 permethrin), by exp(beta_py[i]), beta_py[1] = 0,
// beta_py[2], beta_py[3] ~ N(0, 1). era_eff = 1 (4 Dec 2026): trials before the split year (era_t = 1) have the mean of
// their exposure effect shifted by mu_x (log scale) and of their 24 h share by mu_f (logit), mu_x, mu_f ~ N(0, 1);
// predictions for new trials use era 0. ell_dual_free = 0 fixes ell_D = 1. phi_region = 1 gives East African sites (east_s) their own
// PBO share phi_E, phi then being the West and Central African share (target-site resistance more common in the west). pyr_form sets how the pyrethroid hazard depends on k (sensitivity
// tests): 0 linear (above); 1 mixture: a share k of the mosquitoes is susceptible, with pyrethroid hazard
// (eta0 + eta1) 2^(-A / T_pyr), the rest resistant, with eta0 2^(-A / T_pyr) and PBO hazard phi eta1 2^(-A / T_PBO);
// each type's survival from its own net hazard, and the arm's survival their mixture; 2 equal resistance: k enters as
// the bioassay hazard -log(1 - k) in place of k (PBO hazard as in 0); 3 log hazard linear in Phi^-1(k): hazard
// exp(a + b Phi^-1(k)) 2^(-A / T_pyr), a power law in the ratio of the net's dose to the population's typical
// tolerance, with log-normal tolerances (eta0 unused, prior only; PBO hazard as in 0). temper_pyr, temper_pbo, temper_dual raise the
// arms' likelihoods to a power (stepping-stone marginal likelihoods); every density in full.
functions {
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
  real net_hazard(int t, real pyr, real pbo, real chl, real ell_B, real ell_D) {
    if (t == 1) return pyr;
    if (t == 2) return ell_B * pyr + pbo;
    return ell_D * pyr + chl;
  }
  // log-likelihood of one hut arm from its 72 h cumulative hazard L72 and 24 h share f (survivor counts x24, x72);
  // dm = 1: Dirichlet-multinomial counts, the share's overdispersion 1 / (1 + phi_h m72), phi_h = (1 - rho_h) / rho_h
  real arm_ll(int has24, int has72, int n, int x24, int x72, real L72, real f, real rho_h, real rho_f, int dm) {
    real ll = 0;
    real m72 = -expm1(-L72);
    real rho_c = dm ? 1 / (1 + (1 - rho_h) / rho_h * m72) : rho_f;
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
  // 24 h-only arm with marg24: the both-counts model summed over the unobserved 72 h deaths k on the grid k_g (log
  // trapezoid weights lw_g); d24 deaths by 24 h, n mosquitoes
  real arm_ll24(int n, int d24, real L72, real f, real rho_h, real rho_f, array[] int k_g, vector lw_g) {
    int G = size(k_g);
    vector[G] t;
    for (g in 1:G) {
      t[g] = bb_lpmf(n - k_g[g] | n, exp(-L72), rho_h) + lw_g[g];
      if (k_g[g] > 0) t[g] += bb_lpmf(d24 | k_g[g], f, rho_f);
    }
    return log_sum_exp(t);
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
  int<lower = 0, upper = 1> product_eff;    // 1: product random effect on the pyrethroid hazard
  int<lower = 0, upper = 1> prod_net;       // 1 (with product_eff): the product effect multiplies the whole net hazard
  int<lower = 0> NP;                         // products
  array[A] int<lower = 0, upper = NP> prod_a;  // arm's product (0: untreated)
  int<lower = 0, upper = 1> pyr_eff;        // 1: pyrethroid fixed effect on the pyrethroid hazard
  int<lower = 0, upper = 1> era_eff;        // 1: early-era shift of the trial exposure and share effects
  array[T] int<lower = 0, upper = 1> era_t;  // 1: trial before the split year
  array[A] int<lower = 0, upper = 3> pyr_a;  // net's pyrethroid: 1 alpha-cypermethrin (reference), 2 deltamethrin, 3 permethrin (0: untreated)
  int<lower = 0, upper = 1> marg24;          // 1: 24 h-only arms by the marginal of the both-counts model
  int<lower = 0, upper = 1> dm;              // 1: Dirichlet-multinomial counts (rho_f unused, keeps its prior)
  int<lower = 0> NKG;                        // grid points over all 24 h-only arms
  array[NKG] int k_g;                        // grid of unobserved 72 h deaths
  vector[NKG] lw_g;                          // log trapezoid weights
  array[A] int<lower = 1> g_start;           // arm's first grid point
  array[A] int<lower = 0> g_len;             // arm's grid points (0: not 24 h-only)
  int<lower = 0, upper = 1> phi_region;
  array[S] int<lower = 0, upper = 1> east_s; // East African site
  int<lower = 0, upper = 5> pyr_form;
  real<lower = 0, upper = 1> temper_pyr;
  real<lower = 0, upper = 1> temper_pbo;
  real<lower = 0, upper = 1> temper_dual;
  real<lower = 0, upper = 1> temper_untr;
  int<lower = 0, upper = 1> gamma_by_type;
  int<lower = 0, upper = 1> trial_f;
  int<lower = 0, upper = 1> age_lin;
  int<lower = 1> NBS;                        // spline basis functions (pyr_form 5)
  vector[NBS + 4] knots_s;                   // clamped knot vector on [0, 1]
  real c1_mean;                              // prior mean of c_1 (log pyrethroid hazard at k = 0)
}
transformed data {
  vector[NN] phi_n = (1 - rho_n) ./ rho_n;
  vector[NN] Xn = to_vector(X_n);
  vector[NN] Dn = to_vector(N_n) - Xn;
  vector[S] fa = to_vector(free_a);
  vector[S] fb = to_vector(free_b);
  // sampler: sites with a single trial, whose site and trial effects enter only as their sum
  array[S] int nt_s = rep_array(0, S);
  array[S] int j1_s = rep_array(0, S);
  for (j in 1:T) { nt_s[site_t[j]] += 1; j1_s[site_t[j]] = j; }
  int m_anc = min(4, NBS);                  // sampler: spline coefficient sampled directly (best identified in f3a_splPDEN)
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
  real alpha;                               // log background cumulative hazard to 72 h (night + holding)
  vector[S] z_r0_raw;
  vector[T] z_eps0_raw;
  vector[S] z_rx_raw;
  vector[T] z_epsx_raw;
  real<lower = 0> V_0;                      // sampler: sigma_0^2 + sigma_eps0^2
  real<lower = 0, upper = 1> s_0;           // sampler: sigma_0^2 / V_0
  real<lower = 0> V_x;                      // sampler: sigma_x^2 + sigma_epsx^2
  real<lower = 0, upper = 1> s_x;           // sampler: sigma_x^2 / V_x
  real<lower = 0> sigma_xi;                 // dual-AI arms
  vector[K] z_xi;
  real<lower = 0> eta0;                     // pyrethroid hazard of an unused net against a fully resistant population
  real<lower = 0> eta1;                     // gain in pyrethroid hazard from k = 0 to k = 1
  real<lower = 0> eta_chl;                  // chlorfenapyr hazard of an unused net
  real<lower = 0, upper = 1> phi;           // share of the pyrethroid hazard lost to resistance that PBO restores
  real<lower = 0> ell_B;                    // pyrethroid level of PBO nets relative to pyrethroid-only nets
  array[ell_dual_free] real<lower = 0> ell_D_p;
  array[product_eff] real<lower = 0> sigma_nu;   // SD of the products' log pyrethroid-hazard multipliers
  vector[product_eff ? NP : 0] z_nu;
  vector[pyr_eff ? 2 : 0] beta_py;          // log multipliers of deltamethrin and permethrin nets against alpha-cypermethrin
  array[era_eff] real mu_x;                 // early-era shift of the trial exposure effect (log)
  array[era_eff] real mu_f;                 // early-era shift of the trial share effect (logit)
  array[phi_region] real<lower = 0, upper = 1> phi_E;   // PBO share at East African sites
  array[pyr_form == 3] real a_probit;       // log-hazard form: log pyrethroid hazard of an unused net at k = 50%
  array[pyr_form == 3] real<lower = 0> b_probit;
  array[pyr_form == 5] real c_anc_s;         // sampler: spline coefficient m_anc, c1_s + tau_s sum(dz_s[1:(m_anc - 1)])
  vector<lower = 0>[pyr_form == 5 ? NBS - 1 : 0] dz_s;   // spline: standardised increments
  array[pyr_form == 5] real<lower = 0> tau_s;   // spline: scale of the increments (smoothness)
  array[pyr_form == 4] real<lower = 0> gamma_k;  // power form: exponent on k   // log-hazard form: slope against Phi^-1(k)
  vector<lower = 0>[3] T_half;              // half-lives, years: pyrethroid, PBO, chlorfenapyr
  vector[4] beta_f;                         // logit share of 72 h deaths dead by 24 h: untreated, pyr-only, PBO, dual-AI
  vector[gamma_by_type ? 3 : 1] gamma_f;    // shift on logit share for aged or washed treated nets
  array[trial_f] real<lower = 0> sigma_f;   // between-trial SD of logit share
  vector[trial_f ? T : 0] z_f;
  real<lower = 0, upper = 1> rho_f;         // overdispersion of d24 | d72
  real<lower = 0, upper = 1> rho_h;
}
transformed parameters {
  // sampler: two N+(0, 1) SDs as total variance V ~ Gamma(1, 1/2) and share s ~ Beta(1/2, 1/2) (sigma^2 ~ chi^2_1,
  // gamma-Dirichlet identity: the same prior)
  real sigma_0 = sqrt(V_0 * s_0);
  real sigma_eps0 = sqrt(V_0 * (1 - s_0));
  real sigma_x = sqrt(V_x * s_x);
  real sigma_epsx = sqrt(V_x * (1 - s_x));
  // sampler: at a single-trial site s with trial j, (z_s, z_j) is the rotation of the raw pair by the angle of
  // (sigma_site, sigma_trial), so the first raw coordinate carries the identified sum, sigma_site z_s + sigma_trial z_j =
  // sqrt(V) raw_s, and the second the unidentified split; a rotation (unit Jacobian, std normal kept): the same model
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
  real ell_D = ell_dual_free ? ell_D_p[1] : 1;
  vector[pyr_form == 5 ? NBS : 0] c_spl;      // spline coefficients, non-decreasing
  // sampler shear (unit Jacobian, the same model): c1_s recovered from the anchor coefficient; its prior stays on c1_s
  array[pyr_form == 5] real c1_s;            // spline: log pyrethroid hazard at k = 0
  if (pyr_form == 5) {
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
  vector[A] L72;
  vector[A] lf;                             // logit share dead by 24 h
  for (l in 1:L) {
    int p = pop_l[l];
    u_lat[l] = lev_s[site_p[p]] + m[pyr_l[l]] + slope_s[site_p[p]] * year_p[p] + sigma_c * z_c[p];
    if (use_e && e_l[l] > 0) u_lat[l] += sigma_e[1] * z_e[e_l[l]];
    k[l] = 1 - inv_logit(u_lat[l]);
  }
  for (a in 1:A) {
    int j = trial_a[a];
    int t = type_a[a];
    L72[a] = exp(alpha + sigma_0 * z_r0[site_t[j]] + sigma_eps0 * z_eps0[j]);   // background to 72 h
    lf[a] = beta_f[t + 1] + (trial_f ? sigma_f[1] * z_f[j] : 0) + (era_eff ? mu_f[1] * era_t[j] : 0);
    if (t > 0) {
      real ka = k[lat_a[a]];
      real d_pyr = exp2(-age_a[a] / T_half[1]);
      real d_pbo = exp2(-age_a[a] / T_half[2]);
      real chl = eta_chl * exp2(-age_a[a] / T_half[3]);
      real phi_a = (phi_region && east_s[site_t[j]]) ? phi_E[1] : phi;
      real log_E = sigma_x * z_rx[site_t[j]] + sigma_epsx * z_epsx[j] + (era_eff ? mu_x[1] * era_t[j] : 0);
      real pyr;
      real kg = pyr_form == 4 ? pow(ka, gamma_k[1]) : ka;   // k, or k^gamma_k in the power form
      if (age_a[a] > 0) lf[a] += gamma_f[gamma_by_type ? t : 1] * (age_lin ? age_a[a] : 1);
      if (t == 3) log_E += sigma_xi * z_xi[xi_a[a]];
      if (pyr_form == 0) {
        pyr = (eta0 + eta1 * ka) * d_pyr;
      } else if (pyr_form == 2) {
        pyr = (eta0 + eta1 * log1p_exp(-u_lat[lat_a[a]])) * d_pyr;   // bioassay hazard -log(1 - k)
      } else if (pyr_form == 4) {
        pyr = (eta0 + eta1 * kg) * d_pyr;
      } else if (pyr_form == 5) {
        pyr = exp(dot_product(bspline3(ka, knots_s, NBS), c_spl)) * d_pyr;
      } else {
        pyr = exp(a_probit[1] + b_probit[1] * inv_Phi(ka)) * d_pyr;
      }
      real pbo = pyr_form == 5 ? phi_a * (exp(c_spl[NBS]) - pyr / d_pyr) * d_pbo : phi_a * eta1 * (1 - kg) * d_pbo;
      if (product_eff && !prod_net) {         // product p: pyrethroid and PBO-restored hazards times exp(nu_p)
        real f_nu = exp(sigma_nu[1] * z_nu[prod_a[a]]);
        pyr *= f_nu;
        pbo *= f_nu;
      }
      if (pyr_eff && pyr_a[a] > 1) {          // pyrethroid i: pyrethroid and PBO-restored hazards times exp(beta_py)
        real f_py = exp(beta_py[pyr_a[a] - 1]);
        pyr *= f_py;
        pbo *= f_py;
      }
      real f_net = product_eff && prod_net ? exp(sigma_nu[1] * z_nu[prod_a[a]]) : 1;   // product p: whole net hazard
      L72[a] += exp(log_E) * f_net * net_hazard(t, pyr, pbo, chl, ell_B, ell_D);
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
    real ll;
    if (marg24 && has24[a] && !has72[a]) {
      ll = arm_ll24(n_a[a], n_a[a] - x24[a], L72[a], inv_logit(lf[a]), rho_h, rho_f, segment(k_g, g_start[a], g_len[a]),
                    segment(lw_g, g_start[a], g_len[a]));
    } else {
      ll = arm_ll(has24[a], has72[a], n_a[a], x24[a], x72[a], L72[a], inv_logit(lf[a]), rho_h, rho_f, dm);
    }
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
  target += exponential_lpdf(V_0 | 0.5) + beta_lpdf(s_0 | 0.5, 0.5);
  target += std_normal_lpdf(z_r0);
  target += std_normal_lpdf(z_eps0);
  target += exponential_lpdf(V_x | 0.5) + beta_lpdf(s_x | 0.5, 0.5);
  target += std_normal_lpdf(z_rx);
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
  if (product_eff) {
    target += normal_lpdf(sigma_nu[1] | 0, 0.5) + log(2);
    target += std_normal_lpdf(z_nu);
  }
  if (pyr_eff) target += std_normal_lpdf(beta_py);
  if (era_eff) target += std_normal_lpdf(mu_x[1]) + std_normal_lpdf(mu_f[1]);
  if (pyr_form == 3) {
    target += normal_lpdf(a_probit[1] | 0, 1.5);
    target += lognormal_lpdf(b_probit[1] | 0, 0.5);
  }
  if (pyr_form == 4) target += lognormal_lpdf(gamma_k[1] | 0, 1);
  if (pyr_form == 5) {
    target += normal_lpdf(c1_s[1] | c1_mean, 1.5);
    target += normal_lpdf(dz_s | 0, 1) + (NBS - 1) * log(2);
    target += normal_lpdf(tau_s[1] | 0, 1) + log(2);
  }
  target += lognormal_lpdf(T_half | log(2), 1);
  target += normal_lpdf(beta_f | 1.5, 1);
  target += normal_lpdf(gamma_f | 0, 1);
  if (trial_f) target += normal_lpdf(sigma_f[1] | 0, 1) + log(2);
  target += std_normal_lpdf(z_f);
  // rho_h: logit-normal, as the mean of the bioassay rho model (with the Jacobian of the logit)
  target += normal_lpdf(logit(rho_h) | logit(0.15), 1) - log(rho_h) - log1m(rho_h);
  target += normal_lpdf(logit(rho_f) | logit(0.15), 1) - log(rho_f) - log1m(rho_f);   // rho_f: as rho_h
  // phi, phi_E: uniform(0, 1), density 1
}
generated quantities {
  real ll_pyr = 0;
  real ll_pbo = 0;
  real ll_dual = 0;
  real ll_untr = 0;
  for (a in 1:A) {
    real ll;
    if (marg24 && has24[a] && !has72[a]) {
      ll = arm_ll24(n_a[a], n_a[a] - x24[a], L72[a], inv_logit(lf[a]), rho_h, rho_f, segment(k_g, g_start[a], g_len[a]),
                    segment(lw_g, g_start[a], g_len[a]));
    } else {
      ll = arm_ll(has24[a], has72[a], n_a[a], x24[a], x72[a], L72[a], inv_logit(lf[a]), rho_h, rho_f, dm);
    }
    if (type_a[a] == 0) ll_untr += ll; else if (type_a[a] == 1) ll_pyr += ll; else if (type_a[a] == 2) ll_pbo += ll; else ll_dual += ll;
  }
}
