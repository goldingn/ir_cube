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
// net_decay 1 (exploratory, Nick 4 Dec 2026 late): one overall net decay, the same for every net type, multiplies the
// whole net hazard of treated arm a (chemical decays, product effect, exposure and era included): H_a 2^(-A_a / T_net),
// A_a the arm's years of household use; T_net ~ LogNormal(log 2, 1), as the chemical half-lives. 0: off (the model as before).
// age_lin 1: the aged term is gamma times net age in years (linear) instead of the aged-or-washed indicator.
// Behavioural outcomes (5 Dec 2026, dual_ai/feeding/NOTES.md; all 0 = the model as before). They share the net hazard
// H_a of the mortality model (L72 minus background: exposure with its site, trial, era and dual-AI arm effects, product
// effect, chemical decays; 0 for untreated arms), each with its own scaling. Block b = arms tested together with a common
// untreated control (an experiment within a trial). beh_split 1: the chlorfenapyr part Hc_a of H_a gets its own scaling
// (exponent lambda (H_a - Hc_a) + lambda_c Hc_a).
//   feed 1:  fed_a ~ BB(n_a, p0_b exp(-lam_fed H_a), rho_fed), logit p0_b ~ N(mu_p0, sigma_p0^2)
//   feed 2 (hazard form, Nick 5 Dec 2026; the structure of the mortality model): fed_a ~ BB(n_a, exp(-F_a), rho_fed),
//            F_a = exp(alpha_f[h(a)] + sigma_0f z_r0f[site] + sigma_eps0f z_eps0f[trial]) + lam_fed H_a, H_a = E_a H0_a as
//            in mortality (exposure on the insecticide term only); a baseline hazard of failing to feed by hut design h
//            (hut_f: 1 West African, 2 East African, 3 Ifakara) with its own site and trial effects (data_v7 site and
//            trial, non-centred), alpha_f ~ N(log 0.7, 1), sigma_0f, sigma_eps0f ~ N+(0, 1); no block effect. With
//            beh_split, lam_fed H_a becomes lam_fed (H_a - Hc_a) + lam_fed_c Hc_a.
//   fed_pow 1 (feed 2; Nick 5 Dec 2026, power link): the insecticide term is lam_fed (H_a - Hc_a)^gam_fed + lam_fed_c Hc_a^gam_fed
//            (H_a^gam_fed without beh_split), one gam_fed ~ LogNormal(0, 0.5). fed_rho_hut 1: rho_fed by hut design
//            (rho_fed[h(a)], each with the same logit-normal prior).
//   fed_pow 2 (feed 2, beh_split 1, reg_res 2, pyr_form 5; Nick 6 Dec 2026, split power): the one power of fed_pow 1 split
//            into one per component it scales. The feeding hazard's pyrethroid term of arm a is lam_fed X_a and its
//            chlorfenapyr term lam_fed_c C_a, with
//              X_a = exp(z1 x_a + z2 mu_x era_j + z3 xi_a + z4 nu_p) P_a N_a^z5 D_a,
//              C_a = exp(z1 x_a + z2 mu_x era_j + z3 xi_a + z4 nu_p) eta_chl d_chl^z8,
//            x_a = sigma_x z_rx[site] + sigma_epsx z_epsx[trial] (site and trial exposure), xi_a the dual-AI arm effect
//            (sigma_xi z_xi), nu_p the product effect (sigma_nu z_nu); P_a = g(1) R_feed(k) (no power: R^z = exp(z psi
//            Delta) is psi_feed's); N_a = 1 (pyrethroid-only, dual-AI ell_D), ell_B + phi_g (1 - R)/R (PBO: the unused PBO
//            net relative to the pyrethroid-only hazard P_a); D_a = d_pyr^z6 (pyrethroid-only, dual-AI), ((ell_B d_pyr +
//            phi_g (1 - R)/R d_PBO) / N_a)^z7 (PBO: its age factor); d_c = 2^(-A/T_c). zeta_s = (z1, ..., z8) each
//            LogNormal(0, 0.5). All z = 1 is fed_pow 0 exactly.
//   fed_pow 3 (feed 2, beh_split 1; Nick 6 Dec 2026): a power on each insecticide's term, lam_fed (H_a - Hc_a)^zf_1 +
//            lam_fed_c Hc_a^zf_2 (pyrethroid part, with resistance and PBO restoration; chlorfenapyr part), zeta_fc =
//            (zf_1, zf_2) each LogNormal(0, 0.5). det_pow 2 (deter, beh_split 1): the same for entering, lam_det
//            (H_a - Hc_a)^zd_1 + lam_det_c Hc_a^zd_2, zeta_dc each LogNormal(0, 0.5). All four = 1 is fed_pow 0, det_pow 0.
//   det_pow 1 (deter; Nick 5 Dec 2026, power link on deterrence, mirroring fed_pow): the entering insecticide term is
//            lam_det (H_a - Hc_a)^zeta_d + lam_det_c Hc_a^zeta_d (H_a^zeta_d without beh_split), one zeta_d ~ LogNormal(0, 0.5)
//            shared by the pyrethroid and chlorfenapyr terms (lam_det, lam_det_c are Nick's theta_d, theta_dc).
// reg_res 1 (pyr_form 5; Nick 5 Dec 2026): regional variation in the effect of resistance only, the regions identical at
//            k = 1: log g_r(k) = log g(1) + rho_r [log g(k) - log g(1)], rho_r = 1 at West and Central African sites and
//            rho_E = exp(log_rhoE) at East African sites (east_s, as phi_E), log_rhoE ~ N(0, 0.5^2). On the spline
//            (g(1) = exp(c_NBS)) g_r is the same spline with coefficients c_NBS + rho_r (c_j - c_NBS): non-decreasing,
//            positive, g_r(1) = g(1). g_r replaces g in every outcome: pyrethroid-only and the dual-AI pyrethroid part
//            g_r(k) 2^(-A/T_pyr); PBO ell_B g_r(k) 2^(-A/T_pyr) + phi_r (g(1) - g_r(k)) 2^(-A/T_PBO).
// reg_res 2 (pyr_form 5 or 0, chf 0; Nick 5 Dec 2026; linear form 6 Dec): the resistance scaling varies by outcome o (killing, feeding, entering)
//            and region r: s(k) = log g(k) - log g(1), R_or(k) = exp(rho_or s(k)), rho_kill,WC = 1, the other five
//            log rho_or ~ N(0, 0.5^2) (log_rho_or: kill East, feed WC, feed East, enter WC, enter East). Each outcome
//            uses its own pyrethroid term g(1) R_or(k): pyrethroid-only g(1) R_or 2^(-A/T_pyr), dual-AI ell_D g(1) R_or
//            2^(-A/T_pyr), PBO g(1) [ell_B R_or 2^(-A/T_pyr) + phi_r (1 - R_or) 2^(-A/T_PBO)]; chlorfenapyr unchanged.
//            Killing uses Hn (as L72), feeding Hf, entering Hd (Hc, the chlorfenapyr part, common).
// reg_res 3 (as reg_res 2, Nick 6 Dec 2026): log rho by outcome o, region r (East: east_s) and dominant species f
//            (An. funestus group: fun_t, by trial; unknown or mixed counted as An. gambiae complex), additive main
//            effects plus their two-way interactions as random effects with a shared SD (ridge):
//            log rho_orf = b_o + g E_r + d F_f + tau (z1 [o feed] E_r + z2 [o enter] E_r + z3 [o feed] F_f + z4 [o enter] F_f + z5 E_r F_f),
//            b_kill = 0 (killing, West and Central, An. gambiae complex: rho = 1), (b_feed, b_enter, g, d) = lr_main
//            ~ N(0, 0.5^2), z_lr ~ N(0, 1), tau_lr ~ N+(0, 0.5^2). lrc holds the 12 cells, index 1 + 4 (o - 1) + 2 E + F.
//            lr_int = 0 drops the interactions (additive cells; z_lr, tau_lr absent).
// Final-model options (Nick, 6 Dec 2026): phi_dev = 1 (with phi_region): logit phi_E = logit phi + delta_E,
//            delta_E ~ N(0, 0.5^2) (a shared PBO share and the East's deviation from it; phi ~ U(0, 1) as before).
//            T_half_mu, T_half_sd: prior median (log) and SDs of log T_half (pyrethroid, PBO, chlorfenapyr; T_half ~
//            lognormal(T_half_mu, T_half_sd)).
//            sg_sd: prior scale of sigma_g (N+(0, sg_sd^2)). Defaults (lr_int 1, phi_dev 0, T_half_sd 1, sg_sd 1, T_half_mu log 2): as before.
// nn 1 (Nick 5 Dec 2026): arms with no net at all (net_a 0; type code 0, so zero insecticide hazard and the untreated
//            24 h share) and a physical-barrier term shared by all nets (net_a 1, untreated included): feeding
//            F_a = exp(alpha_f[h] + site + trial) + bn_fed N_a + insecticide term (alpha_f is the NO-NET baseline),
//            bn_fed ~ N+(0, 2); background L72 = exp(alpha + site + trial) + bn_mort N_a + E H0, bn_mort ~ N(0, 0.2)
//            truncated below at -min over trials with a net arm of exp(alpha + site + trial) (background with a net
//            > 0); entering log mean = log c_a + log w_a - bn_det N_a - insecticide term, bn_det ~ N(0, 1).
// re_t 1 (Nick 5 Dec 2026): every non-centred random effect z (bioassay site level/slope z_a, z_b, populations z_c,
//            extra z_e, grid cells z_d; background and exposure site/trial z_r0, z_eps0, z_rx, z_epsx; dual-AI arms
//            z_xi; products z_nu; 24 h share trials z_f; feeding baseline z_r0f, z_eps0f (z_p0); entry rate z_c0,
//            z_cs, z_ct; exiting z_e0) ~ Student-t(nu, 0, 1) instead of N(0, 1), times the same sigma; one shared
//            nu ~ Gamma(2, 0.1) (Juarez & Steel 2010). The spline increments dz_s keep their half-normal (a smoother).
//   deter 1: entering_a ~ NegBin2(mean c_b w_a exp(-lam_det H_a), phi_det), w_a hut-nights, log c_b ~ N(mu_c0, sigma_c0^2)
//   deter 2 (Nick 5 Dec 2026): log c_a = mu_c0 + sigma_cs z_cs[site] + sigma_ct z_ct[trial] + sigma_c0 z_c0[b] (data_v7 site
//            and trial as mortality, experiment block b nested), non-centred, sigma_cs, sigma_ct ~ N+(0, 2)
//   exitl 1: exited_a ~ BB(n_a, 1 - (1 - e0_b) exp(-lam_exit H_a), rho_exit), logit e0_b ~ N(mu_e0, sigma_e0^2)
// Priors: lam_* ~ LogNormal(0, 1); mu_p0 ~ N(0.5, 1.5), mu_e0 ~ N(0, 1.5), mu_c0 ~ N(1.5, 2); sigma_p0, sigma_e0 ~ N+(0, 1),
// sigma_c0 ~ N+(0, 2); rho_fed, rho_exit logit-normal as rho_h; 1 / sqrt(phi_det) ~ N+(0, 1).
// chf (4 Dec 2026, Nick): Churcher et al.'s (2024) curves exactly, for the k-form evidence. Pyrethroid-only hut mortality
// P(k) = 1 / (1 + (k / b)^-a), dual-AI D(k) = inv_logit(alpha_1 + alpha_2 P(k)); as hazards H_P = -log(1 - P), H_D =
// -log(1 - D); a dual-AI net's hazard splits into min(H_P, H_D), decaying at T_pyr, and the rest, at T_chl. Their
// curves are total hut mortality: treated arms get no background hazard (untreated arms keep it). chf 1: a, b,
// alpha_1, alpha_2 fixed (chf_v, their posterior medians); chf 2: estimated with their priors, a ~ N+(0, 2),
// b ~ half-Cauchy(0, 1), alpha_1, alpha_2 ~ N(0, 10). Use with product_eff 0, ell_dual_free 0, fix_chain 0.
// fix_chain 1 (k-form evidence, 4 Dec 2026): Churcher et al.'s (2024) chain at their medians, fitted as in
// joint_v4/churcher_scenario.R: pyrethroid hazard (psi0 + psi1 k^gamma) 2^(-A/T_pyr), dual-AI net hazard
// b_C lambda_pyr + a_C 2^(-A/T_chl) (ell_D = b_C, eta_chl = a_C); exposure, era, products, half-lives, background
// and share still estimated; eta0, eta1, eta_chl then prior only. Use with drop-PBO evidence runs (PBO term unchanged).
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
  // nn: lower bound of the net's barrier term in the mortality background, -min over trials with a net arm of the
  // trial's background hazard exp(alpha + site + trial) (so the background of every arm with a net stays > 0); the
  // site + trial sum written from the sampler's raw effects as in transformed parameters (single-trial sites: sqrt(V_0) raw)
  real bm_lb(real alpha, real V_0, real s_0, vector r0, vector e0, array[] int site_t, array[] int nt_s,
             array[] int has_net_t) {
    real mn = positive_infinity();
    for (j in 1:size(site_t)) {
      if (has_net_t[j]) {
        int s = site_t[j];
        real u = nt_s[s] == 1 ? sqrt(V_0) * r0[s] : sqrt(V_0 * s_0) * r0[s] + sqrt(V_0 * (1 - s_0)) * e0[j];
        mn = fmin(mn, exp(alpha + u));
      }
    }
    return -mn;
  }
  // prior of a vector of non-centred random effects: N(0, 1), or (re_t 1) Student-t(nu, 0, 1) with the shared nu
  real re_lp(vector z, int t, array[] real nu) {
    return t ? student_t_lpdf(z | nu[1], 0, 1) : std_normal_lpdf(z);
  }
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
  int<lower = 0, upper = 1> fix_chain;      // 1: Churcher et al.'s chain fixed (chain_v: psi0, psi1, gamma, a_C, b_C)
  vector[5] chain_v;
  int<lower = 0, upper = 2> chf;             // Churcher et al.'s curves, exact: 0 off; 1 fixed at chf_v; 2 estimated (their priors)
  vector[4] chf_v;                           // a, b (pyrethroid-only log-logistic), alpha_1, alpha_2 (dual-AI logistic)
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
  int<lower = 0, upper = 1> net_decay;       // 1: whole net hazard times 2^(-A / T_net) (one decay for every net type)
  // behavioural outcomes (header)
  int<lower = 0, upper = 2> feed;           // 1: feeding (p0_b form); 2: feeding (hazard form)
  int<lower = 0, upper = 2> deter;
  int<lower = 0, upper = 1> exitl;
  int<lower = 0, upper = 1> beh_split;
  int<lower = 0> NBK;                        // experiment blocks
  int<lower = 0> NF;                         // arms with blood-fed counts
  array[NF] int<lower = 1, upper = A> a_f;
  array[NF] int<lower = 1, upper = NBK> blk_f;
  array[NF] int<lower = 0> n_f;              // denominator (collected)
  array[NF] int<lower = 0> y_f;              // blood-fed (alive + dead)
  int<lower = 0> NH;                         // feed 2: hut designs
  array[feed == 2 ? NF : 0] int<lower = 1, upper = NH> hut_f;
  int<lower = 0, upper = 3> fed_pow;        // feed 2: power link on the feeding insecticide term (1 one power; 2 split; 3 one per insecticide)
  int<lower = 0, upper = 1> fed_rho_hut;    // feed 2: feeding overdispersion by hut design
  int<lower = 0, upper = 2> det_pow;        // deter: power link on the entering insecticide term (1 one power; 2 one per insecticide)
  int<lower = 0, upper = 3> reg_res;        // pyr_form 5: 1 East African slope of log g(k) on resistance, rho_E; 2 by outcome and region; 3 outcome, region and species
  array[reg_res == 3 ? T : 0] int<lower = 0, upper = 1> fun_t;   // reg_res 3: An. funestus group dominant at trial j
  int<lower = 0, upper = 1> lr_int;         // reg_res 3: 1 two-way interactions (ridge), 0 additive only
  int<lower = 0, upper = 1> phi_dev;        // phi_region: 1 phi_E = inv_logit(logit phi + delta_E)
  real T_half_mu;                           // prior median of log T_half
  vector<lower = 0>[3] T_half_sd;           // prior SDs of log T_half
  real<lower = 0> sg_sd;                    // prior scale of sigma_g
  int<lower = 0, upper = 1> re_t;           // 1: Student-t random effects (all families), one shared nu
  int<lower = 0, upper = 1> nn;             // 1: arms without any net (net_a 0) and a net barrier term in each outcome
  array[nn ? A : 0] int<lower = 0, upper = 1> net_a;   // nn: 1 arm with a net (untreated included), 0 no net   // feed 2: hut design of feeding observation i
  int<lower = 0> ND;                         // arms with entry counts and hut-nights
  array[ND] int<lower = 1, upper = A> a_d;
  array[ND] int<lower = 1, upper = NBK> blk_d;
  array[ND] int<lower = 0> y_d;              // collected (entered)
  vector[ND] off_d;                          // log hut-nights
  int<lower = 0> NX;                         // arms with exiting counts
  array[NX] int<lower = 1, upper = A> a_x;
  array[NX] int<lower = 1, upper = NBK> blk_x;
  array[NX] int<lower = 0> n_x;
  array[NX] int<lower = 0> y_x;              // exited (verandah / exit traps)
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
  array[T] int has_net_t = rep_array(0, T); // nn: trials with an arm with a net
  if (nn) for (a in 1:A) if (net_a[a]) has_net_t[trial_a[a]] = 1;
  int m_anc = min(4, NBS);
  int beh = feed || deter || exitl;        // any behavioural outcome                  // sampler: spline coefficient sampled directly (best identified in f3a_splPDEN)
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
  array[chf == 2] real<lower = 0> chf_a;     // chf 2: Churcher et al.'s parameters, estimated
  array[chf == 2] real<lower = 0> chf_b;
  array[chf == 2] real chf_al1;
  array[chf == 2] real chf_al2;
  array[product_eff] real<lower = 0> sigma_nu;   // SD of the products' log pyrethroid-hazard multipliers
  vector[product_eff ? NP : 0] z_nu;
  vector[pyr_eff ? 2 : 0] beta_py;          // log multipliers of deltamethrin and permethrin nets against alpha-cypermethrin
  array[era_eff] real mu_x;                 // early-era shift of the trial exposure effect (log)
  array[era_eff] real mu_f;                 // early-era shift of the trial share effect (logit)
  array[phi_region && !phi_dev] real<lower = 0, upper = 1> phi_E_p;   // PBO share at East African sites (phi_dev 0)
  array[phi_region && phi_dev] real delta_E;   // phi_dev 1: East deviation of logit PBO share
  array[pyr_form == 3] real a_probit;       // log-hazard form: log pyrethroid hazard of an unused net at k = 50%
  array[pyr_form == 3] real<lower = 0> b_probit;
  array[pyr_form == 5] real c_anc_s;         // sampler: spline coefficient m_anc, c1_s + tau_s sum(dz_s[1:(m_anc - 1)])
  vector<lower = 0>[pyr_form == 5 ? NBS - 1 : 0] dz_s;   // spline: standardised increments
  array[pyr_form == 5] real<lower = 0> tau_s;   // spline: scale of the increments (smoothness)
  array[pyr_form == 4] real<lower = 0> gamma_k;  // power form: exponent on k   // log-hazard form: slope against Phi^-1(k)
  vector<lower = 0>[3] T_half;              // half-lives, years: pyrethroid, PBO, chlorfenapyr
  array[net_decay] real<lower = 0> T_net;   // net_decay: half-life of the whole net hazard, years
  vector[4] beta_f;                         // logit share of 72 h deaths dead by 24 h: untreated, pyr-only, PBO, dual-AI
  vector[gamma_by_type ? 3 : 1] gamma_f;    // shift on logit share for aged or washed treated nets
  array[trial_f] real<lower = 0> sigma_f;   // between-trial SD of logit share
  vector[trial_f ? T : 0] z_f;
  real<lower = 0, upper = 1> rho_f;         // overdispersion of d24 | d72
  real<lower = 0, upper = 1> rho_h;
  // behavioural outcomes (header)
  array[feed > 0] real<lower = 0> lam_fed;
  array[feed > 0 && beh_split] real<lower = 0> lam_fed_c;
  array[feed == 1] real mu_p0;
  array[feed == 1] real<lower = 0> sigma_p0;
  vector[feed == 1 ? NBK : 0] z_p0;
  vector[feed == 2 ? NH : 0] alpha_f;       // feed 2: log baseline hazard of failing to feed, by hut design
  array[feed == 2] real<lower = 0> sigma_0f;     // feed 2: site SD of the log baseline feeding hazard
  array[feed == 2] real<lower = 0> sigma_eps0f;  // feed 2: trial SD
  vector[feed == 2 ? S : 0] z_r0f;
  vector[feed == 2 ? T : 0] z_eps0f;
  array[feed > 0 ? (fed_rho_hut ? NH : 1) : 0] real<lower = 0, upper = 1> rho_fed;
  array[re_t] real<lower = 0> nu_re;        // re_t: degrees of freedom shared by all random-effect families
  // nn: the net's physical barrier (any net, untreated included) in feeding, background mortality and entering
  array[nn && feed == 2] real<lower = 0> bn_fed;
  array[nn] real<lower = bm_lb(alpha, V_0, s_0, z_r0_raw, z_eps0_raw, site_t, nt_s, has_net_t)> bn_mort;
  array[nn && deter] real bn_det;
  array[feed == 2 && fed_pow == 1] real<lower = 0> gam_fed;   // fed_pow: exponent (Nick's gamma_f; gamma_f is the aged-share term) of the feeding insecticide term
  vector<lower = 0>[feed == 2 && fed_pow == 2 ? 8 : 0] zeta_s;   // fed_pow 2: powers of exposure, era, dual-AI arm, product, PBO net, pyrethroid age, PBO-net age, chlorfenapyr age
  vector<lower = 0>[feed == 2 && fed_pow == 3 ? 2 : 0] zeta_fc;   // fed_pow 3: feeding powers, pyrethroid and chlorfenapyr terms
  vector<lower = 0>[deter > 0 && det_pow == 2 ? 2 : 0] zeta_dc;    // det_pow 2: entering powers, pyrethroid and chlorfenapyr terms
  array[deter > 0] real<lower = 0> lam_det;
  array[deter > 0 && beh_split] real<lower = 0> lam_det_c;
  array[deter > 0 && det_pow == 1] real<lower = 0> zeta_d;   // det_pow: exponent of the entering insecticide term
  array[reg_res == 1] real log_rhoE;        // reg_res 1: log of the East African scaling of log g(k) - log g(1)
  vector[reg_res == 2 ? 5 : 0] log_rho_or;  // reg_res 2: log rho for kill East, feed WC, feed East, enter WC, enter East
  vector[reg_res == 3 ? 4 : 0] lr_main;     // reg_res 3: b_feed, b_enter, g (East), d (An. funestus)
  vector[reg_res == 3 && lr_int ? 5 : 0] z_lr;        // reg_res 3: interactions feed x E, enter x E, feed x F, enter x F, E x F (standardised)
  array[reg_res == 3 && lr_int] real<lower = 0> tau_lr;   // reg_res 3: SD of the interactions
  array[deter > 0] real mu_c0;
  array[deter > 0] real<lower = 0> sigma_c0;
  vector[deter ? NBK : 0] z_c0;
  array[deter > 0] real<lower = 0> isp_det;      // 1 / sqrt(phi_det)
  array[deter == 2] real<lower = 0> sigma_cs;   // deter 2: site SD of log entry rate
  array[deter == 2] real<lower = 0> sigma_ct;   // deter 2: trial SD
  vector[deter == 2 ? S : 0] z_cs;
  vector[deter == 2 ? T : 0] z_ct;
  array[exitl] real<lower = 0> lam_exit;
  array[exitl && beh_split] real<lower = 0> lam_exit_c;
  array[exitl] real mu_e0;
  array[exitl] real<lower = 0> sigma_e0;
  vector[exitl ? NBK : 0] z_e0;
  array[exitl] real<lower = 0, upper = 1> rho_exit;
}
transformed parameters {
  vector[reg_res == 3 ? 12 : 0] lrc;        // reg_res 3: log rho by outcome (kill, feed, enter), East, An. funestus
  if (reg_res == 3) for (o in 1:3) for (e in 0:1) for (f in 0:1)
    lrc[1 + 4 * (o - 1) + 2 * e + f] = (o == 2 ? lr_main[1] : (o == 3 ? lr_main[2] : 0)) + lr_main[3] * e + lr_main[4] * f
      + (lr_int ? tau_lr[1] * (z_lr[1] * (o == 2) * e + z_lr[2] * (o == 3) * e + z_lr[3] * (o == 2) * f + z_lr[4] * (o == 3) * f + z_lr[5] * e * f) : 0);
  array[phi_region] real<lower = 0, upper = 1> phi_E;   // PBO share at East African sites
  if (phi_region) phi_E[1] = phi_dev ? inv_logit(logit(phi) + delta_E[1]) : phi_E_p[1];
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
  real ell_D = fix_chain ? chain_v[5] : (ell_dual_free ? ell_D_p[1] : 1);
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
  vector[beh ? A : 0] Hn;                   // behavioural outcomes: the net hazard H_a (L72 minus background)
  vector[beh ? A : 0] Hc;                   // its chlorfenapyr part
  vector[beh && reg_res >= 2 ? A : 0] Hf;   // reg_res 2: the net hazard with the feeding pyrethroid term
  vector[beh && reg_res >= 2 ? A : 0] Hd;   // reg_res 2: the net hazard with the entering pyrethroid term
  if (beh) { Hn = rep_vector(0, A); Hc = rep_vector(0, A); }
  if (beh && reg_res >= 2) { Hf = rep_vector(0, A); Hd = rep_vector(0, A); }
  vector[fed_pow == 2 ? A : 0] Xf;          // fed_pow 2: feeding pyrethroid term X_a (lam_fed X_a)
  vector[fed_pow == 2 ? A : 0] Cf;          // fed_pow 2: feeding chlorfenapyr term C_a (lam_fed_c C_a)
  if (fed_pow == 2) { Xf = rep_vector(0, A); Cf = rep_vector(0, A); }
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
    if (nn) L72[a] += bn_mort[1] * net_a[a];  // nn: background of a hut with a net = no-net background + bn_mort
    lf[a] = beta_f[t + 1] + (trial_f ? sigma_f[1] * z_f[j] : 0) + (era_eff ? mu_f[1] * era_t[j] : 0);
    if (t > 0) {
      real ka = k[lat_a[a]];
      if (chf) L72[a] = 0;                    // chf: Churcher et al.'s curves are total hut mortality, no background
      real d_pyr = exp2(-age_a[a] / T_half[1]);
      real d_pbo = exp2(-age_a[a] / T_half[2]);
      real chl = (fix_chain ? chain_v[4] : eta_chl) * exp2(-age_a[a] / T_half[3]);
      real phi_a = (phi_region && east_s[site_t[j]]) ? phi_E[1] : phi;
      int ea = east_s[site_t[j]];
      int ce = reg_res == 3 ? 2 * ea + fun_t[j] : 0;   // reg_res 3: the arm's region and species cell
      real rho_m1 = (reg_res == 1 && ea) ? expm1(log_rhoE[1]) : (reg_res == 2 && ea) ? expm1(log_rho_or[1]) : reg_res == 3 ? expm1(lrc[1 + ce]) : 0;   // reg_res: rho - 1 for killing (0 West and Central)
      real rho_m1_f = reg_res == 2 ? expm1(log_rho_or[ea ? 3 : 2]) : reg_res == 3 ? expm1(lrc[5 + ce]) : rho_m1;   // reg_res 2, 3: feeding
      real rho_m1_d = reg_res == 2 ? expm1(log_rho_or[ea ? 5 : 4]) : reg_res == 3 ? expm1(lrc[9 + ce]) : rho_m1;   // reg_res 2, 3: entering
      real pyr_f = 0;
      real pyr_d = 0;
      real log_E = sigma_x * z_rx[site_t[j]] + sigma_epsx * z_epsx[j] + (era_eff ? mu_x[1] * era_t[j] : 0);
      real pyr;
      real kg = pyr_form == 4 ? pow(ka, gamma_k[1]) : ka;   // k, or k^gamma_k in the power form
      if (age_a[a] > 0) lf[a] += gamma_f[gamma_by_type ? t : 1] * (age_lin ? age_a[a] : 1);
      if (t == 3 && xi_a[a] > 0) log_E += sigma_xi * z_xi[xi_a[a]];   // K = 0 (no dual-AI arm effects): sigma_xi prior only
      if (fix_chain) {
        pyr = (chain_v[1] + chain_v[2] * pow(ka, chain_v[3])) * d_pyr;
      } else if (pyr_form == 0) {
        if (reg_res >= 2) {                   // reg_res on the linear form: log g_r(k) = log g(1) + rho_r (log g(k) - log g(1)), g(k) = eta0 + eta1 k
          real lg = log(eta0 + eta1 * ka);
          real l1 = log(eta0 + eta1);
          pyr = exp(lg + rho_m1 * (lg - l1)) * d_pyr;
          pyr_f = exp(lg + rho_m1_f * (lg - l1)) * d_pyr;
          pyr_d = exp(lg + rho_m1_d * (lg - l1)) * d_pyr;
        } else {
          pyr = (eta0 + eta1 * ka) * d_pyr;
        }
      } else if (pyr_form == 2) {
        pyr = (eta0 + eta1 * log1p_exp(-u_lat[lat_a[a]])) * d_pyr;   // bioassay hazard -log(1 - k)
      } else if (pyr_form == 4) {
        pyr = (eta0 + eta1 * kg) * d_pyr;
      } else if (pyr_form == 5) {
        real lg = dot_product(bspline3(ka, knots_s, NBS), c_spl);   // log g(k)
        pyr = exp(lg + rho_m1 * (lg - c_spl[NBS])) * d_pyr;   // g_r(k): log g(1) + rho_r (log g(k) - log g(1)); g(k) when rho_r = 1
        if (reg_res >= 2) {
          pyr_f = exp(lg + rho_m1_f * (lg - c_spl[NBS])) * d_pyr;
          pyr_d = exp(lg + rho_m1_d * (lg - c_spl[NBS])) * d_pyr;
        }
      } else {
        pyr = exp(a_probit[1] + b_probit[1] * inv_Phi(ka)) * d_pyr;
      }
      real pbo = pyr_form == 5 ? phi_a * (exp(c_spl[NBS]) - pyr / d_pyr) * d_pbo
               : (pyr_form == 0 && reg_res >= 2) ? phi_a * (eta0 + eta1 - pyr / d_pyr) * d_pbo : phi_a * eta1 * (1 - kg) * d_pbo;
      real g1v = pyr_form == 5 ? exp(c_spl[NBS]) : eta0 + eta1;   // g(1): spline or linear form
      real pbo_f = reg_res >= 2 ? phi_a * (g1v - pyr_f / d_pyr) * d_pbo : 0;
      real pbo_d = reg_res >= 2 ? phi_a * (g1v - pyr_d / d_pyr) * d_pbo : 0;
      if (product_eff && !prod_net) {         // product p: pyrethroid and PBO-restored hazards times exp(nu_p)
        real f_nu = exp(sigma_nu[1] * z_nu[prod_a[a]]);
        pyr *= f_nu;
        pbo *= f_nu;
        pyr_f *= f_nu; pbo_f *= f_nu; pyr_d *= f_nu; pbo_d *= f_nu;
      }
      if (pyr_eff && pyr_a[a] > 1) {          // pyrethroid i: pyrethroid and PBO-restored hazards times exp(beta_py)
        real f_py = exp(beta_py[pyr_a[a] - 1]);
        pyr *= f_py;
        pbo *= f_py;
        pyr_f *= f_py; pbo_f *= f_py; pyr_d *= f_py; pbo_d *= f_py;
      }
      if (chf) {                              // chf: exact curves as hazards; dual-AI split into pyrethroid and the rest
        real ca = chf == 2 ? chf_a[1] : chf_v[1];
        real cb = chf == 2 ? chf_b[1] : chf_v[2];
        real Pk = inv(1 + pow(ka / cb, -ca));
        real HP = -log1m(Pk);
        real HD = -log1m(inv_logit((chf == 2 ? chf_al1[1] : chf_v[3]) + (chf == 2 ? chf_al2[1] : chf_v[4]) * Pk));
        pyr = (t == 3 ? fmin(HP, HD) : HP) * d_pyr;
        chl = (HD - fmin(HP, HD)) * exp2(-age_a[a] / T_half[3]);
      }
      real f_net = product_eff && prod_net ? exp(sigma_nu[1] * z_nu[prod_a[a]]) : 1;   // product p: whole net hazard
      real d_net = net_decay ? exp2(-age_a[a] / T_net[1]) : 1;   // net_decay: one overall net decay
      L72[a] += exp(log_E) * f_net * d_net * net_hazard(t, pyr, pbo, chl, ell_B, ell_D);
      if (beh) {
        Hn[a] = exp(log_E) * f_net * d_net * net_hazard(t, pyr, pbo, chl, ell_B, ell_D);
        if (t == 3) Hc[a] = exp(log_E) * f_net * d_net * chl;
        if (reg_res >= 2) {
          Hf[a] = exp(log_E) * f_net * d_net * net_hazard(t, pyr_f, pbo_f, chl, ell_B, ell_D);
          Hd[a] = exp(log_E) * f_net * d_net * net_hazard(t, pyr_d, pbo_d, chl, ell_B, ell_D);
        }
        if (fed_pow == 2) {                   // split power: each component of the feeding term with its own power
          real lx = sigma_x * z_rx[site_t[j]] + sigma_epsx * z_epsx[j];
          real lera = era_eff ? mu_x[1] * era_t[j] : 0;
          real lxi = t == 3 && xi_a[a] > 0 ? sigma_xi * z_xi[xi_a[a]] : 0;
          real lnu = product_eff && prod_net ? sigma_nu[1] * z_nu[prod_a[a]] : 0;
          real ex_s = exp(zeta_s[1] * lx + zeta_s[2] * lera + zeta_s[3] * lxi + zeta_s[4] * lnu) * d_net;
          real P0 = pyr_f / d_pyr;            // g(1) R_feed(k)
          if (t == 1) {
            Xf[a] = ex_s * P0 * pow(d_pyr, zeta_s[6]);
          } else if (t == 2) {
            real ratio = pbo_f / d_pbo / P0;  // phi_g (1 - R) / R
            real Nb = ell_B + ratio;
            Xf[a] = ex_s * P0 * pow(Nb, zeta_s[5]) * pow((ell_B * d_pyr + ratio * d_pbo) / Nb, zeta_s[7]);
          } else {
            Xf[a] = ex_s * P0 * ell_D * pow(d_pyr, zeta_s[6]);
            Cf[a] = ex_s * eta_chl * pow(exp2(-age_a[a] / T_half[3]), zeta_s[8]);
          }
        }
      }
    }
  }
  vector[deter ? ND : 0] lc_d;              // behavioural outcomes: log expected entering with no net effect (rate x hut-nights)
  for (i in 1:(deter ? ND : 0)) {
    int j = trial_a[a_d[i]];
    lc_d[i] = mu_c0[1] + sigma_c0[1] * z_c0[blk_d[i]] + off_d[i] + (deter == 2 ? sigma_cs[1] * z_cs[site_t[j]] + sigma_ct[1] * z_ct[j] : 0);
    if (nn) lc_d[i] -= bn_det[1] * net_a[a_d[i]];   // nn: the net's barrier deterrence (lc_d then includes it)
  }
  vector[feed ? NF : 0] pf_f;               // behavioural outcomes: P(fed) of feeding observation i
  for (i in 1:(feed ? NF : 0)) {
    int a = a_f[i];
    real hn = reg_res >= 2 ? Hf[a] : Hn[a];   // reg_res 2: the feeding pyrethroid term
    real ex = beh_split ? lam_fed[1] * (hn - Hc[a]) + lam_fed_c[1] * Hc[a] : lam_fed[1] * hn;
    if (feed == 2 && fed_pow == 2) ex = lam_fed[1] * Xf[a] + lam_fed_c[1] * Cf[a];
    else if (feed == 2 && fed_pow == 3) ex = lam_fed[1] * powz(hn - Hc[a], zeta_fc[1]) + lam_fed_c[1] * powz(Hc[a], zeta_fc[2]);
    else if (feed == 2 && fed_pow == 1) ex = beh_split ? lam_fed[1] * powz(hn - Hc[a], gam_fed[1]) + lam_fed_c[1] * powz(Hc[a], gam_fed[1])
                                             : lam_fed[1] * powz(hn, gam_fed[1]);
    if (feed == 1) pf_f[i] = inv_logit(mu_p0[1] + sigma_p0[1] * z_p0[blk_f[i]]) * exp(-ex);
    else pf_f[i] = exp(-(exp(alpha_f[hut_f[i]] + sigma_0f[1] * z_r0f[site_t[trial_a[a]]] + sigma_eps0f[1] * z_eps0f[trial_a[a]])
                         + (nn ? bn_fed[1] * net_a[a] : 0) + ex));   // nn: alpha_f is then the no-net baseline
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
  target += normal_lpdf(sigma_g | 0, sg_sd) + log(2);
  target += normal_lpdf(sigma_d | 0, 1) + log(2);
  target += re_lp(z_a, re_t, nu_re);           // z_a, z_b of masked sites keep their prior, unused
  target += re_lp(z_b, re_t, nu_re);
  target += re_lp(z_d, re_t, nu_re);
  if (use_e) target += normal_lpdf(sigma_e[1] | 0, 1) + log(2);
  target += re_lp(z_e, re_t, nu_re);
  target += normal_lpdf(sigma_c | 0, 1) + log(2);
  target += re_lp(z_c, re_t, nu_re);
  target += normal_lpdf(alpha | -2.8, 1.5);
  target += exponential_lpdf(V_0 | 0.5) + beta_lpdf(s_0 | 0.5, 0.5);
  target += re_lp(z_r0, re_t, nu_re);
  target += re_lp(z_eps0, re_t, nu_re);
  target += exponential_lpdf(V_x | 0.5) + beta_lpdf(s_x | 0.5, 0.5);
  target += re_lp(z_rx, re_t, nu_re);
  target += re_lp(z_epsx, re_t, nu_re);
  target += normal_lpdf(sigma_xi | 0, 1) + log(2);
  target += re_lp(z_xi, re_t, nu_re);
  target += normal_lpdf(eta0 | 0, 1.5) + log(2);
  target += normal_lpdf(eta1 | 0, 1.5) + log(2);
  target += normal_lpdf(eta_chl | 0, 1.5) + log(2);
  target += lognormal_lpdf(ell_B | 0, 0.5);
  if (reg_res == 1) target += normal_lpdf(log_rhoE[1] | 0, 0.5);
  if (reg_res == 2) target += normal_lpdf(log_rho_or | 0, 0.5);
  if (reg_res == 3) {
    target += normal_lpdf(lr_main | 0, 0.5);
    if (lr_int) {
      target += std_normal_lpdf(z_lr);
      target += normal_lpdf(tau_lr[1] | 0, 0.5);
    }
  }
  if (ell_dual_free) {
    target += lognormal_lpdf(ell_D_p[1] | 0, 0.5);
  }
  if (product_eff) {
    target += normal_lpdf(sigma_nu[1] | 0, 0.5) + log(2);
    target += re_lp(z_nu, re_t, nu_re);
  }
  if (pyr_eff) target += std_normal_lpdf(beta_py);
  if (era_eff) target += std_normal_lpdf(mu_x[1]) + std_normal_lpdf(mu_f[1]);
  if (pyr_form == 3) {
    target += normal_lpdf(a_probit[1] | 0, 1.5);
    target += lognormal_lpdf(b_probit[1] | 0, 0.5);
  }
  if (pyr_form == 4) target += lognormal_lpdf(gamma_k[1] | 0, 1);
  if (chf == 2) {                              // Churcher et al.'s own priors (Mosq-Net-Efficacy Stan models), normalised
    target += normal_lpdf(chf_a[1] | 0, 2) + log(2);
    target += cauchy_lpdf(chf_b[1] | 0, 1) + log(2);
    target += normal_lpdf(chf_al1[1] | 0, 10);
    target += normal_lpdf(chf_al2[1] | 0, 10);
  }
  if (pyr_form == 5) {
    target += normal_lpdf(c1_s[1] | c1_mean, 1.5);
    target += normal_lpdf(dz_s | 0, 1) + (NBS - 1) * log(2);
    target += normal_lpdf(tau_s[1] | 0, 1) + log(2);
  }
  target += lognormal_lpdf(T_half | T_half_mu, T_half_sd);
  if (net_decay) target += lognormal_lpdf(T_net[1] | log(2), 1);
  target += normal_lpdf(beta_f | 1.5, 1);
  target += normal_lpdf(gamma_f | 0, 1);
  if (trial_f) target += normal_lpdf(sigma_f[1] | 0, 1) + log(2);
  target += re_lp(z_f, re_t, nu_re);
  if (re_t) target += gamma_lpdf(nu_re[1] | 2, 0.1);   // Juarez & Steel (2010)
  if (nn) {                                 // nn: barrier priors; bn_mort ~ N(0, 0.2) truncated at its lower bound
    if (feed == 2) target += normal_lpdf(bn_fed[1] | 0, 2) + log(2);
    target += normal_lpdf(bn_mort[1] | 0, 0.2) - normal_lccdf(bm_lb(alpha, V_0, s_0, z_r0_raw, z_eps0_raw, site_t, nt_s, has_net_t) | 0, 0.2);
    if (deter) target += normal_lpdf(bn_det[1] | 0, 1);
  }
  // rho_h: logit-normal, as the mean of the bioassay rho model (with the Jacobian of the logit)
  target += normal_lpdf(logit(rho_h) | logit(0.15), 1) - log(rho_h) - log1m(rho_h);
  target += normal_lpdf(logit(rho_f) | logit(0.15), 1) - log(rho_f) - log1m(rho_f);   // rho_f: as rho_h
  // phi, phi_E_p: uniform(0, 1), density 1
  if (phi_dev) target += normal_lpdf(delta_E | 0, 0.5);
  // behavioural outcomes (header): likelihoods and priors
  if (feed) {
    for (i in 1:NF) target += bb_lpmf(y_f[i] | n_f[i], pf_f[i], rho_fed[fed_rho_hut ? hut_f[i] : 1]);
    target += lognormal_lpdf(lam_fed[1] | 0, 1);
    if (beh_split) target += lognormal_lpdf(lam_fed_c[1] | 0, 1);
    if (feed == 1) target += normal_lpdf(mu_p0[1] | 0.5, 1.5) + normal_lpdf(sigma_p0[1] | 0, 1) + log(2) + re_lp(z_p0, re_t, nu_re);
    if (feed == 2) {
      target += normal_lpdf(alpha_f | log(0.7), 1);
      target += normal_lpdf(sigma_0f[1] | 0, 1) + log(2) + normal_lpdf(sigma_eps0f[1] | 0, 1) + log(2);
      target += re_lp(z_r0f, re_t, nu_re) + re_lp(z_eps0f, re_t, nu_re);
    }
    for (h in 1:size(rho_fed)) target += normal_lpdf(logit(rho_fed[h]) | logit(0.15), 1) - log(rho_fed[h]) - log1m(rho_fed[h]);
    if (feed == 2 && fed_pow == 1) target += lognormal_lpdf(gam_fed[1] | 0, 0.5);
    if (feed == 2 && fed_pow == 2) target += lognormal_lpdf(zeta_s | 0, 0.5);
    if (feed == 2 && fed_pow == 3) target += lognormal_lpdf(zeta_fc | 0, 0.5);
  }
  if (deter) {
    real phi_d = inv_square(isp_det[1]);
    for (i in 1:ND) {
      int a = a_d[i];
      real hn = reg_res >= 2 ? Hd[a] : Hn[a];   // reg_res 2: the entering pyrethroid term
      real ex = det_pow == 2 ? lam_det[1] * powz(hn - Hc[a], zeta_dc[1]) + lam_det_c[1] * powz(Hc[a], zeta_dc[2])
              : det_pow ? (beh_split ? lam_det[1] * powz(hn - Hc[a], zeta_d[1]) + lam_det_c[1] * powz(Hc[a], zeta_d[1])
                                     : lam_det[1] * powz(hn, zeta_d[1]))
                        : (beh_split ? lam_det[1] * (hn - Hc[a]) + lam_det_c[1] * Hc[a] : lam_det[1] * hn);
      target += neg_binomial_2_log_lpmf(y_d[i] | lc_d[i] - ex, phi_d);
    }
    target += lognormal_lpdf(lam_det[1] | 0, 1);
    if (beh_split) target += lognormal_lpdf(lam_det_c[1] | 0, 1);
    if (det_pow == 1) target += lognormal_lpdf(zeta_d[1] | 0, 0.5);
    if (det_pow == 2) target += lognormal_lpdf(zeta_dc | 0, 0.5);
    target += normal_lpdf(mu_c0[1] | 1.5, 2) + normal_lpdf(sigma_c0[1] | 0, 2) + log(2) + re_lp(z_c0, re_t, nu_re);
    target += normal_lpdf(isp_det[1] | 0, 1) + log(2);
    if (deter == 2) {
      target += normal_lpdf(sigma_cs[1] | 0, 2) + log(2) + normal_lpdf(sigma_ct[1] | 0, 2) + log(2);
      target += re_lp(z_cs, re_t, nu_re) + re_lp(z_ct, re_t, nu_re);
    }
  }
  if (exitl) {
    for (i in 1:NX) {
      int a = a_x[i];
      real ex = beh_split ? lam_exit[1] * (Hn[a] - Hc[a]) + lam_exit_c[1] * Hc[a] : lam_exit[1] * Hn[a];
      target += bb_lpmf(y_x[i] | n_x[i], 1 - (1 - inv_logit(mu_e0[1] + sigma_e0[1] * z_e0[blk_x[i]])) * exp(-ex), rho_exit[1]);
    }
    target += lognormal_lpdf(lam_exit[1] | 0, 1);
    if (beh_split) target += lognormal_lpdf(lam_exit_c[1] | 0, 1);
    target += normal_lpdf(mu_e0[1] | 0, 1.5) + normal_lpdf(sigma_e0[1] | 0, 1) + log(2) + re_lp(z_e0, re_t, nu_re);
    target += normal_lpdf(logit(rho_exit[1]) | logit(0.15), 1) - log(rho_exit[1]) - log1m(rho_exit[1]);
  }
}
generated quantities {
  real ll_pyr = 0;
  real ll_pbo = 0;
  real ll_dual = 0;
  real ll_untr = 0;
  vector[feed ? NF : 0] ll_fed_i;               // behavioural outcomes: pointwise log-likelihoods
  vector[deter ? ND : 0] ll_det_i;
  vector[NX * exitl] ll_exit_i;
  if (feed) for (i in 1:NF) ll_fed_i[i] = bb_lpmf(y_f[i] | n_f[i], pf_f[i], rho_fed[fed_rho_hut ? hut_f[i] : 1]);
  if (deter) for (i in 1:ND) {
    int a = a_d[i];
    real hn = reg_res >= 2 ? Hd[a] : Hn[a];   // reg_res 2: the entering pyrethroid term
    real ex = det_pow == 2 ? lam_det[1] * powz(hn - Hc[a], zeta_dc[1]) + lam_det_c[1] * powz(Hc[a], zeta_dc[2])
            : det_pow ? (beh_split ? lam_det[1] * powz(hn - Hc[a], zeta_d[1]) + lam_det_c[1] * powz(Hc[a], zeta_d[1])
                                   : lam_det[1] * powz(hn, zeta_d[1]))
                      : (beh_split ? lam_det[1] * (hn - Hc[a]) + lam_det_c[1] * Hc[a] : lam_det[1] * hn);
    ll_det_i[i] = neg_binomial_2_log_lpmf(y_d[i] | lc_d[i] - ex, inv_square(isp_det[1]));
  }
  if (exitl) for (i in 1:NX) {
    int a = a_x[i];
    real ex = beh_split ? lam_exit[1] * (Hn[a] - Hc[a]) + lam_exit_c[1] * Hc[a] : lam_exit[1] * Hn[a];
    ll_exit_i[i] = bb_lpmf(y_x[i] | n_x[i], 1 - (1 - inv_logit(mu_e0[1] + sigma_e0[1] * z_e0[blk_x[i]])) * exp(-ex), rho_exit[1]);
  }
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
