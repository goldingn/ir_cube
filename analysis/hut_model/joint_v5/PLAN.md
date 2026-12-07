# Hut-trial model: state and plan (#75), updated 6 Dec 2026 ~17:20 AWST

## LATEST (7 Dec 2026, ~09:30 AWST) — READ FIRST (supersedes everything below where they conflict)

### Model state
- FINAL hut model: `f3a_splPDENL_v7_feedfin` (6 Dec 19:05): spline k form, additive resistance scaling (outcome + East +
  An. funestus), feeding and entering powers, no dual-AI arm effect, East PBO deviation, Dirichlet-multinomial counts,
  data_v7. Checks: 0/51 primary, 7/355 exploratory failures. Development history: `../DEVELOPMENT.md`.
- k-form comparison (log ML): spline −1445.9, linear −1450.6, Nash logistic −1462.0, Churcher refit −1465.6, Churcher
  fixed −1468.4.

### Branches (none pushed; this dev branch is the archive of the experiments)
- `epi-impact-final` (worktree ir_cube_final): the clean PR code, Stan; reproduces this branch's final outputs exactly;
  review fixes applied (5855 -> 5296 lines). Outputs `~/ir_cube_checks/hut_model_final`.
- `kform-nash-logistic` (ir_cube_kform_nash): clean code + the Nash et al. logistic k form (k_form 5) and the
  five-model k-form figure (Nick's titles, caption in doc/supp_k_form_comparison.md).
- `kform-checks` (ir_cube_kform_checks): the checks generalised to any fit; check panels of the five Stan k-form fits
  RUNNING on the box (tmux kform_checks).
- `epi-impact-greta` (ir_cube_greta_final): Nick 7 Dec: greta REPLACES all Stan code in the PR. Agent porting from
  `hut-greta` (exact greta port, tuned), adding k_form 5, hard-coded re-centring constants (final model and k forms),
  warmup 1000 / L 30-60 for all; long runs on RunPod in parallel; reproduce the k-form figure; then merge kform-checks
  and rerun the checks on the greta fits. Outputs `~/ir_cube_checks/hut_model_greta`.
- After the greta branch: a review agent (all Stan removed; greta idiomatic, not a Stan transliteration).

### Open decisions for Nick
- rnm: 0.619 used in the simulations, 0.640 from the final fit (a change needs a simulation rerun).
- Fig 5: single-map or two-map version as the main figure; panel C's dotted interval definition.
- PR #76 carries #73's commits; how to publish the clean branch (replace epi-impact, archive this history).
- Fig 5 rerun on the greta final fit (needs the ~6 h draws).
- c1 prior mean −2.297 (final) against log 0.1 (k forms); malsim_calibration_review.md kept or not; references written
  from memory in the docs (Scates, Owen 1995, Wood 2017); licensed details in data/decisions and data/extraction.
- PR #76 body drafted (session scratchpad pr76_body.md), not posted.

## EARLIER (6 Dec 2026, ~17:20 AWST)

### Model state
- Candidate: feedpow4nx = feedpow4 (resistance by outcome x region, reg_res 2; separate powers on the pyrethroid and
  chlorfenapyr terms in feeding (zeta_fc) and entering (zeta_dc), det_pow 2 / fed_pow 3) WITHOUT the dual-AI arm
  exposure effect xi (K = 0). 20 min on the box, 0 divergences. Nick: feedpow4 family "the one to beat" (plausible,
  interpretable log-linear scaling of behaviour on killing hazards).
- DONE 6 Dec 19:05: FINAL fit feedfin (build_fin.R, check_fin.R): feedsp + East region for dual_w14/16, additive resistance scaling (lr_int 0), logit phi_E = logit phi + delta_E ~ N(0, 0.5^2), all half-lives ~ lognormal(log 3, 1.5^2), sigma_g ~ N+(0, 2^2). 0 divergences; all 51 primary checks pass (none at calibrated 0.05). NEXT: plan steps 3-5 below.
- Earlier: feedsp (reg_res 3, joint_cond.stan; build_sp.R, check_sp.R passes): log psi by outcome + East + An. funestus
  group (fun_t, 9 trials; unknown/mixed = gambiae), two-way interactions as ridge random effects (shared tau_lr).
  Reason: at funestus sites pyrethroid-only nets kill less than predicted vs control (mean z -0.64), PBO less so
  (-0.19), dual-AI as predicted; ratios over pyrethroid-only high (+0.45); k shifts cannot reach it (funestus_kstar).
- Two earlier solutions (power: g(1) 0.85, ell_B 1.25, phi 0.24, phi_E 0.56 / no power feedro: 1.52, 1.62, 0.07, 0.23)
  are the ends of one posterior ridge (cor(log g(1), log phi) -0.7 to -0.8). feedpow4nx sits at the power end (60% of
  draws there, 10% at the no-power end): its posterior covers both, weighted to one.
- Checks: check_panel.R (primary set 51 tests, familywise min-p; between-net and aged-vs-new contrasts are log ratios
  of insecticide hazards over each arm's own control; error-model family "Counts left out" = leave-one-out PITs from
  psis_pit.R, integrated loo_err.R where Pareto k > 0.7). feedpow4nx passes all primary tests (before the LOO switch);
  LOO shows the beta-binomial spread is right (mortality SD z 0.96-1.04).
- Data decisions 6 Dec: hut design of 7 anonymous Churcher trials from Churcher 2024 Fig S7B (fulltext_decisions/
  hut_design.csv); dual_w14, dual_w16 East African (joint_v5/common.R EAST_ANON; NOT yet in any fit's Stan data);
  Nash trial 37 (Cove) is An. gambiae complex (as all other Cove trials); Tiassale match for dual_w17 NOT adopted.
  Anonymous sites otherwise unknown (the data owners are in Churcher 2024 appendix 2; not pursuing for now, Nick 6 Dec).

### 6 Dec ~19:50 AWST: Nick "do all of those" + rerun the k-form comparison (mortality-only, four models: Nick chose
"Mortality-only only" = marginal likelihood, no check panels). Status:
- k-form: build_kf_fin.R (kf_{spl,lin,cfix,cfree}_fin from the kf_*_v7 data + feedfin mortality terms; spline/linear
  reg_res 3; linear form now supports reg_res, check_kf_fin.R passes); box job share_v1/jobs/box_kform_fin (tmux
  kform_fin), then feeding/R/kform_evidence.R fin <ml dir> and KF_TAG=fin plot_kform_panels.R (Churcher columns now drawn).
- Net draws feedfin E/WC done (make_net_draws_v5.R: zeta_fc/zeta_dc; regression vs feedpw3ro to 1e-7).
- Fig 5: fig5_v2/run_fig5_v5.sh f3a_splPDENL_v7_feedfin (sim-curves 73ee116 points v5 rows at feedfin).
- Docs: supp_hut_trial_model.md updated (26ae3b7) incl. Model checks section; page republish + PR text pending.

### Plan after the runs in progress (superseded by the status above for steps 2-5)
1. feedsp: diagnostics, psi by species; rerun panel (psis_pit.R, loo_err.R, check_panel.R, plot_check_panel.R) and
   funestus plots (plot_funestus_place.R); compare with feedpow4nx. Nick decides whether the species term stays.
2. Final fit: rebuild data with the region fix (dual_w14/16 East), species as decided; refit; full checks again.
3. make_net_draws_v5.R: add fed_pow 3 / det_pow 2 / reg_res 3 (per-species psi; maps need a species choice:
   gambiae default unless a funestus map is used -- Nick to decide); new net draws.
4. Fig 5 (v5 design): rerun; send single-map AND two-map versions + tornado3.
5. Docs: supp_hut_trial_model.md (powers, species term, check panel, LOO), republish page; PR #76 text; memory.

## EARLIER (was LATEST) (6 Dec 2026, ~06:30 AWST) — READ FIRST (supersedes the sections below where they conflict)

### Where the hut model stands
- Model description (doc/supp_hut_trial_model.md, committed 910ffd6; rendered page https://claude.ai/artifact/Q2xhobRSrhDRRRyG2VjQkX,
  private): joint hazard model; sections preamble, sampling distributions, exposure + outcome hazards, net hazards,
  insecticide hazards (Chemistry; Resistance R_{w,g}(k) = exp(psi_{w,g} Delta(k)), Delta = monotone spline, psi_kill,WC = 1,
  five log psi ~ N(0, 0.5^2), regions g = WC / East); notation: lambda = components, H = overall per outcome,
  probabilities exp(-lambda0) and exp(-E H) only. Republish the page after doc edits (pandoc --katex, publish_files slug
  ba8842ee-b57a-485b-a96f-8f9feef617c8, latest version 1796478141-9438).
- Fits (share_v1/fits, code reg_res 2 in analysis/hut_model/share_v1/joint_cond.stan):
  * feedpw3ro = resistance by outcome x region + feeding power zeta. zeta 0.49 (0.36-0.71) (feedpw3: 0.53, 0.43-0.64).
    psi all ~1; mortality new-trial failing groups at p ~0.001 (seed-dependent adjusted fails 0/3/3/0/0/0).
  * feedro = same with zeta = 1. psi_feed ~0.48 WC / 0.38 E takes over the power's role; ell_B 1.14 -> 1.62, phi_W 0.25 ->
    0.07, phi_E 0.57 -> 0.23, T_PBO 0.99 -> 0.52, g(1) 1.0 -> 1.65 (pyrethroid hazard at k=1), mu_x 1.06 -> 0.69,
    eta_chl 0.80 -> 0.72 (NOT higher; axes differ in the stack plots). Mortality adjusted fails 0/0/0/1/0/1; feeding
    worse (All p 0.0009); 30 divergences.
  * LOO (feeding/R/loo_compare.R, feedro minus feedpw3ro): mortality -9.0 (4.9) but unreliable (66-86/322 Pareto k>0.7);
    feeding +4.9 (6.1); entering +2.0 (1.8). Residual tests and LOO point opposite ways. => the data can't separate them.
- NICK'S CONCLUSION (6 Dec): "two mutually exclusive models that both fit the data equally well, but predict different
  things ... I would rather add flexibility to the model so that the posterior can span both (or pick a better
  solution). The power term isn't it. It just changes other things that should move independently."
- NEXT TASK (not started; Nick asked to plan it, not do it): ANALYSIS OF THE MODEL'S STRUCTURE/IDENTIFIABILITY:
  1. Map which parameters each outcome's likelihood informs and which are shared, and how feedpw3ro vs feedro differ
     in that map (zeta couples exposure, product effects, age decay and chlorfenapyr in feeding to everything else).
  2. Find the posterior trade-offs (correlations / joint shifts) behind the two solutions: zeta vs psi_feed (-0.7),
     ell_B vs phi_g, T_PBO, g(1) (top of the spline), mu_x. Which are weakly identified, and what data would separate them.
  3. Propose flexibility that lets the posterior span both solutions WITHOUT coupling unrelated parts (i.e. instead of
     a power on the whole feeding dose): e.g. outcome-specific shape only where a mechanism exists; consistent with the
     model description's structure (chemistry -> resistance -> nets -> outcome hazards); priors centred on the shared
     structure. State exact equations before any fit; one change per fit; check with all-residual views.
  - Nick will diagnose misfit himself; don't propose model changes with undue confidence (he criticised that).
- Misfit diagnosis done 5-6 Dec (scripts in analysis/hut_model/feeding/R: cross_resid.R, resid_by_site.R,
  resid_untreated_year.R; figures in FEED_OUT/figures): East African hut mortality shortfall = 3 small Tanzanian sites
  (Mabogini, Misungwi, Magugu; 5 arms; Mabogini has borrowed bioassays); background lower in later West African trials
  only (new-trial z -0.51 vs +0.22; East none); pyrethroid-only alpha-cyp vs deltamethrin offset in later trials.

### Figures
- Fig 5: ALWAYS send BOTH the single-map (averaged; epi_impact_sim_<model>.png) and two-map pinned versions; tornado =
  three-column only. Single-map layout (sim-curves f40c587): top row A coverage | B ratio panel (posterior mean, dashed
  mean crossing = C's dashed break-even line style, dotted 95% crossings, label "63% (41-83%)", solid grey break-even) |
  C effectiveness (dotted 95% break-even lines, y 50-100%); D map (legend 1.5x). Draft v5 = feedpw3ro, per-pixel
  regions: k* 43-64%; feedpw3 through v5 gives 42-59% (shift from behaviour model + v5 design, not psi). Ratio CSVs for
  v2-v4 lack the `mean` column: rerun fig5_v2/ratio_panel.R before rendering those single-map figures.
  Open: panel B regional mixing choice (mixture by PAR / both bands / WC only); retention items missing from v5 tornado.
- Composition plots (feeding/R/plot_net_composition.R, FIT env): bound rows kink because draws are re-ranked per k;
  offered fix (not approved yet): rank draws once by mean feeding prevented over k, same draw set at every k.
  "Entered but killed" can legitimately fall at high hazard (more deterred).
- Stacked killing-hazard plots: share_v1/plot_net_types_cond.R -> resistance_<fit>.png, age_<fit>.png (use WC killing
  curve; East killing psi not applied).

### Code and process
- ALL code lives in the epi-impact worktree ~/Dropbox/github/ir_cube_epi_impact/analysis/hut_model (paths.R: HUT code;
  SV_OUT / FEED_OUT / MINT_OUT outputs in ~/ir_cube_checks). The working folder holds outputs only (README.txt there).
  Commit code at milestones (done through e3c02f6 epi-impact, f40c587 sim-curves); never push without Nick.
- tmux chains: use exact targets (-t '=name', quoted under zsh) or PIDs.
- Simulations v5: 8000 runs done, pods deleted (~$8.45); emulator_v5 CV RMSE 0.0067.
- Resistance markers: data_v7/markers.csv (220 rows); review sheet v 1796475267-23b7; 3 'Reviewed' papers have new rows.

## LATEST (5 Dec 2026, ~20:00 AWST) — READ FIRST; then CURRENT STATE (13:50) below

### 5 Dec ~22:15: feedpw3ro checks: verdicts 0/3/3/0/0/0 (seed order 2026,11..15) vs feedpw3 0/0/2/1/0/0 -- the failing
  groups sit at p ~0.001 in every seed vs adjusted threshold ~0.00054, so seed counts are Monte Carlo noise (told Nick).
  psi all ~1 (enter East 0.49, 0.22-1.18); psi_feed correlated with zeta (-0.78). Seed-12 figures: share_v1/figures/
  pit_covariates_<fit>_s12.png (PIT_TAG env in repo pit_covariates.R). Running: feedro = feedpw3ro with zeta = 1
  (Nick: drop the power), from repo code. DRAFT Fig 5 v5 (feedpw3ro, per-pixel regions): k* 43-64% (vs v3 main 1-8%);
  feedpw3 through v5 gives 42-59% -> shift from behaviour model + v5 design, not psi. sim-curves figures/
  epi_impact_sim_malariasimulation_v5_pinned.png; tornado_pinned_v5.png, tornado3_v5.png (fig5_v2). Open: panel B
  regional mixing (a mixture / b both bands / c W&C only); retention items not recomputable on v5.
  TORNADO: Nick needs ONLY the three-column form (tornado3: 10th | averaged | 90th); do not make tornado_pinned.

### 5 Dec ~23:05: feedro (feedpw3ro, zeta = 1) done: mortality verdicts 0/0/0/1/0/1 (best behaviour fit); feeding worse
  (All p 0.0009, adjusted fail); rho_feed ~0.48 WC / 0.38 E (takes over the power); phi_W 0.07, phi_E 0.23; 30
  divergences. Misfit diagnosis (feeding/R/cross_resid.R, resid_by_site.R, resid_untreated_year.R): East African hut
  shortfall = 3 small Tanzanian sites (Mabogini, Misungwi, Magugu; 5 arms); background era signal only in West African
  huts. Nick: "I'll do it" -- he is diagnosing himself; don't propose model changes unprompted.
  ALL code migrated to epi-impact (659 working-folder code files deleted; README.txt there); nothing pushed.
  Single-map Fig 5 now has ratio panel B (sim-curves f40c587). Always send single-map AND two-map Fig 5.

### CODE RULE (Nick, 5 Dec ~22:00): NO code outside a repo. All code in the epi-impact worktree
  (~/Dropbox/github/ir_cube_epi_impact/analysis/hut_model, paths via paths.R), committed; outputs may stay here.
  Migration agent copying all working-folder code into the repo + committing (copy only; delete the copies here
  after the Fig 5 agent finishes). Model description committed 910ffd6.
### Fig 5 (Nick ~21:50): MAIN = region scalings (per-pixel region psi, same split as PBO); East-everywhere and
  WC-everywhere = tornado sensitivity items; tornado recreated on v5. Agent running (figure layout unchanged).

### Hut model: NOT final. Rule (Nick): no model that fails checks, especially mortality (adjusted failures).
- feedpw3 (feeding power, Ifakara merged) ALSO fails: pyr-only alpha-cypermethrin (= mostly Interceptor) adjusted in 2/6 seeds
  (0/0/2/1/0/0); main mortality-only fit passes (1/0/0/0/0/0). feedpw3d (+ deterrence power zeta_d 0.41) fixed entry
  checks and matched raw deterrence (pyr 18-20% vs raw 16-18%) but mortality 2/0/2/2/0/2 -> NOT adoptable.
- No cut model (Nick). No powers on arbitrary parts; flexibility must be centred on the existing structure (e.g. a
  transform of the spline with prior centred on it) and mechanistically justified. Separate feeding decay rejected (no
  mechanism). Verandah explanation rejected (would apply to pyrethroid-only too).
- Diagnostics (scripts in feeding/R: k_resid.R, pbo_diag.R, trace.R, region_resid_plot.R, region_re2.R):
  * Feeding adds a LEVEL shift to pyr-only mortality (z -0.24 -> -0.33), no k-trend change; pyr feeding no k-trend.
  * Alpha-cyp pyr-only predicted new-trial mortality 0.301 -> 0.316 entirely via net hazard (log g(k_trial) +0.07,
    Interceptor nu +0.03); background unchanged; exposure spread slightly offsets.
  * Within-trial feeding contrasts vs pyr-only, obs - pred log odds: PBO W&C -0.37 (0.13), East +0.20 (0.26); dual W&C
    -0.25 (0.12), East +0.26 (0.24). Arm-level fitted feeding z: pyr W&C +0.27, East +0.06; PBO W&C -0.32, East -0.01;
    dual +0.21/+0.25. Mortality pyr new-trial z: W&C -0.27, East -0.47; untreated W&C new-trial -0.75 (background).
  * KEY: exposure site+trial effects East minus W&C: main fit -0.38 (-0.78 to -0.03), feedpw3 -0.13 (-0.47 to 0.17):
    mortality wants ~30% lower insecticide hazard in the East (absorbed by exposure REs); feeding (sharing E) erases it
    -> East mortality overpredicted.
- Nick's hypothesis: resistance mechanism differs by region (kdr dominant in West hut-trial area; more metabolic
  elsewhere) -> different k-to-outcome relationship. RUNNING (feeding agent): f3a_splPDENL_v7_feedpw3r = feedpw3 +
  (CORRECTED by Nick 5 Dec ~20:15: resistance effect only, regions equal at k = 1) log g_r(k) = log g(1) +
  rho_r [log g(k) - log g(1)], rho_WC = 1, log rho_E ~ N(0, 0.5); = spline coefs c_NBS + rho_r (c_j - c_NBS); in every
  outcome and PBO/dual terms (PBO restoration phi_r (g(1) - g_r(k))); same East flag as phi_r. Level-multiplier run stopped. Report: m_East, exposure regional difference, residuals by type x region,
  6-seed verdicts, standard plots.
- ALSO RUNNING in parallel (Nick approved ~20:40): f3a_splPDENL_v7_feedpw3ro: R_{o,r}(k) = R(k)^psi_{o,r}, R = g(k)/g(1),
  psi_kill,WC = 1, five log psi ~ N(0, 0.5); PBO phi_r (1 - R_{o,r}); chlorfenapyr no resistance. Nick: keep the psi in
  the model even if estimated near 1 (mechanistically informative). Model description doc rewritten to this structure
  (Insecticide hazards: Hazard of each chemical / Effect of resistance / Hazard of each net type; H^{pyr,omega}; priors
  row for psi); backup of the old doc in joint_v5/supp_hut_trial_model_before_resistance_2026-12-05.md.
  OPEN for Nick: which region's psi the malariasimulation net parameters use (doc placeholder '[in region: to decide]').
- Marker agent (5 Dec ~20:40): kdr/metabolic marker frequencies, random samples only, from the dataset's papers ->
  data_v7/markers.csv + review sheet (new GM- ids; back up db first) + summary by site/year/region.
- v5 sims DONE, all 3 pods deleted (~$8.45 total), 8000 runs fetched; emulator_v5.R DONE 21:02 (5-fold CV by burn-in: share of
  cases averted RMSE 0.0067, 95th pct abs error 0.013, max 0.072; prevalence logit RMSE 0.019; figure sent).
- feedpw3r DONE: rho_E 0.91 (0.63-1.29), mortality checks WORSE (0/3/2/2/1/0). feedpw3ro running (due ~21:30).
- Marker review DONE: data_v7/markers.csv (220 rows, 12 papers), review sheet v 1796475267-23b7 (marks intact).
- Model description rewritten to the approved 12:15 formulation (Chemistry / Resistance / Nets cases); rendered page
  https://claude.ai/artifact/Q2xhobRSrhDRRRyG2VjQkX (republish when the doc changes).

### Composition figures (done; all sent): net_composition (ours, Nash order, muted colours, mean row on top, interval
  rows washed 35%, direct labels upper-left, PBO West dashed dark grey), _age (k 50%), _nash (Nash classes/colours,
  bioassay survival x axis), nash_original_fig1_panels (their code + draws, seed 1), _vs_nash (Nash medians top row, our
  style), _age_vs_nash (malsim 3 classes; Nash/MINT row gamman = 365*H — Nick to confirm). Scripts feeding/R/plot_net_composition.R
  (env AGE, NASH, VSNASH). Model description: doc/supp_hut_trial_model.md updated (extended pyrethroid, feeding, entry,
  'Probabilities that a net kills, repels or allows feeding' with sequential split; East huts; p_succeed_no_net 0.699).

### Simulations design_v5 RUNNING on RunPod (pods a md2s8iv57j3edl, c 6c7ywnwk27drxn, d vk6yls8uyuqghi; b deleted, its
  queue moved to a/c/d); expected done ~20:15-20:30 AWST; watchers on a, c, d. Then: fetch_v5.sh, emulator_v5.R,
  net draws (make_net_draws_v5.R; REDO from whichever hut model is adopted), curves, Fig 5. DELETE PODS when done.

## CURRENT STATE (5 Dec 2026, 13:50 AWST) — READ THIS FIRST; the 4 Dec section below is history with details

### Running now (agent aad3f9b..., the feeding agent; box only, two fits at once, capped 8G/4 cores each)
- f3a_splPDENL_v7_feedpw3: feedpw2 with Ifakara MERGED into East African for the feeding baseline (reason below).
- f3a_splPDENL_v7_feedpw3t: feedpw3 + heavy-tailed (Student-t, one shared nu ~ Gamma(2, 0.1); else nu = 4) random effects
  for ALL random effects. Report vs feedpw2 and main: params incl. nu, feeding/entry residuals, 6-seed mortality verdicts,
  standard plots (fit_resid, pit_covariates, pit_beh, fed_obs_pred), dn0/rn0/sn0 table.
- Next decisions for Nick after these: adopt the behaviour model as the main hut model? If yes, Fig 5 must be
  re-simulated with OUR dn0/rn0 (new simulation design; the current emulator takes m0 -> Churcher mapping).

### 5 Dec ~15:10: no-net arms (4, all West huts: syme2021, asale2014, ngufor2014a/b) -> fit feedpw3nn RUNNING: net indicator
  N adds barrier hazards beta_f (feeding), beta_m (mortality), beta_d (entry; entry already hazard form exp(-(beta_d N +
  lam E H)), density c_a is the only non-hazard part). Model no-net fed/survival replaces kp0 = 0.699 for West huts.
  Housing review (dual_ai/hut_housing/): West verandah inflates retries (Oumbouke 2017, Assenga 2026, Rapley hut); open eaves
  common in both regions; agent recommends ~70% East / 30% West, each normalised to own no-net reference. Nick inclined to
  West (PAR mostly West/Central) -> HUT WEIGHTING UNDECIDED; ballpark: dual/pyr share blocked 1.25 (West) vs 1.15 (East).
  DECIDED (Nick ~15:20): 100% EAST AFRICAN huts for the simulation inputs (East huts measure one attempt; malariasimulation
  models repeats). No-net reference for East: Lines 0.699 (Muheza East-style huts) UNLESS the feedpw3nn shared-barrier
  extrapolation to East is similar (raw ballpark: ~0.47, i.e. not similar). Supersedes the 'average hut types' setting.
### Nick ~15:45: feedpw3 STAYS FINAL; no-net extension (feedpw3nn) DROPPED, not reported. East huts with malariasimulation's
  default K0 = 0.699 (Lines 1987; no East no-net arms in our data). Sequential split APPROVED; text ADDED to
  supp_hut_trial_model.md ('Probabilities that a net kills, repels or allows feeding'; s_n0 max 0.80 in posterior).
  Figure net_probabilities_f3a_splPDENL_v7_feedpw3 (rows d_n0, r_n0, 1-p_feed_insecticide, 1-s_n0; cols net types) by the
  feeding agent: RUNNING.
### feedpw3nn DONE 15:27 AWST (no-net arms + barrier hazards): model West no-net kp0 = 0.678 (0.55-0.79) ~ Churcher 0.699;
  barrier: feeding 0.26 (0.16-0.36), mortality 0.004 (-0.03-0.03), entry 0.37 (-0.09-0.85, 2 arms); implied East no-net
  fed 0.39 (extrapolated, not used: East keeps 0.699). Mortality/feeding checks ~ feedpw3; 25 divergences (bn_mort bound
  kink?). Proposed: fix omega_m = 0 and refit; adopt as final. Doc updated (supp_hut_trial_model.md) incl. proposed
  SEQUENTIAL hazard split for dn/rn/sn (model change vs Churcher's count split; awaiting Nick).
### FINAL HUT MODEL (Nick, 5 Dec ~14:40): f3a_splPDENL_v7_feedpw3 (normal REs, Ifakara merged). Before the sims: (a) feeding
  agent checking papers for NO-NET arms (feeding/data/no_net_arms.csv) to replace kp0 = 0.699; (b) lit agent on hut
  designs vs real housing (dual_ai/hut_housing/); then ballpark the floor's effect on feeding blocked before deciding
  on a hut-type sensitivity (Nick: tornado sensitivity likely too expensive).
### feedpw3 / feedpw3t DONE (14:24 AWST): feedpw3 (Ifakara merged) = BEST; Student-t REs (nu 11, 4-44) improve nothing.
- feedpw3: East huts pass (0.20); aged nets 0.029; mortality adjusted 0/0/2/1/0/0, pyr-only 72 h passes; g(k), T_pyr,
  gam_fed as feedpw2. New adjusted trial failure dual_w22 (Lupiro: new-site untreated prediction 0.28 vs 0.04-0.13).
  PIT hump unchanged. Repelling floor (untreated net, kp0 0.699): West 0.24, East 0.55, average 0.40 (0.29-0.50).
- re_t switch left in joint_cond.stan (default off); residual scripts draw t(nu) when a fit has nu.

### 5 Dec ~19:00: composition figures (ours, age, Nash-classes, Nash original, vs-Nash) done. Raw deterrence (new arms vs
  trial untreated): pyr median 16%, PBO 33%, dual 23% (pooled 37%); Nash 30-40%; ours 2-20% (typical site, linear link).
  feedpw3d DONE 18:52: zeta_d 0.41 (0.25-0.61); entry residuals all pass (feedpw3 failed All/new/PBO W); population-avg
  deterrence matches raw (pyr 18-20% vs raw 16-18%; PBO 26% vs 31-33%; dual 28% vs 19-34%); mortality slightly worse
  (adjusted 2/0/2/2/0/2; alpha-cyp pyr-only 4/6). AWAITING Nick: adopt feedpw3d? Nash/MINT age row uses gamman = 365*H.
  WAS RUNNING: fit f3a_splPDENL_v7_feedpw3d = feedpw3 + power link zeta_d on deterrence (Nick approved); compare predicted vs
  raw deterrence (typical site and population-averaged). If adopted, net draws (make_net_draws_v5.R) must be redone; the
  v5 sims cover any s/q so stay valid. Pod b failed to start (deleted 18:03); its queue moved to a, c, d.
### SIMS RUNNING (17:25 AWST 5 Dec): design_v5 (mint_sim/design_v5.R, results/design_v5.csv): 320 burn-ins x (no net + 24 nets),
  nets by 3-D Sobol (first 24 of 64; extendable) over s_n0 in [0, 0.5], q = dn0/(dn0+rn0) in [0, 0.8], log half-life
  [0.5, 25] y; rnm 0.619 (untreated East, feedpw3 median); retention 2.5 y k 20. sim_malariasimulation.R bypasses
  set_bednets' rnm < rn check (79% of runs have rn0 < rnm; prob_repelled formula valid; checked). 4 pods cpu3c 32 vCPU
  EU-RO-1 $0.96/h: md2s8iv57j3edl (a), 385m5gigb1phvz (b), 6c7ywnwk27drxn (c), vk6yls8uyuqghi (d); jobs mint_v5_a-d on
  volume; watchers watch_v2.sh. Results -> malariasimulation_v5 (fetch: runpod_v2/fetch_v5.sh; 326 runs by 17:34, ~47/min -> done ~20:15 AWST, ~$11).
  Prepared: emulator_v5.R (te(log_eir, s_n0, q_kill, log_g), K_EFFECT env, default 6,5,4,4; untested). Feeding agent:
  make_net_draws_v5.R DONE -> results/net_draws_f3a_splPDENL_v7_feedpw3.csv (types pyr, dual, pbo_east, pbo_west; s_, q_,
  dn0_, rn0_, gamman_). gamman fitted to d_n0(A) (dn RMS <= 0.04); pyr half-lives long (median 12-19 y; 18% > 25 y, clamped)
  because entry rises as the net ages; rn(A) vs model RMS up to 0.09 (dual), floor fixed 0.619 vs per-draw 0.42-0.79.
  4 pyr rows at k <= 0.02 have s up to 0.52 (> 0.5 design; clamp). Composition figures (bioassay + age at k 50%) done.
  NEXT: fetch (adapt fetch_v2.sh), emulator in (log EIR,
  s, q, log gamman), draws of (s, q, gamman) per net type from feedpw3 (decay fitted to killing), curves, Fig 5.
### Scoped (5 Dec 14:10 AWST), superseded by v5: fourth simulation design with our dn0/rn0 as inputs
- Inputs per net (dn0, rn0, gamman) + log EIR -> 4-D emulator per stratum (was te(log_eir, m, log_g), k 8/6/5; held-out
  y RMSE 0.027, share RMSE 0.0069). Plumbing exists (run_malsim_group.R takes dn0/rn0/gamman_days directly).
- Design: same 320 burn-ins (log EIR, seeds; states are deleted after each group, so burn-ins re-run), retention v3;
  nets by scrambled 3-D Sobol over (fed share s = 1 - dn0 - rn0, killed share of blocked q = dn0/(dn0+rn0), log
  half-life), domain covering OUR values and Churcher's mapping (so the same emulator gives the Churcher comparison).
  Stage 1: 24 nets per burn-in (8,000 runs, ~1.8x the v3 cost, ~US$7 RunPod); 5-fold CV; extend the Sobol sequence to
  36-48 nets (~US$10-13 total) only if CV error is clearly worse than v3.
- DECIDED (Nick 5 Dec ~14:20, hut part SUPERSEDED ~15:20 by 100% East): field dn0/rn0 = AVERAGE of West and East African hut values; rnm = OUR untreated-net
  repelling (fixed, not 0.24); gamman fitted to killing as now. Launch once the hut model is chosen.
- EHT review page (artifact 7RFjSBmcWa5hz5c41dciXj) REPUBLISHED 14:24 AWST 5 Dec (v 1796451899-7da5): hut outcomes
  (entered, hut-nights, fed, exited + flags/quotes) on 293 arms; 68 marks kept (backup db_backup_2026-12-05.json). Build from
  the REPO copy analysis/hut_model/review_artifact/ (the ~/ir_cube_checks copy is stale). Page already showed data_v7.

### Hut model
- Main (published so far) fit: share_v1/fits/f3a_splPDENL_v7.rds (spline, era, product effects, ell_D=1, DM counts).
- Behaviour extension (dual_ai/feeding/, NOTES.md decisions 1-13+): every arm extracted (data/arms_outcomes.csv: fed,
  entering + hut-nights, exiting; extraction flags count / derived_pct / compilation / not_reported). joint_cond.stan
  switches (all default off = main exactly): feed (1 multiplier form, 2 hazard form), deter (1 per-experiment entry, 2
  site/trial/experiment entry), exitl (unusable: exit means different things by hut type), beh_split (separate
  chlorfenapyr scaling), fed_pow (power link), fed_rho_hut (overdispersion by hut design), net_decay (T_net), chf.
- BEST SO FAR = feedpw2: P(fed) = exp(-[exp(alpha_f[hut] + site + trial) + lam_fed (E H0_nonchl)^gam + lam_fed_c (E Hc0)^gam]),
  E = mortality exposure (shared), gam 0.54 (0.44-0.65); deterrence NB with entry rate site/trial/experiment REs.
  Mortality: adjusted failures 0/0/1/0/2/2 (main 1/0/0/0/0/0); pyr-only 72 h passes; g(k) 0.11/0.21/0.61 (main
  0.11/0.18/0.49); T_pyr 10.2 (main 6.4). Feeding: aged nets 0.05 only; Ifakara + 2 trials (dual_w10,
  pbo_allossogbe2017_cove) adjusted; PIT hump (also in mortality and entering; no trend with n or hut-nights -> no
  variance inflation by nights). Entering passes everywhere.
  dn0/rn0/sn0 (k=50%, West huts): pyr 0.21/0.44/0.35, dual 0.54/0.35/0.12 vs Churcher chain 0.16/0.75/0.09, 0.41/0.58/0.01.
- DECISION Ifakara merge (Nick 5 Dec): all 3 Ifakara-hut trials (dual_w22, dual_w23, pbo_alou2026_Lupiro) are ONE site
  (Lupiro, Tanzania) -> Ifakara effect identified by one site, confounded with the site effect; new-trial check redraws
  the site effect and overpredicts a 'new Ifakara site'; KS treats 17 arms of one site as independent. Merged into East
  African; Lupiro's low feeding carried by its site/trial effects. Do not undo.
- Nick: no spline for the killing-feeding relation unless essential. Exploratory T_net: no change (not adopted).
- Cone analysis DROPPED (not in supp). Standard residual scripts now accept _v7_tnet/_feed* fit names (fit_data.R,
  plot_net_types_cond.R; pit_hist.R, pit_covariates.R, RESID=1 plot_net_types_cond.R).

### Fig 5 (MAIN = third design: net retention half-life 2.5 y, kappa 20; Nick 5 Dec)
- sim-curves (not pushed): ef2b9ac etc. figures/epi_impact.png = v3 pinned 10th/90th; epi_impact_averaged_map.png (supp);
  v2 (Tan 1.78 y) and v4 (3.5 y) renders are supplementary; MINT figure renamed epi_impact_churcher_cases_prevalence.png.
  Layout: A coverage, B ratio panel (green band, grey dashed quantile lines matching the map percentiles, drop lines),
  C effectiveness over time with two dashed break-even lines at the map percentiles (y from 50%), D/E maps large.
  PINNED_Q env (default 0.1,0.9). Language: never 'better buy'/'favouring'.
- Results v3: k* median 4/7/8/6/5/4/1 % (PfPR 5-60%); maps 10th pct 6/6/48/23/17, 90th 100/0/0/0/0, averaged
  14/33/53/0/0 (% PAR: pyr>=90/pyr>=75/unc/dual>=75/dual>=90). v2: k* 24-37; v4: k* 0.
- Decay: gamman fitted to OUR hut killing above background (DECAY_FIT=net; protection refit reverted); draws
  f3a_splPDENL_v7_r25 (and _r35, Tan _v7). Ratio panel: fig5_v2/ratio_panel.R (SIM, DRAWS env).
- Tornado (fig5_v2/, not in a repo): on v3; tornado.png, tornado_pinned.png (10th/90th), tornado3.png (10th | averaged |
  90th, ranked on averaged, baseline in place). Items incl. Net retention 1.8/3.5 y, MINT decay convention, e*, biting,
  product, prevalence, seasonality, emulator error.
- Explanatory figure (fig5_v2/explain.R) DEFERRED (Nick: no titles, x = bioassay SURVIVAL, one age plot; continuous age
  needs monthly sims).
- Sims: designs v2/v3/v4 (4160 runs each) in mint_sim/results/malariasimulation_v*; code on epi-impact (2ee711b);
  pods all deleted (runpod_v2/pods.log; retention round ~$5.60).

### Research done (notes in dual_ai/<folder>/NOTES.md)
- net_retention/: cohorts (PMI durability) 2.5 y main, range 1.8-3.5; Tan/MITN short because reported distributions are
  the inflow with no delivery loss (Bhatt 2015 eLife decision); use-map bias small (-1.5 pts access): no adjustment.
- distribution_cycle/: 3-y cycles kept (shorter cycles rare; trend to longer gaps).
- breakeven_lit/: no published e*-like ratio; MINT cost formula gives e* 0.826 (ours 0.829); MINT grid mean r 0.74.
- malsim_calibration/ + doc/malsim_calibration_review.md (epi-impact repo, uncommitted, indexed in
  doc/SUPP_DRAFTS_README.md): human params fitted without nets; vector params from entomology; swapping net params is
  safe; draft methods caveat.

### Other pending
- Copy working-folder code (joint_cond.stan switches, scripts) to the repo; code review; PR #76 update (show Nick text).
- Methods draft doc/supp_net_simulation_draft.md must be updated (protection fit reverted, retention 2.5 y, design v3).
- Possible check: break-even under Churcher mapping vs our dn0/rn0 (needs new sims).

## STATE OF 4 Dec 2026, late (history; superseded by the 5 Dec CURRENT STATE above)

### Hut model in use
- Fit `share_v1/fits/f3a_splPDENL_v7.rds`: data_v7, spline k form, era shift (mu_x, mu_f; predictions at era 0),
  whole-net product effects nu_p (survey-weighted over products for net-type predictions), ell_D = 1 (dropped),
  half-lives T_pyr, T_PBO, T_chl, Dirichlet-multinomial counts, reparameterised sampler (adapt 0.8). All residual
  facet tests pass at the adjusted level. Model doc: ~/Dropbox/github/ir_cube_epi_impact/doc/supp_hut_trial_model.md.

### k-form comparison (Nick: spline MAIN; linear simpler; Churcher fixed + refit = demonstration; power DROPPED)
Log ML, PBO arms excluded (share_v1/results/kform_evidence_v7.csv): spline -1439.9 (0.7), linear -1444.6 (0.8),
Churcher fixed -1459.3 (1.3), Churcher refit with their priors -1458.6 (0.9; 127 stepping-stone divergences, all
in steps 1-5). Churcher model = their exact curves P(k) log-logistic (a, b), D = inv_logit(alpha_1 + alpha_2 P) as
hazards -log(1 - curve), treated arms NO background (their curves are total hut mortality), untreated arms keep our
background, no product effects (joint_cond.stan option chf 1/2). Refit posterior: a 0.37, b 5.2 (1.4-72), alpha_1
0.65, alpha_2 -0.49 (their dual-AI curve goes flat on our data). Dashed Churcher curves in figures: no background.
TODO: k-form figure (plot_kform_panels.R) with columns spline, linear, Churcher fixed, Churcher refit (curve code
for the two chf columns still to write).

### Cone analysis DROPPED (Nick, 4 Dec late): not in the supp; dual_ai/cone_decay/ deleted. (Standalone cone T_pyr
was 1.6 y vs hut 6.4 y; hut controls checked: aged pyrethroid-only arms are well above their own untreated arms.)
### Exploratory only: T_net (Nick, 4 Dec late) — NOT to replace the main fit
f3a_splPDENL_v7 plus one overall net decay on every net's whole hazard, H_a 2^(-A_a / T_net), T_net ~ LogNormal(log 2, 1)
(as the chemical half-lives); hut data only. Agent fits it once (RunPod) to see whether behaviour changes. Main fit stays.
RESULT (pod 23:38-23:51 AWST, ~$0.06): T_net 7.9 y (3.3-31), not prior-driven at the low end; chemical half-lives
lengthen (T_pyr 9.3, T_PBO 1.1, T_chl 1.2), combined pyrethroid 4.0 y (2.3-8.6), PBO 1.0, chlorfenapyr 1.0; curves
within 3 points (max at k=90%, 3 y: pyr 35% -> 30%); mean hut ll -1622 -> -1624; residual verdicts unchanged in
substance. Conclusion: no change to the main fit. Files share_v1/tnet/; switch net_decay in joint_cond.stan (0 = main).

### Nick away ~10 h from ~23:50 AWST 4 Dec (back ~10:00 AWST 5 Dec): when the net-retention research agent (dual_ai/net_retention/) returns, I
pick a main retention estimate + interval (most reliable evidence, not average opinion) and run the needed
malariasimulation runs ON THE BOX ONLY (no new RunPod pods: Nick can't approve them). The already-approved T_net pod
finishes and is deleted by its agent. Ratio panel (B) being added to pinned Fig 5 by the figure agent.

### Net retention (decided by me overnight under Nick's authorisation, 5 Dec 00:05 AWST; for Nick to review)
Research: dual_ai/net_retention/NOTES.md. malariasimulation's 5 y exponential = uncited Griffin 2010 assumption; Tan's
1.78 y = crop-reconciliation residual (absorbs distribution leakage) -> low end. Main: prospective all-cause cohorts of
campaign nets (PMI durability monitoring, pooled median 2.50 y, 2.20-2.84; 37% left at 3 y; dual-AI trials 1.6-2.4 y):
compact sigmoid half-life 2.5 y, kappa 20 (logistic_half_life 912.5 d). Interval 1.8-3.5 y (country spread).
Runs (box only): design_v3 (2.5 y) = design_v2's first 20 of 40 log EIRs per stratum x 12 nets, same burn-ins/seeds
(160 burn-ins, 2080 runs; ~103 core-h full design was too long for the box), tmux mint_v3 from 00:05 AWST, 12
workers, 20G; then design_v4 (3.5 y) chained in tmux mint_v4. Low end = existing v2 (Tan 1.78 y). Reduction check:
emulator on v2's same subset (malariasimulation_v2sub, symlinks) vs full v2. Decay refit with retention weights
2.5/20: net_age/decay/decay_draws_net_r25.csv (DECAY_FIT=net). Scripts: design_v3.R [h] [file], run_v3.sh,
run_design.sh (DESIGN, SIMDIR), emulator_v2.R/curves_v2.R take SIM (and DESIGN) env.
00:25 AWST: box runs ~4.1 runs/min -> v3 done ~08:30 AWST; v4 (3.5 y) cut to 10 log EIRs/stratum (80 burn-ins, 1040
runs, ~4 h, chained). Half-design check (Tan runs, same 160 burn-ins): emulator share RMSE 0.0087 (full 0.007); k* at
PfPR 5-60% 30/34/38/37/36/33/22 vs full 24/33/37/35/32/30/21 -> reduction adds ~1-6 points at low PfPR. Decay refit
with 2.5 y retention weights: half-lives unchanged (dual 1.85 vs 1.84 at k=0.5). Draw set f3a_splPDENL_v7_r25.
After v3: SIM=malariasimulation_v3 DESIGN=design_v3.csv emulator_v2.R; SIM=... curves_v2.R f3a_splPDENL_v7_r25;
SIM=... DRAWS=f3a_splPDENL_v7_r25 ratio_panel.R; render Fig 5 (sim_runs row v3 added, uncommitted).
06:00 AWST (Nick back, approved pods): box had 1756/2080 of design_v3 (I misjudged its speed and briefly stopped it;
resumed 05:59 from its state, tmux mint_v3, log malariasimulation_v3_resume.log). Pods (runpod_v2/pods.log, $0.96/h
each): mint-v3-b pnc2hhs6f2exqh = design_v3full.csv burn_in_index 21-40 -> completes the FULL 2.5 y design in
results/malariasimulation_v3; mint-v4-a vu44wgbxvdyigr, mint-v4-b nwtoxoxmcv1z6d = full 3.5 y design (design_v4.csv, 40
EIRs) -> malariasimulation_v4. One watcher each (watch_v2.sh); fetch with s3.sh sync of
s3://x48lck7qih/mint_v2/checks/mint_sim/results/malariasimulation_v3|v4/. Emulator for v3 then on DESIGN=design_v3full.csv.

### RETENTION RESULTS (5 Dec ~08:30 AWST): full designs v3 (2.5 y) and v4 (3.5 y), 4160 runs each, emulator share RMSE
0.0069 both. Median k* (%) PfPR 5/10/20/30/40/50/60: Tan 1.78 y (v2) 24/33/37/35/32/30/21; 2.5 y (v3, draws _r25)
4/7/8/6/5/4/1; 3.5 y (v4, _r35) 0/0/0/0/0/0/0 (95% upper 30-73). Mechanism: longer retention weights older nets;
pyrethroid hazard decays slowly (~6 y) while the chlorfenapyr advantage is gone by year 3 (PfPR 30%, k=0: e/e_d =
0.56/0.71 at 1.78 y, 0.58/0.70 at 2.5 y, 0.60/0.71 at 3.5 y; ratio 1.27/1.20/1.18 vs break-even 1.206). Maps (% PAR):
see chat 5 Dec. sim-curves 2fa1c64 (v3), next commit v4; epi-impact 2ee711b. Pods total ~$5.60, all deleted.
DECIDED (Nick 08:40 AWST): MAIN Fig 5 = v3 (2.5 y), maps 10th/90th; v2 (1.78) and v4 (3.5) supplementary. Figure
agent: main-file switch + tornado rebased on v3 (single + two-column 10/90) with a 'Net retention' item.
NEW (Nick): feeding-success likelihood: agent extracting blood-fed counts per arm (dual_ai/feeding/) and adding an
optional likelihood to joint_cond.stan: P(fed) = p0_trial * exp(-lambda_f H_a), shared hazards and trial effects,
own scaling and overdispersion; fit on the box only, end to end without Nick.
RESULT 10:14 AWST (dual_ai/feeding/NOTES.md): all arms extracted (arms_outcomes.csv: entering + hut-nights 274 arms,
fed 270, exiting 258). Switches feed/deter/exitl/beh_split in joint_cond.stan (off = main exactly). Primary feedsplit
(mortality+feeding+deterrence, chlorfenapyr scaled separately): lam_fed 1.17 (pyr/PBO part) vs 0.18 (chlorfenapyr);
feeding obs/pred r 0.93. BUT mortality worse: pyrethroid-only 72 h deaths overpredicted (adjusted failure 4-6/6 seeds;
0.05 failures 18 -> 24.5): behaviour pulls the shared pyrethroid hazard up. Exiting unusable (meaning differs by hut
type). p0/c per experiment (89 blocks). Our dn0/rn0/sn0 at k=50% vs Churcher chain: much less repelling, much more
feeding (pyr sn0 0.29 vs 0.08). Open for Nick: should behaviour move the mortality hazard; p0 by hut design; aged nets
feed less than predicted.
feedhz (feed 2: hazard-form baseline alpha_f[hut design] + own site/trial REs; exposure on insecticide term only) and
feedhz2 (+ deter 2: entry rate site/trial/experiment REs), 12:01 AWST: hut-design feeding misfit fixed; all entry
residuals pass; baseline untreated fed 0.52/0.31/0.17 (West/East/Ifakara). STILL: g(k) +25-30%, T_pyr 9.9, pyrethroid-only
72 h deaths fail adjusted in 5-6/6 seeds; aged nets feed less than predicted; feeding PITs hump-shaped (BB too wide for
many arms). Proposed next: power link on the feeding insecticide term (exp(-E lam H0^gamma_f)).
feedpw2 (power link + rho_fed by hut design + deter 2; feedpw killed as superseded), 12:51 AWST: gamma 0.54 (0.44-0.65);
mortality adjusted failures 0/0/1/0/2/2 (main 1/0/0/0/0/0); pyrethroid-only 72 h no longer fails adjusted (median p
0.0027); aged pyr p 0.005; g(k) 0.11/0.21/0.61 vs main 0.11/0.18/0.49; T_pyr 10.2. Feeding: aged nets 0.05 only;
Ifakara (17 arms) and 2 trials adjusted; PIT hump remains (too narrow tails). Entering passes. dn0/rn0/sn0 at k=50%
West huts: pyr 0.21/0.44/0.35, dual 0.54/0.35/0.12 (Churcher chain 0.16/0.75/0.09, 0.41/0.58/0.01). Nick: no spline for
the killing-feeding relation unless essential.
DECISION (Nick, 5 Dec ~13:30 AWST): Ifakara huts MERGED into East African for the feeding baseline (alpha_f by hut design).
WHY: all three Ifakara-hut trials (dual_w22, dual_w23, pbo_alou2026_Lupiro) are at ONE site, Lupiro (Tanzania), so the
Ifakara hut-design effect was identified by a single site and confounded with the Lupiro site effect; the new-trial check
redraws the site effect and so overpredicts feeding for 'a new Ifakara site' (untreated predicted 0.18 vs 0.04-0.14
observed), and its KS test treats 17 arms of one site as independent. Lupiro's low feeding is now carried by its site and
trial effects. (Mortality's hut-design handling is unchanged.) Runs: feedpw3 = feedpw2 + merge; feedpw3t = + heavy-tailed
(Student-t) random effects throughout. Beta-binomial 'hump': no trend of PIT spread with n or hut-nights (no variance
inflation by nights); the hump also appears in mortality and entering PITs.

### malariasimulation calibration (5 Dec, dual_ai/malsim_calibration/NOTES.md): human parameters fitted (Griffin 2010/2014/
2015) to age-prevalence/incidence/feeding data CONDITIONAL ON SITE EIR, with NO nets in the model; vector parameters
from entomology (larval to adult catches); nets entered only transmission-intensity calibrations (site files) and RCT
comparisons (no net-effect scaling fitted). Our EIR set pre-intervention (burn-in without nets) -> unaffected. Swapping
in our feeding/repelling conflicts with no calibration; ratio of cases averted depends on absolute net effects
(nonlinearity). Caveat wording drafted there. Cheaper check: R(P0) under both parameterisations (needs sims).

### Fig 5 (simulations, second design) — ~/Dropbox/github/ir_cube_sim_curves (branch sim-curves) + mint_sim/
- Setup (Nick agreed): one mass campaign to 60% use, cases over 3 y (3-y cycle KEPT; distribution_cycle/ research:
  shorter cycles rare, trend to longer gaps), rnm 0.24, Tan et al. 2026 MITN logistic retention (half-life 1.78 y,
  kappa 18.6, crop-weighted medians of run 08 country LLIN posteriors; net_age/loss_curve/), dn0 = net_params(m0)
  (malariasimulation/Churcher convention, background in dn0: OUT of scope), PBO by UN M49 region (Eastern +
  Southern Africa + Sudan -> phi_E; else phi), decay gamman per draw x net type x k fitted by WLS (age weights = Tan retention) to OUR
  HUT KILLING above background, dn(t) - dn_bg (DECAY_FIT=net; draw set f3a_splPDENL_v7); the sim decays all of dn0
  to 0. Nick 4 Dec late: the protection (dn + rn) refit was REVERTED: rn comes from Churcher's mapping, not our data;
  it overstated dual-AI killing (hut m at k=50%, 3 y: 0.33 vs ours 0.24; killing fit 0.18; RMS killing fit 0.02-0.03
  dual, 0.01 pyr). Prot outputs deleted. Repelling is malariasimulation's (rnm 0.24), out of our scope.
- Design v2: 320 burn-ins x 12 nets over (m, log half-life); emulator te(log EIR, m, log gamman), held-out RMSE
  0.026 (commits 9a879dc, 567e1c0 on epi-impact). Per-year emulator in dual_ai/fig5_v2/.
- Results (killing fit; prot numbers superseded): k* 21-37% (PfPR 5-60%); being rerendered. Panel C draws-averaged (supp): dual >=75 82%, uncertain 15%. Main
  figure: two maps at the 10th and 90th percentiles of the hut-model posterior of the break-even (resistance
  uncertainty only). Tornado (emulator-only, supplement): 100% stacked bars of the five classes, ALL rows ranked by dual-AI >=75 share
  (highest top), baseline in its place in that ranking (Nick).
- IN PROGRESS (agent): Fig 5 layout A/B stacked left, C/D full height right, panel C legend EXACTLY as agreed,
  NO map labels (scenarios in caption); tornado as 100% stacked bars of the five probability classes, baseline
  middle row. Nick: change nothing else in Fig 5.
- LATER (Nick: too many changes now): explanatory figure (no titles; x = bioassay SURVIVAL; one age plot, both net
  types; continuous age needs monthly sim outputs (rerun ~$3.5) or interpolation — decide later).
- Methods draft doc/supp_net_simulation_draft.md (agent-written) must be updated to the protection fit and checked
  before showing Nick inline.
- Adversarial review: dual_ai/review_bias/REVIEW.md. Out of scope (Nick): RCT calibration; background-in-dn0.
- Language (Nick): never "better buy" or "favouring"; probabilities, "more cost-effective".

### Other pending
- Copy working-folder code (joint_cond.stan options era, prod_net, chf; drop pyr_form 4 and fix_chain; pit fixes;
  fit_data.R; plot scripts) into the repo; code review; PR #76 update (show Nick the text first).
- Data_v7 review by Nick (review page version 1796378652-cb71).

## Earlier state (4 Dec 2026, 15:50 AWST) — superseded by CURRENT STATE above

Chosen model (Nick, 4 Dec): share_v1/joint_cond.stan with
- Dirichlet-multinomial counts (dm = 1): (d24, d72 - d24, n - d72) ~ DirMult(n; kappa [f m72, (1 - f) m72, 1 - m72]),
  evaluated as BB(n, m72; rho_h) x BB(d72, f; 1 / (1 + kappa m72)); one-timepoint arms as the margins.
- Spline pyrethroid hazard g(k) (pyr_form 5); PBO-restored phi_r (g(1) - g(k)) by region; chlorfenapyr eta_chl;
  half-lives per chemical; ell_B; ell_D = 1 (dropped by Nick 4 Dec: p of the one borderline facet is within Monte
  Carlo error, median 0.002 with and without ell_D over 6 seeds).
- Era shifts (era_eff = 1): trials before 2015 (e_j = 1) get mu_x on log exposure and mu_f on logit 24 h share,
  N(0, 1) priors; predictions at e = 0. Both clearly non-zero (~1.1, ~1.0): keep both.
- Product effect on the whole net hazard (product_eff = 1, prod_net = 1): exp(nu_p), nu_p ~ N(0, sigma_nu^2),
  sigma_nu ~ N+(0, 0.5). Net-type predictions: survey-weighted average over products of the proportion killed
  (procurement/survey_product_weights.csv, DHS/MIS 2017-22 pooled; products not in huts draw nu). Per-product
  durability: not estimable (aged arms only for IG2, Interceptor, Olyset Plus, PermaNet 3.0).
- Current fit: f3a_splPDEN (data_v6): 0 adjusted test failures (facets 14 / 101 at 0.05; trends 1 / 12); 10 divergences.
  PermaNet Dual high residuals = its 2 trials are high-exposure trials (all treated arms high), not a product effect.
  Species (pit_species.R): no adjusted failures; funestus pyrethroid-only/PBO arms slightly overpredicted (11 trials,
  East Africa/Cameroon). 24 h share by net type (pit_share_type.R): all pass.
- Model doc updated (doc/supp_hut_trial_model.md, uncommitted): DM likelihood, era shifts, product effect, "pulse"
  wording removed. ell_D wording waits for the trim decision.

Running / next, in order (Nick, 4 Dec):
1. Sampler agent (share_v1/sampler/, NOTES.md): reparameterisations / sampler settings for f3a_splPDEN, same model,
   no prior changes without Nick. Cap ~2 h.
2. PDF agent: Nick's 9 PDFs + all other downloaded PDFs consolidated into ~/Dropbox/github/ir_cube/data/raw/papers/
   (gitignored, never commit; INDEX.csv); every review-page entry checked against full text with the agreed rules
   (rule 2; N not printed -> missing then infer_sample_size(); conditioned-sample drop; Mosha 2008 / Nash 12 drop to
   confirm); review page updated keeping all of Nick's marks; _v7 Stan data regenerated if data_v7 changes.
3. Then fit f3a_splPDEN_v7 (data_v7: data_v6 + Nash 12 conditioned drop + 30 imputed N + 9 nearby exclusions +
   PDF-check changes) with the sampler agent's recommendation; check all tests pass.
4. DONE: ell_D dropped. CURRENT FIT = f3a_splPDENL_v7 (data_v7, reparameterised, adapt 0.8; 1 divergence; 0 adjusted
   failures in Monte Carlo terms). Doc already describes ell_D = 1. NO split-year sensitivity run (Nick).
4b. Net age for the map and the single ratio figure (green k-form figure stays at new nets): mean age / age density
   of nets in use from Tan's MITN net-loss function under a 3-year cycle (agent; net_age/); fallback 1.5 y.
5. Then: k-form comparison by marginal likelihood (PBO arms excluded); figures incl. Fig 5 with product weights;
   supplement (product-effects table results/product_effects_<fit>.csv, era term, durability limits); copy working-
   folder code (era_eff, prod_net, pit_hist era fix, plots) into the repo; code review; PR #76 update.
Nick to review later: data_v7 changes on the review page (Nash trial 8 rows + koudou2011 changed after his marks).

Literature (time_points/design_history/): REPORT.md (holding time 24 h throughout since 2005; hut design),
HYPOTHESES.md (2015 shift; nothing convincing: resistance-intensity and manufacturing explanations weak, control
mortality fell from 2017), RELATED_MODELS.md (no study does latent k + per-chemical hazards + products + DM 24/72 h;
in progress: Denz et al. bioRxiv, Fairbanks et al., Martin 2026 new hut data).

## The model (decided by Nick, 2 Dec) — SUPERSEDED by Current state

Definition: `~/Dropbox/github/ir_cube_epi_impact/doc/supp_hut_trial_model.md` (branch epi-impact, untracked file,
updated 2 Dec), "Insecticide hazards" section; code `joint_v5.stan` (header comment documents every option).

- Per-chemical hazards, composed into net hazards:
  - pyrethroid λ_pyr = (η0 + η1 k) 2^(−A/T_pyr), linear in bioassay mortality k (matches the IR cube's linear
    scaling; Nick favours it);
  - PBO λ_PBO = φ_r η1 (1 − k) 2^(−A/T_PBO), with **φ_r by region**: West and Central (Benin, Burkina Faso, Cameroon,
    Côte d'Ivoire, Nigeria, Togo) and East (Ethiopia, Tanzania, Uganda); kdr (target site) is more common in the west,
    and PBO counters only metabolic resistance;
  - chlorfenapyr λ_chl = η_chl 2^(−A/T_chl);
  - nets: P = λ_pyr; B = ℓ_B λ_pyr + λ_PBO; D = ℓ_D λ_pyr + λ_chl.
- **ℓ_D fixed at 1 in the main model** (Interceptor G2 has half Interceptor's pyrethroid, PermaNet Dual more than
  PermaNet 2.0; fixing at 1 is more general downstream). Sensitivity: ℓ_D estimated, LogNormal(0, 0.5²) (median 1).
- Pulse H = E Λ; 1 − e^−H killed by 72 h, share H/(H + κ) of them by 24 h; background e^α by 24 h, (1 + δ0) e^α
  by 72 h. **This 24/72 h part is under review (see open problem 1).**
- Options in common.R: ell_dual (0 main), phi_region (1 main), drop_pbo, pyr_form (0 linear main; 1 mixture;
  2 equal resistance −log(1 − k); 3 **log hazard linear in Φ⁻¹(k)**, the kept sensitivity form). The probit form was
  tried and dropped (Nick, 2 Dec).

Main fit: `fits/v5_ell_dual0_phi_region.rds` (0 divergent, max Rhat 1.008). ℓ_B 1.79 (1.38–2.19); φ west 0.13
(0.01–0.36), φ east 0.42 (0.14–0.85), P(east > west) 0.98, Savage-Dickey log BF equal vs differ −0.8; half-lives
pyrethroid 4.4 y, PBO 0.8 y, chlorfenapyr 0.95 y. Sensitivity `fits/v5_ell_dual1_phi_region.rds`: ℓ_D 1.21
(0.46–2.60), ≈ prior; nothing else moves.

k-form evidence (drop_pbo=1, ℓ_D = 1; `ml/evidence.csv`), log ML: linear −957.8; mixture −956.1; equal resistance
−953.3; log hazard in Φ⁻¹(k) −949.9 (+8.0 ± 0.6 over linear; a −0.97, b 1.31 (0.91–1.85)). **Nick: keep log hazard as
the sensitivity; don't adopt it until the 72 h misfit is fixed.** Caveat: fitted k of arms (esp. those without
bioassays) moves with the form, so part of the gain is relocation of arms.

## Open problem 1: the 72 h misfit (top priority)

Nick's reading, agreed: below 25% bioassay mortality the 24 h pyrethroid-only arms sit near the curve, the 72 h arms
scatter far more, both ways (`figures/pyrethroid_24_72_*.png`, `figures/dual_24_72_*.png`). The 24 h fit does not need
the between-trial error; the 72 h data do, so the one exposure variance is inflated by the 72 h trials (24 h arms
over-covered: 8% outside the central 80%). So the dual-AI curve's dependence on k is not informed by dual-AI data; it
is a projection from other nets and assumptions. Don't argue it away with error terms.

Facts so far (`plot_split.R`, `figures/split/`):
- Arms with both time points (76 arms, 15 trials, k < 60%): 24 h survivors dead by 72 h 6-7% (treated, incl. 12
  dual-AI, mostly aged), 1.5% untreated; the fit's implied late background (δ0 ≈ 0.9) is 4.5%, too high.
- 72 h-only trials are 2017 on; 15 of 22 are the Churcher 2024 compilation (no bioassays: its x is pyrethroid-only hut
  mortality). 65 of 95 new-net 72 h arms (pyrethroid-only + dual-AI) have no bioassay of their population.
- Mean PIT (main fit): 72 h-only/both arms 0.35-0.47, 24 h-only 0.52-0.54.
- Only 1 new dual-AI arm has 24 h: an extraction gap (dual-AI rows were built on Churcher's 72 h rows; joint_v2
  NOTES "Time point: 72 h in both arms"), not a reporting gap.

Next steps:
1. **Running: extraction agent** (time_points/; phase 1 = 24 h and 72 h counts for every arm of the 22 primary
   dual-AI trials, 33 new dual-AI arms; report; then phase 2 = the Churcher compilation trials' source papers, to be
   sent on by message once phase 1 reports). Data_v5 is not edited by it.
   Phase 1 DONE (2 Dec afternoon; time_points/time_points_primary.csv, NOTES.md, rise_24_72_by_type.csv,
   d72_disagreements.csv): 20 of 33 target dual-AI arms (15 of 22 trials) now have both time points (17 printed, 2
   Sovegnon 2024 from Figshare per-mosquito data, 1 Camara 2018 read from a figure); 13 arms (7 papers + Kibondo
   2022 hut-design arms) genuinely lack 24 h. Share of 24 h survivors dead by 72 h, new unwashed nets, pooled
   (median): untreated 2.6% (2.8%), pyrethroid-only 7.2% (10%), PBO 5.0% (14%), dual-AI 12% (17%); Sovegnon trial 1
   is extreme (untreated 1% -> 51%). Camara 2018 arms.csv d72 (from compilations) disagree with the paper: untreated
   89 vs 56, Interceptor 59 vs 50, Interceptor G2 278 vs 272. N'Guessan 2016 arms.csv d24 (Nash database) not in the
   paper. Phase 2 (Churcher compilation source papers, plus their bioassays) sent 2 Dec afternoon.
   Phase 2 DONE (2 Dec afternoon; time_points_churcher.csv, bioassays_churcher.csv, rise_24_72_by_type_combined.csv):
   13 of the 15 Churcher compilation trials are unpublished data (Churcher 2024 appendix: "available on request"),
   untraceable: 72 h only, no bioassays (dual_w2, w4-w9, w11, w12, w14, w16, w17, w18). dual_w15 (row 21) = Martin
   2024a An. gambiae, first three hut trials of the 12-month round (exact); dual_w13 (row 19) = same, An. funestus
   (probable): both DOUBLE-COUNTED with phase-1 trials dual_w26/w27. No WHO tube bioassays in any phase-2 trial.
   Combined rise = phase 1's. DECISIONS FOR NICK: drop dual_w13/w15; Camara 2018 d72 corrections; N'Guessan d24;
   Sovegnon trial 1 (untreated 1% -> 51%); whether to keep the 13 unpublished Churcher trials.
   NICK'S DECISIONS (2 Dec, ~16:40 AWST): drop dual_w13/w15 (duplicates); Camara 2018 d72 = paper values; N'Guessan
   2016 d24 = paper values (deaths at collection); Sovegnon trial 1 kept pending an explanation of its holding
   conditions and what excluding it loses; KEEP the 13 unpublished Churcher trials (they inform between-net-type
   differences) but check their residuals so the bioassay prior isn't letting them pull k too far; ADD all new 24 h
   counts to the model data. Agent running: builds joint_v4/data_v6 (data_v5 untouched), explains Sovegnon trial 1,
   and updates the review page.
   **NICK'S REVIEW OF THE EXTRACTIONS IS STILL PENDING** on the review page (artifact "EHT data review",
   https://claude.ai/artifact/7RFjSBmcWa5hz5c41dciXj; marks in its database, layout in
   ../review_artifact/DB_LAYOUT.md). The agent adds the 2 Dec data to it without losing his marks (backup
   review_artifact/db_backup_2026-12-02.json; rows changed after his review flagged). Results are provisional
   until his review is done; re-check every changed row he had marked.
   data_v6 BUILT (2 Dec ~16:50 AWST; joint_v4/data_v6/, build_data_v6.py, changes.csv, candidate_arms.csv):
   75 trials, 311 arms; 27 new 24 h counts; Camara and N'Guessan corrected; no d24 <= d72 <= n exceptions.
   Review page republished 16:48 AWST with the 2 Dec data (filter "New 2 Dec"); Nick's 15 row marks + 2 paper
   entries intact; none of his marked rows changed. Sovegnon trial 1: same holding method as trial 2; a die-off in
   holding in weeks 4-6 (151 of 167 untreated 72 h deaths; deaths on days 2-3 in every arm); dataset reading
   correct. Excluding it loses U52, D15 (new Interceptor), G25 (2 y Interceptor), A16 (new IG2); its 3 pooled
   bioassays would move to dual_w19. NICK TO DECIDE.
   Evidence (2 Dec evening, Figshare per-mosquito data): trial 1 untreated 0.6% (2/325) dead at 24 h, 51% (167/325)
   at 72 h, all on days 2-3 (42 + 123); weeks 1-3 31% (16/51), weeks 4-6 55% (151/274), when catches rose from 8-30
   to 64-110 per week; temperature 29-33 C, as trial 2. Trial 2 untreated 12% / 20%. Highest untreated 72 h in
   data_v6 (median 6% over 72 untreated arms; next Kibondo 2022 exit-trap design arm 42%, 72 h only). Paper prints
   untreated 72 h 44.3% (both trials pooled) without comment.
   Hut-site map: joint_v4_nearby/plot_site_map.R -> figures/hut_sites_map.png.
   Nearby agent: Nick says its job was the pooling range (space, time) and identifiability, NOT k-form Bayes
   factors (my briefing error); redirect brief offered (25/50 km x trial year +-1 / all years; k-interval
   narrowing; conflict with own bioassays; hut-parameter identifiability), awaiting Nick's go.
   NEARBY AGENT STOPPED (2 Dec ~17:00 AWST, Nick; pods deleted, list-pods empty; ~$0.75 spent). Its point was to pin
   down populations' bioassay mortality (esp. rare high-mortality/susceptible ones) so the hut data inform net
   effects on susceptible mosquitoes; I misbriefed it (k-form BFs, ell_D). Finished: 50 km all-years fits in
   joint_v5_nearby/fits (sigma_c 0.48 -> 1.01, eta1 0.71 -> 0.48). Next brief (show Nick first): site-level level +
   trend per hut site, region-specific mean and trend (East/West), small location term; compare populations'
   posterior k with/without nearby at 10/25/50 km, high-k populations separately; do hut curves at high k tighten.
   IR cube posterior as a prior: REJECTED by Nick (circular: this analysis's outputs feed the IR cube rerun, an open
   issue and a motivation for this work). Do not suggest it again.
   STATE AT COMPACTION (2 Dec ~17:15 AWST): Nick wants the next session to sort out the nearby-bioassay work from
   scratch. My explanations of the agent's model (populations, "attached to", the mean over G(o), per-grid-cell
   trends) confused him: write the model with every index defined once, in a short table (what each index runs
   over, with an example), before any results. Open design questions he raised: why a trend per grid cell rather
   than per hut site; separate East/West main trends (likely yes); why 10 km counted as "too sparse" (counts only,
   never tested). Goal, in his words: pool more bioassays to pin down population bioassay mortality, especially
   the rare high-mortality estimates, so net effectiveness (especially dual-AI) on susceptible mosquitoes can be
   estimated. Show Nick the brief before launching any agent.
   After data_v6: refit v5 main (and the k-form sensitivity) on data_v6 (stan_data reads DATA; point common.R at
   data_v6 or add an option), then the residuals of the unpublished Churcher trials and their fitted k vs the
   regional prior.
   DONE 2 Dec ~17:55 AWST (agent). Data version: option `data=6` (common.R; run names end `_d6`; data_v5 fits and
   names unchanged; predict.R/residuals.R/plot_24_72.R pick the data from the fit name, plot_net_types.R takes `d6`).
   Pod job jobs/d6fits (runpod/ = copy of joint_v5_nearby/runpod for joint_v5; cpu3c 8 vCPU, $0.24/h,
   17:37-17:47 AWST, ~$0.04). Fits: `fits/v5_ell_dual0_phi_region_d6.rds` (5.4 min, 0 divergent, max Rhat 1.005,
   min ESS 1047); `fits/v5_ell_dual0_form3_phi_region_d6.rds` (log hazard; 5.7 min, 0 divergent, max Rhat 1.011,
   min ESS 310 on sigma_epsx; a -0.98, b 1.21 (0.78-1.76)). Parameters barely move v5 -> v6
   (`ppc/checks_d6_params.csv`): phi west 0.14 (0.01-0.43), phi east 0.43 (0.14-0.91), P(east > west) 0.98; ell_B
   1.76; delta0 0.89 -> 1.02; kappa 0.05 -> 0.06; sigma_c 0.48 -> 0.40. Residuals
   (`ppc/pit_v5_ell_dual0_phi_region_d6.csv`, `figures/pit_*_d6.png`): within-trial mean PIT 0.47-0.53 in every
   panel; new-population mean PIT (treated arms) with both time points 0.37 -> 0.42, 72 h only 0.46 -> 0.41.
   Churcher's 13 unpublished trials (`ppc/checks_d6_churcher.csv`): no arm outside the central 95% within trial
   (mean PIT dual 0.48, pyrethroid 0.44); fitted k sits ON the no-bioassay prior (medians 0.19-0.25 vs prior 0.22
   (0.07-0.47); implied z -0.45 to 0.49): their hut data do not move k. PBO within-trial PIT by 5 regions
   (`ppc/checks_d6_pbo_regions.csv`): West of Ghana 0.54 (16 arms), East of Ghana 0.48 (24), Cameroon 0.58 (6),
   East Africa 0.47 (22), Ethiopia 0.74 (1): none clearly off, so the East/West split suffices. Figures:
   `figures/{pyrethroid,dual}_24_72_v5_ell_dual0_phi_region_d6.png`, `figures/{fit,resistance,age}_main_d6.png`.
2. With those data: redo the late-death plots (72 h vs 24 h; share of 24 h survivors dead by 72 h, by net type and k).
3. 24/72 h share: NICK (2 Dec evening): the earlier candidates (per-chemical delay, resistance-dependent share,
   post-24 h hazard) are mostly ones he rejected. Want something SIMPLE that fits the data, e.g. a single estimated
   share in place of H / (H + kappa); look at the data first. NEVER claim fit by leaning on a big permissive error
   term. Data look (late_deaths/share_24_72.R, share_glm.R, share_24_72.png; data_v6, 85 arms in 16 trials with both
   time points, d72 >= 5): share of 72 h deaths dead by 24 h, binomial GLM AIC: one share 1871; by net type 1529;
   type + aged 1348; type + log H 1373; by trial 922; trial + type 747. Dispersion 13-16 for every type/age/H form,
   5.9 even with trial. Shares (type + aged): untreated 0.73; pyrethroid new 0.77, aged 0.61; PBO 0.91 / 0.81;
   dual-AI 0.90 / 0.80. Trials range 0.56-0.99. Arms with both time points have bioassay k <= 60%: the share at
   high k is not observed. Next: fit share per net type (and +aged; and a trial-level late background) in the hut
   model on RunPod after the _d6 refit; check by 24 h vs 72 h plots, not by error terms.
   ORDER (Nick, 2 Dec evening): FIRST the nearby-bioassay model (stage 1 -> stage 2 on the _d6 main fit), then redo
   the 24 h / 72 h pyrethroid-only and dual-AI fit plots (figures/net_24_72_<fit>.png, 2x2) with it: most apparent
   misfits are arms whose populations' k is poorly known (wide intervals, or no bioassays). Only then the share fits.
   STAGE 1 DONE (2 Dec 19:02 AWST; nearby_v2/NOTES.md, ~$0.64 RunPod): chosen 25 km +-3 y, LOSO elpd +14.2 (SE 4.3)
   over no-nearby baseline, coverage 0.94; 50 km and all-years worse (sigma_c inflates). Median k interval width ratio
   0.92 (0.84 for the 7 high-mortality pairs, mostly Zeneti/Mabogini 2005-08, already ~0.99). Problems: one c_p shared
   across pyrethroids can't hold dual_w10 (perm 21%, delt 61%, alpha 92%); sigma_g above its N+(0, 0.5) prior.
   STAGE 2 LAUNCHED ~19:10 AWST (nearby_v2/stage2/; RunPod, cap $8): first tests e_{p,i} (population x pyrethroid
   deviation) in the stage-1 model; then hut fits on data_v6 main: (1) new latent structure, no nearby; (2) + nearby
   25 km +-3 y; r_s dropped, sigma_g ~ N+(0, 1) (flagged changes); churcher_* get the mean regional mu/beta.
   Outputs: k per population vs baseline _d6; 2x2 24/72 h figure; hut mortality at k = 0.5/0.9/0.99 by net type
   (the key test); PITs.
   STAGE 2 DONE (2 Dec 20:00 AWST; nearby_v2/stage2/NOTES.md; RunPod ~$0.10, 4-vCPU cpu5c pods, list-pods empty).
   e_{p,i} NOT adopted (LOSO Δelpd -0.4, SE 0.5 at 25 km +-3 y; sigma_e 0.19; dual_w10 alpha-cyp still missed).
   Fits nb0 (structure only) and nb25w3 (+ nearby): 0 divergent, Rhat <= 1.003. Main effect is the STRUCTURE: the
   baseline's r_s kept site differences out of k (Zeneti own 100% -> baseline k 0.75; dual_w10 61-92% -> k 0.15);
   with r_s dropped k follows own tests (Zeneti 0.99). eta1 0.70 -> 0.43, eta0 0.06 -> 0.10. At k = 0.99, 24 h:
   pyrethroid-only 0.52 (0.36-0.71) -> 0.40 (0.29-0.53); dual-AI 0.76 -> 0.72; dual minus pyr 0.24 -> 0.32
   (0.25-0.39). Nearby data add ~15% narrowing of k, little to the hut curves. BUT the 6 high-k pyrethroid-only
   arms (Zeneti 2005-08, Mabogini 2005; k >= 0.94) are 63-95% and 12% dead at 24 h vs curve 40%: held only by trial
   exposure effects (+0.8 to +1.6, -1.0); within-trial PITs can't see it. No dual-AI arm has k above ~0.65. So the
   hut data do not pin down net effects at high k. Figures stage2/figures/net_24_72_nb{0,25w3}.png.
   FOLLOW-UP (20:15 AWST): fit 2 with pyr_form 3 (log hazard in Phi^-1(k); nb25w3_form3; 0 divergent, Rhat 1.004;
   ~$0.02): a -1.23, b 0.74 (0.49-1.02). The 24 h curve now passes through the 5 Zeneti high-k arms (curve 0.80-0.85
   vs 63-95%; exposure effects -0.6 to +0.3 instead of +0.8 to +1.6) but Mabogini (k 0.92, 12%) is further off
   (curve 0.57, exposure -1.46). Steep rise only above k ~0.9, set by these 4 trials. At k = 0.99, 24 h:
   pyrethroid-only 0.40 -> 0.77 (0.54-0.96), dual-AI 0.72 -> 0.88, dual minus pyr 0.32 -> 0.10 (0.02-0.23): the
   form, not dual-AI data (none above k ~0.65), decides the high-k dual-AI advantage.
   Figure stage2/figures/net_24_72_nb25w3_form3.png.
   SHARE FORMS TESTED, STOPPED BY NICK (2 Dec 21:53 AWST; ../share_v1/NOTES.md; RunPod ~$1.03, 11 cpu3c 4-vCPU
   pods, list-pods empty 22:00 AWST). On the stage-2 fit 2 structure: S0 H/(H+kappa) vs constant share pi (S1), pi by
   net type (S2), + aged shift (S3), + delta0 by trial (S4a on S2, S4b on S3); stepping stones over ALL hut arms
   given the bioassays (not comparable with ml/evidence.csv). Log ML (nats, SE), log hazard: S0 -1781.0 (0.5), S1
   -1789.0 (0.6), S2 -1790.6 (1.1), S3 -1788.6 (0.9), S4a -1788.7 (0.7), S4b -1787.3 (0.6); linear: S0 -1785.1
   (0.9), S3 -1795.6 (0.5), S4a -1794.6 (0.8). Every constant share 6-10 nats below S0; S0's H dependence matches the
   Abbott-corrected shares (pyr new 0.80 vs 0.76 obs, aged 0.70 vs 0.63); constant shares sit at 0.90-0.97. All forms
   miss untreated (1/(1+delta0) 0.40-0.49 vs 0.72): delta0 carries treated arms' late deaths (S2: 1188 of 1686 late
   deaths put on background; 803 predicted vs 240 observed in untreated). Added S2u (delta0_T for treated arms):
   delta0_U 0.75, delta0_T 2.15, driven by dual_w27, w19, w26, w31, Nash trial 15; untreated PIT 0.27 -> 0.42.
   S2p (delta0 ~ N+(0, 2)): delta0 1.43, so the prior is not the cause. S2u/S2p have fits only (no stepping
   stones). Net effects at k = 0.5/0.9/0.99 move <= 0.04 between forms. The split is now being worked out from the
   residuals of a conditional binomial model (Nick).
   (Old text:) Then decide the 24/72 h model change with Nick. Candidates (each by Bayes factor; draft as model text for Nick
   first): delayed share per chemical; a 24 h share falling with resistance (delayed pyrethroid death, Viana et al.
   2016 PNAS); an explicit post-24 h hazard proportional to the pulse; δ0 informed by the within-arm data. Nick
   suspects a simpler change to the impulse model or a phenomenological relation; prefer the simplest.
4. Also consider: intensity bioassays (5x, 10x) where discriminating-dose mortality is near the floor; label high/low
   72 h arms by trial to see whether the scatter is concentrated (Churcher compilation, no-bioassay trials).
5. Only after the fix: re-test linear vs log-hazard k forms.

## Other running work

- **Nearby-bioassay agent:** first agent stopped 2 Dec ~16:35 AWST (pods deleted). New stage-1 agent launched
  2 Dec ~17:35 AWST with Nick's OK: bioassay-only model, 5 regions (West/East of Ghana, Cameroon, East Africa,
  Ethiopia with a_s = b_s = 0), site trajectory a_s + b_s, c_p, cell d_l, no r_s; 9 ranges (10/25/50 km x +-1/+-3
  yr/all) + baseline, leave-one-site-out elpd and coverage (high-mortality populations separately); on the box,
  switched to RunPod (Nick: no fits on the box). Output dual_ai/nearby_v2/. Then I assess stage 1 and go
  STRAIGHT to stage 2 (hut data at the chosen range, r_s dropped, flagged) and the high-k net-type test, no stop.
  v5 refit on data_v6 (main + log-hazard, _d6 fits) + residual checks: agent launched ~17:45 AWST on RunPod. PBO share: keep the East/West split; check PBO residuals by the 5 regions on the data_v6 refit.
- **Fig 5 draws run** (tmux fig5draws, in ~/Dropbox/github/ir_cube_sim_curves, capped 14 GB, started 14:33 AWST,
  ~6 h, log scratchpad/draws_rerun/run_draws.log). The epi_impact checkout does NOT hold these code changes.
- The RunPod volume is kept for moving agents' fits off the box (Nick).

## Later (unchanged from joint_v4/PLAN.md unless stated)

- **FINAL STEP, once the model is finished (Nick, 2 Dec): recode the chosen model from Stan into greta and implement
  the model-evidence (marginal likelihood) computation there.** Don't lose track of this. Earlier port:
  ../joint_v4_greta/.
- Redo the dual-AI scenario evidence and supp_dual_ai_scenarios.md with the v5 model (no PBO) once the 72 h fix is in.
- make_draws for v5, then mint_sim curves, then Fig 5 (panels A/B rebuild once the draws run finishes).
- Doc: add a sensitivity section (ℓ_D estimated; log-hazard k form) once results are final; the model doc describes
  the chosen model only.
- PR #76 description to Nick before any push; commit 6f7e88b stays unpushed; #77 rerun.
- Fit-figure fix if wanted: population-average curve with prediction band (curves now are at median exposure).

## Files (joint_v5/)

| File | What |
|---|---|
| joint_v5.stan, common.R, fit.R, stepping_stone.R, run_queue.sh | model, options, fits, marginal likelihoods |
| predict.R, residuals.R | posterior predictive draws per arm; PIT residuals by net type and region |
| plot_net_types.R | fit_*, resistance_*, age_* figures (main, ell_dual_free, linear_no_pbo, log_hazard_no_pbo) |
| plot_24_72.R | 24 h and 72 h panels for one net type and fit (pyrethroid_24_72_*, dual_24_72_*) |
| plot_split.R | figures/split/: 72 h vs 24 h, late deaths vs k, trials by reporting and year |
| fits/, ml/evidence.csv, ppc/ | fits, log marginal likelihoods, PIT tables |

## 2 Dec, 22:xx AWST — 24/72 h split from residuals (share_resid/)
Nick: discern the split from residuals of a simple model, not by adding terms. Model: d24 | d72 ~ Binomial(d72, f), arms
with both counts (101 arms, 16 trials), mid-p quantile residuals, fixed list of candidates (resid_m0.R; figures/).
- M0 (share per net type): residual mean square 9.2; within-trial 5.0, between-trial 31.
- Aged (new vs field-aged/washed): within-trial residual -2.0 (SE 0.5) in all three treated types -> added (logit -0.78).
  After: within-trial aged residual -0.25 (0.52). Shares: untreated 0.72, pyr 0.77 new, PBO 0.90, dual 0.90; aged x e^-0.78.
- 72 h mortality within trial: 0.30 (SE 0.15) pooled, but per type 0.17-0.34 (SE 0.45-0.72) and signs vary across the big
  trials (dual_w20 -0.12, dual_w26 -0.35, dual_w27 +0.65) -> NOT added. The dual-AI "rise with mortality" was between trials.
- Between trials (mean square 33 vs within 4.5): region, year, trial mortality, bioassay k, data source all p > 0.18;
  untreated vs treated residual correlation 0.30 (-0.22 to 0.70). Unexplained by anything measured.
- Within-trial mean square still 4.5 (overdispersion at arm level).
Share agent (share_v1) stopped by Nick's change of plan.

## 3 Dec, 00:30 AWST — conditional 24 h share, F models (share_v1/, log-hazard k form)
Model change (flagged): m72 = 1 − exp(−(Λ0 + H)), Λ0 = background to 72 h (no δ0; alpha prior N(−2.8, 1.5) kept, now for
72 h); m24 = f·m72, logit f = β_type + γ_type·age (+ u_j). Both counts: d72 ~ BB(n, m72), d24 | d72 ~ BB(d72, f, ρ_f).
Log ML (nats; same stepping stones as S0; vs S0 log hazard −1781.0): F1 (one γ, aged indicator) −1798.4 (−17.4);
F2 (γ by type, indicator) −1800.6 (−19.6); F2a (γ by type × net age in years) −1799.0 (−18.0); F2a power k form
−1803.0 (−4.0 vs F2a log hazard; γk 4.6); F3a (F2a + trial effect on logit f) −1769.8 (+11.1). SE 0.5–0.9.
- Constant-by-type share loses to H/(H+κ) at both dose ends (pyrethroid-only < 30% and > 85% mortality, Zeneti).
- Trial effect strongly supported: σ_f 0.98 (0.64–1.43) logit; ρ_f 0.12 → 0.04; removes the new pyrethroid-only and PBO
  share misfit (d24|d72 PIT 0.28 → 0.45, tails 0.16 → 0). Untreated exact d72|d24 PIT 0.60.
- Not run: S0 + the same trial effect on its share — the test of whether the conditional form itself helps.
- 24 h-only vs 72 h-only exposure offset unchanged (+0.27 vs −0.21 in F3a).
- F3a key numbers (typical trial): dual − pyrethroid at k 0.5/0.9/0.99: 24 h 0.33/0.20/0.13, 72 h 0.32/0.12/0.02
  (S0: 0.36/0.23/0.10, 0.33/0.21/0.09). Details, tables, figures: share_v1/NOTES.md "Phase 2".
Compute: one RunPod pod (F2, ≈ $0.06, deleted 22:41 AWST, list-pods empty); rest on the box, 6 GB scopes, no OOM.

## 3 Dec, 01:25 AWST — fair test: S0 + trial effect (share_v1/ phase 3)
Log ML (nats): S0 −1781.0; S0t (S0 + trial effect on log κ, σ_k 0.94) −1767.5 (+13.5); F3a −1769.8 (+11.1);
F3a_pow −1774.2 (+6.8). With the same trial effect, H/(H+κ) beats the conditional share by 2.3 (SE ≈ 1.1); the gain in
F3a was the trial effect. Log hazard beats power by 4.3 with the trial effect in.
- Within-trial d24|d72 PIT: no dose trend left in any trial-effect model (slope on centred log H −0.02 to 0.00, SE 0.04;
  tertile means 0.47–0.54); all type × age groups 0.43–0.55, tails ≤ 0.10.
- 24 h-only vs 72 h-only exposure offset unchanged (S0t +0.30 / −0.23; F3a_pow +0.34 / −0.28).
- S0t: δ0 0.71 (S0 1.05), κ 0.088. Details: share_v1/NOTES.md "Phase 3". Box only, no OOM.

## 3 Dec 2026: main figure set
Main plotting code is now share_v1/plot_net_types_cond.R (fit_ style C, popdev_ style F, resistance_, age_) plus
share_v1/plot_ratio.R (72 h ratio vs Churcher). See share_v1/NOTES.md "Main figure set". joint_v5/plot_net_types.R is superseded.

## 3 Dec, 07:30 AWST — spline k form, ratio, hut design (share_v1/ phase 4)
- Monotone penalised spline k form (pyr_form 5, F3a share; 12 cubic B-splines, increments N+(0, τ), τ ~ N+(0, 1),
  shrinks to flat; PBO φ(λ(1) − λ(k))): log ML −1773.0 (SE 0.6) vs log hazard −1769.8, power −1774.2. Spline beats
  power by 1.2 (SE 0.9). τ 0.50; λ_pyr from 0.065 at k = 0 to ≈ 3 at k = 1, steepest above k ≈ 0.7. 3 divergences.
- Ratio of own killing (dual-AI / pyrethroid-only, 72 h; figures/ratio_f3a.png): at k = 0.1 log 5.9, power 4.4,
  spline 5.1 vs Churcher 2.5; at k = 0.9 1.2–1.25 vs 1.67; at k = 1 power 1.14, spline 1.07 vs 1.64.
- Hut design (no fits): 42 West African, 13 East African, 2 Ifakara, 17 unknown trials. All arms with k > 0.9 are in
  East African huts (Zeneti, Mabogini); hut design is also confounded with region. West African-hut trials kill more
  than the typical trial (24 h trial-mean residual +0.7, 95% 0.3–1.1) and have a larger dual-AI vs untreated
  contrast; not separable from region or high k with these data. Not added to the model.
- Figures for Nick: uncertainty mock-ups (chosen: style C, style F), main figure set, kform_panels_mock.png.
Details: share_v1/NOTES.md "Phase 4". Box only, no OOM.
- For the data_v7 k-form runs: spline c_1 ~ N(log 0.1, 1.5²) a priori (hazard 0.1 at k = 0, ~10% killed by 72 h by a
  fully resistant population), not from another fit; k-form log MLs (spline, power, linear, Churcher fixed) with the
  PBO arms EXCLUDED (drop_pbo, as joint_v5) — the share_v1 stepping stones included them. See share_v1/NOTES.md.

## 3 Dec 2026: nearby-bioassay trend decided: linear, 25 km ±3 y (Nick)
nearby_smooth/ (LOSO, cleaned nearby set): monotone ±3 y = linear ±3 y (Δ −0.2, SE 1.0); monotone all years −3.1 (2.1);
linear all years −7.8 (2.6); monotone 10 km all years not scored (divergences). Linear ±3 y kept: as good, simpler,
already in the model docs. Nearby exclusions (bioassay_audit/data_v7/nearby_exclusions.csv) and rid 10200 (Mosha 2008a,
kept) apply to the data_v7 refits.

## 3 Dec 2026: deltamethrin effect (Nick)
- Hut model gains delta: log pyrethroid hazard s(k) + delta d_a (d_a = net's pyrethroid is deltamethrin), delta ~ N(0, 1);
  same factor on the PBO-restored hazard. Run j_f3a_splT (pod splT). Likely adopted; the form above is the description to use.
- Fig 5 (if adopted): pyrethroid-only nets = deltamethrin nets (delta on); dual-AI nets = non-deltamethrin (alpha-cypermethrin,
  delta off), as these dominate dual-AI purchases. State the assumption in the caption/methods.
- Procurement shares: agent pulling Global Fund PQR data -> dual_ai/procurement/ (if download is gated, Nick fetches it).
- Hut figures (all supplementary; Fig 5 is the only main-text figure, its caption does not link to the supp):
  model-behaviour figures (resistance_, age_) in three columns, deltamethrin solid (PBO East), dotted non-deltamethrin
  (PBO West); data-and-curve figures (fit_, popdev_) non-deltamethrin in all columns, *_deltamethrin as secondary.
  Fig 5 dual-AI nets stay non-deltamethrin; pyrethroid-only nets deltamethrin.
- 3 Dec, later: delta dropped (delta 0.16 [-0.05, 0.38], log ML -1775.0 vs -1773.0; misfit unchanged; no deltamethrin
  advantage in PBO arms). Replaced by a product random effect nu_p ~ N(0, sigma_nu^2), sigma_nu ~ N+(0, 0.5), on the
  pyrethroid and PBO-restored hazards; ell_D free again (net-type means = ell_B, ell_D; type predictions use nu = 0).
  Product key: share_v1/products/product_key.R (20 products). Run j_f3a_splP (pod splP, 15:56 AWST).
  If adopted: figures drop the deltamethrin split and dotted lines (one curve per type).

## 3 Dec 2026 (evening): product weights
- Nick: net-mix fractions only ever static (surveys 2017-2022, pooled); never spatial or temporal splits (too little data).
- Net-type predictions (hut figures, selection pressure GH issue, Fig 5) = survey-weighted average over products, of
  hut mortality (not hazard; not epi impact, too costly). Products not in the huts: nu ~ N(0, sigma_nu^2).
- k per product = its own pyrethroid's (the hut model already uses one latent per population x pyrethroid).
- Data plots: no predictive interval. Weights: procurement/survey_product_weights.R -> survey_product_weights.csv.

## 4 Dec 2026: residual process; 24 h observation model
- Process (Nick): residual views (all residuals, KS + min-p FWER tints, red circles) -> think -> test models; no marginal
  likelihood on routine runs (launch_cond.sh: ML=1 to enable). Keep ell_D free + product RE while iterating.
- Finding: pyrethroid-only 24 h-only arms underpredicted, every residual of arms with 72 h data overpredicted; 24 h / 72 h
  pairs of the same arm move together. First rule out the observation model: 24 h-only arms used BB(n, f m72; rho_h),
  not the marginal of the both-counts model (same mean, ~15% wider at plug-in values).
- Running on the box (tmux fit_f3a_splPM, fit_f3a_splPD; jobs/box_*): f3a_splPM = f3a_splP + marg24 (exact marginal over
  the unobserved d72, grid h = 0.05, error < 0.001 log-lik per arm; gradient 8.7x slower); f3a_splPD = f3a_splP + dm
  (Dirichlet-multinomial: share overdispersion 1 / (1 + phi_h m72), rho_f unused).
- 4 Dec ~11:45 AWST: f3a_splPD (Dirichlet-multinomial) done: misfit unchanged (9 adjusted facet failures vs 7). Nick: DM is
  more internally consistent and simpler; keep it in the running. f3a_splPM (exact marginal) killed: too slow (8.7x
  gradient). Started f3a_splPYD = f3a_splPY (pyrethroid fixed effect, alpha-cypermethrin reference) + dm, to separate the
  structural misfit from the error model.
- 4 Dec ~13:30 AWST: f3a_splPY / f3a_splPYD (pyrethroid fixed effect): beta ~ 0, misfit unchanged. Fitted-trial PITs pass,
  new-trial fail: misfit is between trials. Posterior trial effects cluster by era: exposure +0.66 before 2015 vs -0.18
  from 2015 (p 1e-5), share +0.34 vs -0.16 (p 8e-4), background n.s.; not hut design; best split 2015 (2014 close;
  era_split.R). Literature: holding time 24 h throughout since 2005 (design_history/REPORT.md); hypotheses agent running.
  Started f3a_splPE (= f3a_splP + era_eff) and f3a_splPDE (= f3a_splPD + era_eff): mu_x on log exposure and mu_f on logit
  share for trials before 2015, N(0, 1) priors; new-trial predictions at era 0. Nick: prune one of mu_x / mu_f later if
  one is not needed.
- 4 Dec ~13:45 AWST: era fits f3a_splPE / f3a_splPDE: 0 facet and 0 trend tests fail at the adjusted level (were 7/9 and
  2/3); mu_x 1.13 / 1.16, mu_f 0.98 / 1.09. pit_hist: new trials now drawn within their own era (fixed). PermaNet Dual
  (3 arms, 2 trials) all 5 residuals high (p 0.002). Nick: product effect is a property of the net -> multiplies the whole
  net hazard H (prod_net = 1), started f3a_splPEN / f3a_splPDEN (= PE / PDE + prod_net). Same likelihood as on E; for
  pyrethroid-only and PBO nets identical to before; dual-AI arms now include chlorfenapyr in the scaled hazard.
- 4 Dec 14:40 AWST: f3a_splPEN / f3a_splPDEN (product effect on whole H) done: 0 adjusted fails (facets 19 / 14 at 0.05);
  2 / 10 divergences. PermaNet Dual exp(nu) 1.04 / 1.05, residuals still all high (p 0.007 / 0.01); sigma_nu 0.16 / 0.21.
  Net-type curves now survey-weighted over products (plot_net_types_cond.R; new products nu ~ N(0, sigma_nu^2));
  product_effects.R -> results/product_effects_<fit>.csv for the supplement. Stack label "Pyrethroid, type difference".
- 4 Dec 15:50 AWST: Nick chose the DM model (f3a_splPDEN form). Doc updated. Sampler agent, data_v7 fixes (nearby
  exclusions in export; digitised N rows imputed; f3a_splPDEN_v7 made) done; PDF check agent running. See Current state.
- 4 Dec 15:55 AWST: sampler agent (share_v1/sampler/NOTES.md): divergences all in the spline (c1_s ridge, few
  populations near k = 0); slow ESS from site/trial SD pairs at single-trial sites. Adopted its recommended exact
  reparameterisation (spline anchored at c_4; SD pairs as total variance + share; single-trial-site rotation; same
  model and priors) into joint_cond.stan (old: logs/joint_cond_before_sampler.stan). Confirmation fits on data_v6
  f3a_splPDEN at adapt_delta 0.95 and 0.8: jobs/box_rec95, box_rec80.
- 4 Dec 16:25 AWST: reparameterised joint_cond.stan confirmed on data_v6 f3a_splPDEN: 0 divergences at adapt_delta 0.95
  (27 min) and 0.8 (18 min, min ESS 949); posterior means match the old fit. Driver default now adapt_delta 0.8.
  PDF full-text check done (bioassay_audit/fulltext_check_2026-12-04.csv; commit 0610032): Mosha drop confirmed; one
  value change (Nash 24 del -> imputed 100/100); 11 items for Nick's decision (listed in chat 4 Dec ~16:10) before the
  data_v7 fit.
- 4 Dec 17:40 AWST: data_v7 fits (reparameterised, adapt 0.8): f3a_splPDEN_v7 3 divergences, 0 adjusted failures
  (facets 19/102 at 0.05; trends 2/12), ell_D 0.93 (0.38-2.02), mu_x 1.11, mu_f 0.99; f3a_splPDENL_v7 (ell_D = 1):
  1 divergence, 1 adjusted failure (dual-AI East African huts p 0.00058). ell_D decision for Nick. Figures: ratio now
  hut scale with background (plot_ratio.R, y 0-6, no title for one fit); kform_panels_mock2.png (green, 24 h-only arms
  as squares, spline = current model). Scripts read data_v7 tables for _v7 fits (fit_data.R).
  Nick: map/ratio need average net age (green k-form figure stays at new nets). Net-age agent running
  (net_age/: PMI durability monitoring attrition -> mean age under 3-year cycle; fallback 1.5 y).
- 4 Dec 17:30 AWST: Nick dropped ell_D; current fit f3a_splPDENL_v7. Net age: use Tan's published MITN loss function.
- 4 Dec 17:45 AWST: Nick keeps product effects. Ratio figure now averaged over net age (AGE=tan: Tan et al. 2026 MITN
  loss, half-life 1.58 y, kappa 20, 3-y cycle, mean 0.99 y; net_age/), y 0-4; green k-form figure stays new nets.
  k-form evidence launched on data_v7, current model (era, products, ell_D = 1), PBO arms excluded (temper_pbo = 0;
  pod_ss_cond.R keeps 0 tempers and drops those arms from the ML): kf_spl_v7 (c1 ~ N(log 0.1, 1.5)), kf_pow_v7,
  kf_lin_v7, kf_chu_v7 (new fix_chain option: Churcher chain fixed, psi0 0, psi1 0.81, gamma 0.42, a_C 0.22,
  b_C 2.69 = ell_D). Pods kform_a / kform_b (logs/pods.txt), watcher b0g32jjpa.
- 4 Dec ~19:00 AWST, Fig 5 re-simulation (Nick agreed): 60% campaign, 3-y cases window, rnm 0.24 kept; retention =
  Tan MITN logistic curve, one Africa-wide curve = crop-weighted medians of run 08 country LLIN posteriors
  (half-life 1.78 y = 649 d, kappa 18.6; net_age/loss_curve/; averaging curves rejected: Ethiopia anomaly, kappa ->
  inf); decay gamman per net type x k x draw fitted to f(m(t)) - f(1 - e^-B) (net_age/decay/, DECAY_FIT=net), dn0 =
  f(m0) incl. background (Churcher et al. 2024 convention; f = Sherrard-Smith Mosq-Net-Efficacy Part 5); PBO by UN
  M49 region (Eastern + Sudan + Southern -> phi_E; Western + Middle -> phi), PBO no longer fully effective in Fig 5.
  Design: 320 burn-ins x ~12 nets over (m, log half-life); emulator te(log EIR, m, log gamman). Agent running
  (RunPod approved ~$5-8). Methods draft -> doc/supp_net_simulation_draft.md (show Nick inline).
- 4 Dec 20:15 AWST: k-form evidence (PBO excluded): power -1438.0 (w 0.87), spline -1439.9 (0.13), linear -1444.6.
  The kf_chu_v7 fixed-chain model (power approximation + product effects) is SUPERSEDED (Nick): Churcher et al.'s
  model = their exact curves (P log-logistic a, b; D = inv_logit(alpha_1 + alpha_2 P); H = -log(1 - curve)), treated
  arms with NO background (their curves are total hut mortality), untreated arms keep our background (option i), no
  product effects, our observation model otherwise. joint_cond.stan option chf: 1 fixed at their medians (kf_cfix_v7),
  2 estimated with their priors a ~ N+(0,2), b ~ half-Cauchy(0,1), alpha ~ N(0,10) (kf_cfree_v7). New-net killing
  checked exact (1e-16). Both running on the box (tmux kf_cfix_v7, kf_cfree_v7). Dashed Churcher curves in figures
  now without background (plot_ratio.R, plot_kform_panels.R).
  Fig 5 re-sim: agent stopped by Nick 19:27; its pods mint_v2_a/b keep running (watchers per pod); emulator, curves,
  Fig 5 and methods draft still to do after they finish. Nick: decide the plan BEFORE executing anything.
- 4 Dec 20:35 AWST, Nick: POWER k form DROPPED (it was only a proxy for refitting Churcher's curve; the exact chf form
  replaces it). Comparison set: spline = MAIN result (Fig 5 draws, f3a_splPDENL_v7), linear = simpler version,
  Churcher fixed (kf_cfix_v7) and Churcher refit with their priors (kf_cfree_v7) = demonstration that our form is
  better (how their curve is used, and how it was fitted). Power and fixed-chain approximation outputs deleted;
  pyr_form 4 and fix_chain code to be dropped when the model moves to the repo. kform panels columns: spline,
  linear, C-fixed, C-free, weights over these four.
- 4 Dec ~22:00 AWST: Fig 5 v2 rendered (spline, own decays, Tan retention, PBO regions): panel C (draws) 0% dual-AI,
  73% uncertain, 27% pyrethroid-only; k* 21-37%. Adversarial review (dual_ai/review_bias/REVIEW.md): no bug; result
  hinges on (1) one gamman decaying the whole dual-AI net incl. rn (MINT convention -> 85% dual >=90), (2) weakly
  identified T_pyr, (3) fails RCT check (7-20% vs ~45% fewer cases), e*, product. Nick: background-in-dn0 OUT of
  scope; no hut refit for the tornado; main fig = two maps at 10th/90th pct of the hut-model break-even (resistance
  uncertainty only), averaged map -> supp; explanatory figs = absolute effectiveness vs k and vs year since campaign;
  tornado (emulator-only) in supp. Agents: fig5_v2 (maps, explanatory, tornado), distribution_cycle (research on
  shorter campaign intervals before changing the 3-y window). Retention spread: Tan country posteriors (proposed).
- 4 Dec late: Nick approved review point 1 fix: gamman fitted to the fraction of insecticidal PROTECTION remaining
  (P = dn + rn above the no-insecticide P; decay.R DECAY_FIT=prot; draws f3a_splPDENL_v7_prot). dn-only fit superseded
  and its outputs replaced. k* 54-83% (PfPR 5-60%). Fig 5 (sim-curves 5252dd8): pinned maps 10th pct dual >=90 95%,
  90th pct dual >=75 48% / uncertain 40%; averaged (supp) dual >=75 82%. Explanatory fig (fig5_v2/explain.png) and
  tornado (largest: prevalence, e*, biting). 3-y cycle kept (Nick; distribution_cycle/ research: shorter cycles rare).
  Cone bioassay T_pyr 1.6 y (1.35-2.0) vs hut 6.4 y (cone_decay/): conflict; options (a) fix T_pyr at cone value and
  check aged-arm residuals, (b) hut/cone half-life ratio, (c) report as limitation -> Nick to decide.
  Churcher refit (kf_cfree_v7, params saved): their dual-AI curve goes flat (alpha_2 ~ -0.5) on our data.
