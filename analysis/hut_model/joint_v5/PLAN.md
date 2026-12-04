# Hut-trial model joint_v5: state and plan (#75), 2 Dec 2026 16:45 AWST

Read this first after a context reset. History before 2 Dec afternoon: ../joint_v4/PLAN.md.

## The model (decided by Nick, 2 Dec)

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
