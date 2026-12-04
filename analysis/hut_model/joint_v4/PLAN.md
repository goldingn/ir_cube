# Finishing plan: hut-trial model (joint_v4) and Fig. 5 (#75, PR #76). Written 1 Dec 2026, ~13:00 AWST

## Where things stand
- **Model (agreed with Nick, 1 Dec):** additive-hazard model of hut mortality. Full definition, written formally, in
  `~/Dropbox/github/ir_cube_epi_impact/doc/supp_hut_trial_model.md` (branch epi-impact, UNCOMMITTED). Key choices:
  - survival = exp(-cumulative hazard); background hazard constant per hour (h = 24 or 72) with site + trial effects
    (identified by untreated arms); insecticide hazards x exposure (site + trial + one arm effect xi per treated arm,
    SD per net type) x holding factor (1 + delta at 72 h, delta common to all insecticides);
  - pyrethroid hazard psi0 + psi1 k (k = local population's bioassay mortality); loss to resistance psi1 (1 - k);
    psi0 FREE (forced-zero test = psi0 = 0, nested); second ingredient hazard theta_t + lambda_t Delta (t = PBO, dual);
  - durability: each hazard halves every tau_x years of household use (pyrethroid shared; PBO; dual-AI);
  - resistance: u_ji = mu_bar + m_i (sum to zero) + beta (year - 2015)/10 + c_j + e_ji; bioassays beta-binomial
    with rho FIXED per insecticide (outputs/bioassay_rho_hierarchical.csv); hut counts beta-binomial, one free rho_h;
  - scenarios per second ingredient: reversion-only (theta = 0), superiority-only (lambda = 0), free. Crossed:
    vary one net type with the other free. Names, never letters.
- **Data:** `joint_v4/arms.csv` (320 arms: 98 pyrethroid-only + 58 PBO + 51 dual-AI unused; 13 + 11 + 15 field-aged;
  74 untreated in 62 of 79 trials), `trials.csv` (79), `bioassays.csv` (66). Built by `joint_v4/build_data.R` from
  joint_v3 + `dual_ai/untreated/` (untreated and aged arms, agent-checked). Rules: each physical arm once, both
  timepoints kept; 72 h for dual-AI arms; latent per (trial, pyrethroid).
- **Code:** `joint_v4.stan` (compiles), `common.R` (stan_data), `fit.R` (args: pbo dual psi0 warmup draws seed),
  `stepping_stone.R` (adapted from v3, UNTESTED). Test fit (free/free/psi0 free, 500+500) was running at ~13:00;
  log `joint_v4/test_fit.log`.
- **Review page** for Nick's manual data check (he will do it later on 1 Dec):
  https://claude.ai/artifact/7RFjSBmcWa5hz5c41dciXj (v4: 386 observations incl. untreated + aged arms). Read his
  marks back with Artifact read_db (layout: `dual_ai/review_artifact/DB_LAYOUT.md`).
- **malariasimulation** is the MAIN simulator (Nick, 1 Dec). Overnight test complete (design 2,880 runs + MINT
  validation); results in `mint_sim/results/malariasimulation/`. It used the OLD binomial hut curves: pipeline test
  only. All-age clinical cases stay the case measure (MINT's meanCases = under-5 cases per all-age person; explains
  the absolute-case gap). No rerun needed for the case definition.

**Test fit done (1 Dec ~13:10):** 1.4 min (500+500 x 4), 0 divergent, max Rhat 1.022, min ESS 190. alpha -6.5
(background 3.5% at 24 h), psi0 0.046 (0.002-0.12), psi1 0.55 (0.25-0.99), delta 0.09, tau pyrethroid 5.8 y
(2.0-16.6), PBO 1.7 (0.6-3.9), dual-AI 0.97 (0.63-1.44), theta PBO 0.20 / dual 0.57, lambda PBO 0.20 / dual 0.49 (both
wide), rho_h 0.024, sigma_xi P/B/D 0.12/0.12/0.35. Not yet shown to Nick in detail.

**1 Dec ~13:10 AWST progress:** `ppc.R` + `plot_pit.R` written (every arm; new trial at a new site given its
bioassays; PIT of mortality at the arm's last printed timepoint; panels untreated / pyrethroid / PBO / dual-AI /
field-aged). Test fit: KS p untreated 0.91, pyrethroid 0.06, PBO 0.28, dual-AI 0.04, field-aged 3e-8. Field-aged
misfit is trial-level, not decay: the 8 durability trials' untreated and unused arms are also low (mean PIT 0.31,
0.39), in-sample fits of the aged arms track the observed declines; within-trial PITs are correlated, so KS p is
anti-conservative. Recent trials have low control mortality (1-10% at 72 h vs ~10% typical): possible year trend in
background (NOT added; flag to Nick). Added `temper_pyr` + `ll_pyr` to the Stan code and target `treated` to
`stepping_stone.R` (psi0 enters every treated arm, so its test tempers all treated arms; K = 20); tested. Queue
(`queue.txt`, `run_queue.sh`, logs/) launched 13:08 AWST: 7 fits, 12 stepping stones incl. seed replicates of
free/free (dual, pbo, treated). ETA ~15:45 AWST.

**1 Dec ~14:00 AWST: control-mortality exploration** (`background/explore.R`, `robust.R`, `control_mortality.png`;
Nick asked whether a year effect on background is real or confounded). Binomial cloglog GLMMs on the 74 untreated
arms: 72 h : 24 h cumulative-hazard ratio 1.40 (1.27-1.55), NOT 3 as the constant hourly hazard assumes (21 arms
with both timepoints: median 1.42). Untreated PITs split: 24 h arms mean 0.61 (KS p 0.01), 72 h arms 0.37 (p 0.02);
the pooled histogram hid it. Explains the field-aged PITs (aged nets' 72 h mortality is mostly background; a new
trial's predicted 72 h background ~10% vs median 72 h control 5%). Year: -0.89 (-1.44 to -0.34) log hazard per decade
given holding time and site; unchanged by region, hut design or a Covè indicator; but -0.43 (-1.11 to 0.26) without
Covè (controls 5.5% in 2010 -> ~1% in 2021-22). Species recorded for 18/74 arms only. Proposed to Nick: background
holding factor (1 + delta_0), delta_0 free and separate from delta (constant hazard = delta_0 = 2, nested); no year
term. Prior justifications given; proposed common N+(0, 1.5^2) for psi0, psi1, theta_t, widen beta and sigma_b to
scale 2, fix the asymmetric sum-to-zero prior on m_i (lambda-cyhalothrin SD 1.7 vs 1); weights' prior-scale
sensitivity by reweighting. AWAITING Nick's decisions; the running queue is a first look only.

**1 Dec ~15:00 AWST: Nick's decisions, applied** (queue stopped, its outputs deleted; first look had psi0 = 0
favoured by ~3.2 log units, old priors). Insecticide hazards psi0, psi1, theta_t ~ N+(0, 1.5^2) (95% upper bound =
hazard 3 = 95% kill; theta_B kept the same, PBO nets also carry more pyrethroid); beta ~ N(0, 2^2); m_i ~ N(0, 1)
without sum-to-zero (converges: Rhat 1.003); rho_h ~ logit-normal(logit 0.15, 1), the mean prior of the bioassay
rho model (Nick asked for "the PC prior in the rho model": there is none, said so); background holding factor
(1 + delta0) at 72 h, delta0 ~ N(2, 1.5^2) truncated at 0 (centred on constant hazard); alpha now the log 24 h
background cumulative hazard, N(-2.8, 1.5^2) (same prior as before). Prior check (scratchpad prior_check/, wide
variant sigma_b, sigma_c N+(0, 2^2), rho_h U(0, 1)): sigma_b 1.52 (1.01-2.22) -> 1.67 (1.06-2.55), constrained ->
WIDENED to N+(0, 2^2); sigma_c 0.48 -> 0.50 and rho_h 0.025 -> 0.024 not constrained -> kept. New finding: delta0
1.19 (0.85-1.62), i.e. ratio 2.2, vs 1.4 from untreated arms alone: treated arms' 24-72 h conditional mortality
(median 5-9%) exceeds untreated (2.3%) and is not proportional to insecticide hazard, so the model inflates delta0.
Flagged to Nick, not changed. Curves figure: `plot_curves.R` -> figures/curves_<fit>.png. Bioassay agent launched
(~15:00): all four pyrethroids' WHO-tube bioassays per trial -> `dual_ai/bioassays_all/` (Nick: Asale 2014 missing
its lambda-cyhalothrin row). Rerun everything after that data and Nick's review.

**1 Dec ~16:00 AWST: late (24-72 h) deaths explored** (`delayed/explore.R`, `extra.R`, `late_deaths.png`; variant
fits in scratchpad `late/`). In 54 of 58 treated arms with both timepoints, 24 h survivors die more by 72 h than in
the same trial's untreated arms; same source table in every trial (not a data artefact). Small additive fits (17
trials): a constant late hazard eta ~0.04 for any treated net beats late = delta x 24 h kill by 10 AIC; no gain from
eta by net type, per trial (+16 AIC), unused vs aged (0.033 vs 0.046), or with bioassay mortality. Joint model with
eta: delta -> 0.024 (0.001-0.079); eta 0.043 (0.028-0.058) without delta; delta0 0.87 (0.58-1.25); other parameters
unchanged. In-sample late-death PITs: current untreated mean 0.32 (KS p 0.004) -> eta 0.44 (p 0.10); treated 0.53
(p 0.71). PROPOSED to Nick: add eta (N+(0, 1.5^2), outside exposure, no decay), drop delta. Awaiting decision.

**1 Dec ~16:45 AWST: all-pyrethroid bioassays** (`dual_ai/bioassays_all/`: data_bioassays_all.csv, not_used.csv,
NOTES.txt). 90 rows (66 existing re-checked: 49 agree, 14 differ, 3 not checkable; 24 new, 13 trials gain a
pyrethroid, none newly covered). Added to the review page (v5; existing ids kept, new rows flagged "new 1 Dec: other
pyrethroid", differing rows flagged "re-check: source differs" with the source value in the note). Build:
review_artifact/build/build_data.py reads bioassays_all. NOT yet in the model data. Decided (minor, told Nick):
ranges like "4 x 20-25" -> lower bound (80); Sovegnon coluzzii + gambiae s.s. pooled; Syme 2023b 2022 test -> dual_w21
(period); Agbevo 2025 printed text over figure; Tungu 2021 trial 2 unnamed-species tests out. Asked Nick: bottle
tests (dual_w3, w20, w26, w27); tests shared by two trials (merge into one population?); Nash trial 36 is
cow-baited (WHOPES 2017) -> drop by the human-baited rule?; digitise figure-only bioassays (Sanou 2026 would cover
dual_w30/31); search other papers at the same station within a year for uncovered trials. Late-death test (saturating
vs contact-based late hazard) awaiting Nick's go.

**1 Dec ~17:15 AWST: Nick's data decisions** (to apply at the rebuild after his review): drop bottle tests
(dual_w3, w20, w26, w27 rows); drop Nash trial 36 (cow-baited); one bioassay enters once (shared tests: trials at
the same site and period share one population/latent; Hughes: attach to the year tested); digitise figure-only
bioassays (agent running -> bioassays_all/digitised/, crops for Nick's review; add to review page); NO search for
local bioassays. Late deaths: Nick unconvinced by the constant. `delayed/transforms.R` -> late_transforms.png: same
24 h mortality, treated arms lose more survivors late than untreated; within trials the excess is flat in the 24 h
kill; proportional +10 AIC, power (gamma 0.1) and saturating (kappa 0.02) collapse to the constant. 72 h-default
variant (scratch late/h72.stan: shares omega0 for psi0 part 0.51, omega1 0.94) does NOT fix untreated late deaths
(PIT 0.34, p 0.008). Impact on dual-AI advantage at 72 h across proportional / constant / h72: <= 2 points
(`late/impact.R`). Recommended: KEEP the current proportional model; constant-late as a sensitivity analysis.
Awaiting Nick.

**1 Dec ~17:45 AWST: digitised bioassays** (`bioassays_all/digitised/`: digitised.csv 23 rows, crops, NOTES.txt):
Agbevo 2025 Fig 2, Agbevo 2024 Fig 7, Sanou 2026 Fig 2 (first bioassays for dual_w30, w31), Oruni 2024 Fig 4
(dual_w28). On the review page v6 (ids BA-...-dig<k>, crops hosted under digitised/). Rule applications (told Nick):
Agbevo 2024 2021 text values over the (swapped?) figure; N by the rule, not error-bar counts; Sanou N 50; Oruni:
Nov 2023 kept, May 2023 dropped at the rebuild (period rule); Agbevo 2025 M'be alpha 13.9% kept, flagged. At the rebuild,
Syme 2025 / 2023b rows also serve dual_w20/w21: attach once by period.

**1 Dec ~18:30 AWST: pulse-exposure model (Nick's idea)** (scratch `late/impulse_prop.stan`, `impulse_const.stan`):
insecticide pulse H = E [d_P Lambda^P + d_t Lambda^t] kills F = 1 - exp(-H) by 72 h; share pi = H / (H + kappa) of
these by 24 h (Haber's rule with log-logistic shape-1 variation; statistically a mixture cure model);
p24 = exp(-bg24)(1 - pi F), p72 = exp(-bg72)(1 - F); replaces delta; kappa ~ N+(0, 1.5^2). Background holding:
(prop) bg72 = (1 + delta0) bg24, or (const) bg72 = bg24 + nu, log nu ~ N(-2.1, 1.5^2). Fits: kappa 0.045 (0.027-0.067)
prop / 0.059 const; delta0 0.93; nu 0.029; rho_h 0.023 prop vs 0.031 const. Untreated late PIT: prop 0.40 (p 0.06),
const 0.51 (p 0.52); treated 0.54 / 0.53. WAIC (all hut counts): pulse_prop best, current -12.2 (SE 2.8), pulse_const
-34.8 (SE 7.5) (`late/waic.R`; PSIS k bad for ~100 arms). Dual-AI 72 h advantage unchanged vs current.
Out-of-sample PITs (ppc.R now handles kappa; ppc/pit.png, Current vs Pulse) almost unchanged: KS p untreated 0.92,
pyrethroid 0.11, PBO 0.46, dual-AI 0.054, field-aged 5e-6 (was 2e-7): the field-aged misfit is NOT from the holding
structure (earlier claim corrected to Nick); trial-level, durability trials at Covè / Welamasonga. Late-death PIT
histograms: delayed/late_pit.png. RECOMMENDED: pulse model + proportional background. Awaiting Nick; then move into joint_v4.stan, ppc.R,
plot_curves.R, doc (insecticide terms become 72 h totals; psi0 test becomes 72 h).

**1 Dec ~19:30 AWST: pulse model is now the WORKING model** (joint_v4.stan; proportional kept as
joint_v4_proportional.stan, its fit fits/proportional_*.rds; Nick: "leave it in for now, but prepare to remove it" -
small gain, didn't solve the field-aged PITs). fit.R/ppc.R/pit_decomp.R handle both. plot_curves.R NOT yet updated
for the pulse model. Field-aged PIT lump diagnosed (`pit_decomp.R` -> ppc/pit_decomp.png, .csv): fixing resistance
changes nothing; fixing the trial's background (Covè w20/w21, background z -1.1) or exposure (Tengrela w30 z -1.1,
Welamasonga w26/w27 -0.2/-0.6) moves the aged arms to the middle; with all trial effects fixed (arm effect new) aged
PITs mean 0.54, KS p 0.055. Aged arms track their own trial's unused and untreated arms: the decay structure is fine;
the lump = 32 of 39 aged arms in 4 trials with moderately low, unremarkable trial effects (|z| <= 1.2). Not a model
failure; KS on arms invalid. Za-Kpota (w10, w19) high (background z +1.9, +1.35).

**1 Dec ~20:15 AWST: calibration TEST (Nick: our model must pass the test used to reject log-logistic; min-p).**
`calib_test.R`: KS per panel; null from whole replicate datasets drawn from the predictive (keeps within-trial
correlation); Westfall-Young single-step min-p over the 5 panels. Pulse: dependence-corrected p untreated 0.93,
pyrethroid 0.44, PBO 0.65, dual-AI 0.30, field-aged 0.041; familywise 1.00 / 0.92 / 0.99 / 0.77 / 0.16 -> passes at
familywise 0.05. Proportional almost identical. `dispersion.R` (ppc/dispersion.png): out-of-sample data/model
spread 0.82-0.96 across mortality bins, all within replicate ranges; in-sample 0.5-0.77, below range, but in-sample
residuals are shrunk by the fitted arm (xi) and trial effects; suggests xi and rho_h overlap (both arm-level).
TODO: same min-p test on the log-logistic comparison (v3 fits, or a log-logistic variant of the hazard model).

**1 Dec ~21:00 AWST: Churcher saved-fit PIT test** (`dual_ai/form_choice/churcher_pit.R`, churcher_pit.png,
churcher_pit_tests.csv): 42 unused pyrethroid-only 24 h arms with own-pyrethroid bioassay; bands <10% (11), 10-20%
(8), 20-50% (10), >=50% (13). Log-logistic: dependence p 0.29 / 0.45 / 0.18 / 0.66, familywise 0.73-0.99; logistic
similar; ours similar. NO rejection: their new-site predictive is very wide (bioassay site SD 2.5, hut site SD 1.2,
row SD 0.52) and the fitted log-logistic is shallow (a 0.54: ~19% hut mortality at 5% bioassay). Newer arms sit low
(PIT < 0.4) under both Churcher fits in every band (year/resistance trend they lack). The low-end argument against
the log-logistic is NOT supported by this test (earlier v3 PPC misfit was at >= 90%).

## Remaining steps, in order
1. **Check the test fit** (convergence, divergences, sensible values: alpha ~ log(0.002/h), psi0 + psi1 ~ 1-2,
   tau ~ 1-3 years). Adapt `ppc.R` from joint_v3 to the hazard model (new trial at a new site given its bioassays;
   untreated arms too); PIT histograms by bioassay band, KS p defined in chat.
2. **Before the full runs:** priors as implemented are proposals; tell Nick: alpha ~ N(-6, 1.5) (log hazard/hour),
   psi0 ~ HN(0, 1), psi1 ~ HN(0, 2), theta ~ HN(0, 2), lambda ~ U(0, 1), delta ~ HN(0, 1), tau ~ lognormal(log 2, 1),
   sigma_* ~ HN(0, 1) except sigma_c HN(0, 2), mu_bar ~ N(0, 2), m_raw ~ N(0, 1), beta ~ N(0, 1), rho_h ~ U(0, 1).
3. **Full fits + stepping stones** (queue pattern of joint_v3/run_queue.sh, two jobs at a time): free/free; dual
   reversion-only and superiority-only (PBO free); PBO reversion-only and superiority-only (dual free); one cross-check
   (PBO reversion-only, dual superiority-only); psi0 = 0 (forced zero) vs free. Stepping stones temper the dual-AI
   (or PBO) arms, unused AND aged. Weights within net type, equal prior odds; free model as the check.
4. **Nick's data review:** read marks; apply corrections plus the known errors (below); rebuild; rerun step 3.
5. **Outputs for Nick (figures, not tables):** averaged dual-AI and PBO curves vs bioassay mortality with data;
   evidence weights; durability curves; psi0 test; PITs.
6. **Fig. 5:** decide the hut-mortality quantity fed to the simulation design (killing m of an unused net at a typical
   site, 72 h; with or without background), and how to treat dual-AI durability (simulation assumed the same 2.64-year
   half-life for both nets; Churcher 2024 assumed killing decays like a pyrethroid-only net of the same hut
   mortality). The design maps (EIR, m) -> cases, so new curves only need a re-render unless durability changes the
   design. Re-render Fig. 5 on malariasimulation with the final draws (sim-curves worktree,
   `R/fig_ento_epi_impact.R`, mean curves for panels A/B).
7. **Write-up:** methods (doc/supp_hut_trial_model.md -> supp.qmd), weights table, supplementary figures, short plain
   figure titles; fix text calling MINT's cases "clinical cases per person per year" (under-5 cases per person):
   `ir_cube_epi_impact/R/net_effectiveness.R`:70-72, `R/fig_mint_smoothing.R`:107,
   `~/ir_cube_checks/2026-11-30_epi_impact/methods_and_captions.md`:12, `pr76_body_v3.md`:23. Update PR #76 (show
   Nick the text in chat first). Decide what goes in this paper vs a separate analysis.
8. **Later, separate:** #77 whole-model rerun (new net use); #78 selection from PBO/dual-AI nets weighted by these
   hazards and half-lives (durability agent: second ingredient lasts ~1/3 as long as the pyrethroid; field-aged hut
   trials are the agreed data type).

## Known data errors to fix after the review
- Nash trials 15 and 34 are one Cove 2015 trial entered twice (P23 and P46 + bioassays).
- One bioassay used for two trials: Nash trials 17/18 (VK5) and Hughes 2020 (2016/2017).
- Bayili 2017 dual-AI arm 488 is 78% x 626 at 24 h, used as 72 h (WHOPES 2017 Table 2.3 gives 80% at 72 h).
- Tungu 2021 trial 1 Interceptor 72 h: 35 in data, 34 in the paper.
- N'Guessan 2016 year: 2012 (Nash estimate) vs Oct 2014-Jan 2015 (WHOPES 2017).
- Untreated-arm decisions to confirm: Bayili 2017 24 h control from Nash; Camara 2018 control 14.6% (not text 9%);
  Mosha 2008 control is a bedsheet; very high control mortality (Asale 57.5%, Sovegnon 51%, Kibondo 42%).

## Other results from 1 Dec (for the write-up)
- Form choice: Sherrard-Smith et al. 2022 Nat Commun 13:3862 (notes `dual_ai/form_choice/NOTES.md`); paragraph in
  doc/supp_hut_trial_model.md. Nash 2021's elpd comparison likely sign-reversed.
- Durability: `dual_ai/durability/NOTES.txt`; cITN hut trials: `dual_ai/citn/` (fresh cITN ~ LLIN, +0.08 logit).
- Tan et al. 2026 efficacy-adjusted use (Nick co-author): same bioefficacy decay for all net types (half-life 2.22 y),
  next-gen nets fully efficacious: optimistic vs our durability findings.
- WHO 2023: pyrethroid-chlorfenapyr "can be deployed instead of" pyrethroid-PBO (conditional; one trial).

**1 Dec ~19:40 AWST: pyrethroid shape test** (Nick: "if we fit it and the model doesn't use it, that's evidence enough").
Scratch variants of the working pulse model (`scratchpad/shape/power.stan`, `quad.stan`; fits power.rds, quad.rds):
pyrethroid hazard psi0 + psi1 g(k), dual-AI top-up lambda psi1 (1 - g(k)). Power g = k^gamma, gamma ~ lognormal(0, 1)
(prior P(gamma < 1) = 0.5); quadratic g = k + cq k (1 - k), cq ~ U(-1, 1). Both converged (0 divergent, Rhat <= 1.007).
gamma 3.8 (95% 1.7-7.8), P(gamma < 1) = 0.0015; cq -0.73 (-0.99 to 0.07), P(cq > 0) = 0.03. Both bend the opposite
way to Churcher's curve (convex: little pyrethroid effect until bioassay mortality is high). WAIC: linear 0,
power -0.2 (SE 1.6), quadratic -0.3 (SE 0.9); PSIS-LOO likewise within 2 (unreliable k). Figure
`dual_ai/form_choice/shape_curves.png` (24 h mortality, typical trial, unused net; Churcher median dashed). Decision
pending with Nick; proposal: keep linear (no fit gain), report the shape test as evidence against the concave form.

**1 Dec ~21:25 AWST.** Nick: drop the quadratic (deleted); test Churcher's direction by constraining the power,
gamma = exp(-omega) <= 1, omega ~ HN(0, 1) (= the free fit's lognormal(0, 1) truncated at 1)
(`scratchpad/shape/power_concave.stan`). Purpose: show our model contains their shape and the data do not use it;
may stay out of the full fit. First run (seed 2026): one chain ran 40+ min, stuck at rho_h = 3e-30 with every SD 0
and a POSITIVE hut log-likelihood (+16,000): Stan's beta_binomial_lpmf loses all precision as rho -> 0.
FIX (numerical, all Stan files incl. joint_v4.stan and joint_v4_proportional.stan): bb_lpmf uses the binomial limit
below rho = 1e-8. Fits already made are unaffected (rho_h 0.023). The other three chains: omega ~0.12, gamma ~0.89
(piled against linear). Rerun with the fix at 21:23.
Nick's next steps: redundancy checks (per-arm effect xi, pyrethroid deviation e_ji, pulse vs proportional), then
finalise, figures, malariasimulation rerun. Decay into malariasimulation: proposed per-draw gamman matching the
retention-weighted mean dn over net life, half-life as a third emulator design input (~5,400 runs, ~1 day), joint
draws pushed through the emulator. Awaiting Nick.
**Constrained-power result (21:30 AWST, with the bb fix):** 3.1 min, 0 divergent, Rhat <= 1.004 (the seed-2026 chain
that stuck now mixes). gamma median 0.87 (95% 0.48-0.996); P(gamma < 0.5) 0.49 prior -> 0.03 posterior;
P(gamma < 0.75) 0.77 -> 0.23. Curve indistinguishable from linear (shape_curves.png, "Power, concave"). WAIC vs
linear -0.5 (SE 0.6). Free power gamma 3.8 (1.7-7.8). Conclusion: the data pull the concave power back to linear.

**1 Dec ~21:35 AWST. Decay in malariasimulation: NOT used** (Nick): would need a grid of half-lives as another
emulator dimension, and our per-ingredient hazard decay does not match malariasimulation's single exponential.
Keep H = 2.64 y for both nets; Fig 5 only swaps in the hazard model's hut-mortality draws (no new simulations).
**Redundancy fits** (scratchpad/trim/, one change each from joint_v4.stan, seed 2026): no_xi (no per-arm effect),
xi_dual (per-arm effect for dual-AI arms only), no_e (no pyrethroid-specific deviation). Pulse vs proportional from
existing fits. Judge by WAIC + calib_test.
**Redundancy results (21:50 AWST).** All fits 0 divergent, Rhat <= 1.006. WAIC with each arm's own xi integrated
out (Gauss-Hermite, 20 nodes; scratchpad/trim/waic.R), elpd vs xi_dual: xi_dual_no_e 0.0 (SE 0.5), working -2.9
(1.0), no_e -3.7 (1.0), no_xi -11.7 (9.5), proportional -13.1 (3.1); PSIS-LOO same order (~50 arms k > 0.7).
Calibration (calib_test, all six in ppc/calib_test.csv): all pass familywise (field-aged 0.16-0.23, others >= 0.74);
no differences. Key parameters unchanged (psi1 0.60-0.70, theta/lambda/tau/kappa as before). Dual-AI arms: 63/66
Interceptor G2, so xi_dual is not product differences. PROPOSAL: final = pulse + xi for dual-AI arms only + no e_ji
(recheck e_ji after the all-pyrethroid bioassay rebuild). Site-level exposure sigma_x (0.08-0.89) offered as a 4th
trim, not run. Awaiting Nick.
**22:20 AWST.** Nick: keep site-level exposure (sigma_x). Doc updated (pulse, priors table, trims, model-reduction
paragraph with WAIC numbers marked pre-review). Figures for the trimmed fit (scratch xi_dual_no_e.rds):
figures/curves_final.png (plot_curves.R now pulse-aware, label=path arg), ppc/pit.png (before/after trims),
figures/relative_dual_final.png (plot_relative.R: 72 h dual/pyr ratio, typical trial, background incl.; Churcher
dashed = log-logistic chained into the LancetGH2024 dual fit). Ratio ours vs Churcher: 3.4 vs 2.4 at 10%, 2.75 vs
2.15 at 20%, 1.9 vs 1.85 at 50%, 1.4 (1.06-1.84) vs 1.64 at 100%. TODO: make the trims the coded joint_v4.stan
(scalar sigma_xi over dual-AI arms, no sigma_e/z_e) + scripts, refit into fits/.
**22:20 AWST, Nick:** no free gamma fit any more (deleted power.stan/.rds/.log; shape_curves.R and shape/waic.R now
linear vs power gamma <= 1 only). "Model reduction" paragraph DELETED from the doc (model doc = model only).
Relative effectiveness vs old BMA (dual_ai/joint/bma_both_forms.png): dual-AI curves nearly the same (~65% at 0, ~74%
at 100%); difference is the pyrethroid-only denominator: old 22% -> 71%, new 72 h 14% -> 54%; and the old average was
~90% reversion-only (logistic B, C: theta = 0, so ratio = 1 at 100%), new plot is the free scenario (theta_D 0.59).

**~22:40 AWST. Dual-AI scenario weights with the new model (Nick):** scenarios (1) reversion only theta_D = 0;
(2) constant lambda_D = 0; (3) both free (best fit); (4) Churcher: FIX his whole chain. Gamma <= 1 fit = sensitivity
test only; main model linear. Churcher scenario (churcher_scenario.R -> churcher_scenario.csv,
figures/churcher_scenario.png): net's own 72 h kill matched to his medians (log-logistic a 0.536, b 0.696; dual
alpha_1 -0.869, alpha_2 5.62), his curves = net killing, our background on top: psi0 = 0, psi1 0.808, gamma 0.423;
Lambda^D = a_C + (b_C - 1) Lambda^P, a_C 0.220, b_C 2.69 (max error 1.6 / 1.5 points). His dual relationship needs
chlorfenapyr killing rising with pyrethroid susceptibility (lambda < 0 in our terms). All four scenarios must temper
ALL treated arms (stepping_stone.R target `treated`). PBO: proposed check (theta_B/lambda_B vs theta_D/lambda_D
correlations; one free refit without PBO arms) -> keep PBO free if the dual-AI curve does not move. BMA: proposed
free model as final, Bayes factors as evidence (theta prior-width check); Churcher not in any average (his alphas
fitted to the same dual-AI trials). Awaiting Nick on BMA and timing (now vs after the data rebuild).

## 1-2 Dec overnight run (Nick clocked off ~22:50 AWST: "complete set of experiments and the evidence weights in the
## next 8h; if time, best model by evidence into the malaria simulation run to regenerate Fig 5"; review skipped)
Nick's answers: PBO checks yes; final model probably free, depends on evidence; proceed without his data review.
- DATA v5 (agent; `build_data_v5.R` -> `data_v5/` + decisions.csv + NOTES.txt; inputs = joint_v4/*.csv from
  build_data.R): all-pyrethroid + digitised bioassays, agreed rules (bottle tests out, Nash 36 out, Nash 34 merged into
  15, shared tests -> populations: Nash 17+18, dual_w10+w19; Hughes test on 2017 trial only; ranges -> lower bound;
  Sovegnon species pooled; Oruni Nov 2023 only; Asale 2014 = Nash trial 3 + lambda-cyhalothrin 80/29), known errors
  fixed (Bayili A28 d24 488 / d72 501; Tungu P42 d72 34; Nash 13 year 2014). 315 arms, 92 bioassays, 77 trials, 75
  populations. Open for Nick: dual_w30/w31 tests 2019-2021 on 2019 trials; dual_w20 tests 2021-2022; Adeogun 2012
  140/106 compilation-only; Nash 24 and 33 values printed in no source.
- CODE: joint_v4.stan rewritten: populations (c_p, latent per (population, pyrethroid)); trims coded (sigma_xi scalar
  over dual-AI arms; no sigma_e); options theta_free/lambda_free, theta_scale (data), concave (omega), churcher
  (fixed psi1 0.808, gamma 0.423, a_C 0.22, b_C 2.69, psi0 0). common.R: DATA = data_v5, parse_opts/run_name
  (key=value options: theta_scale_dual, concave, drop_pbo). predict.R: shared predictive draws (calib_test, ppc,
  dispersion, pit_decomp, form_choice/churcher_pit). Proportional variant + fit deleted. make_draws.R -> draws for
  mint_sim (72 h, typical trial, background incl.). mint_sim/curves.R main draw set now `hazard`
  (dual_ai/joint_v4/draws_main.csv); summary/compare/postprocess updated; sim-curves worktree
  R/fig_ento_epi_impact.R expects draw_set "hazard" (UNCOMMITTED edit).
- Queue `queue_scenarios.txt` (run_queue.sh <file>): SS target treated, K 20, 500/600: free, reversion-only,
  superiority-only, churcher (seed 3000 and 4000); theta_scale_dual 0.75 and 3 for free and superiority-only;
  concave fit + SS.
- 23:08 free fit (v5 data): 3.2 min, 0 divergent, Rhat 1.004; no-PBO fit 2.5 min. PBO check: corr(theta_B/lambda_B,
  theta_D) ~0.2; WITHOUT PBO psi1 0.66 -> 0.89, theta_D 0.58 -> 0.44; dual/pyr ratio at k = 1: 1.37 -> 1.21, at 0.5:
  1.82 -> 1.59 (dual mortality unchanged; PBO arms pull psi1 down via the PBO structure). Judged as interacting at the
  susceptible end (what separates reversion-only) -> primary scenario evidence WITHOUT PBO; with-PBO repeat as check.
  Calibration (v5 data, free with PBO): familywise field-aged 0.26, others >= 0.84.
- 23:36 stepping stones, no PBO, seed 3000 (13 min each; log ML, SE): free -957.83 (0.41); reversion-only -958.29
  (0.35); superiority-only -957.73 (0.41); churcher -965.90 (0.46). Mechanistic scenarios indistinguishable; Churcher
  log BF -8.1 vs free. -> Fig 5 from the FREE full-data fit: make_draws.R -> draws_main.csv (and draws_no_pbo.csv);
  mint_sim curves (hazard, hazard_no_pbo, bma_both_forms) for both simulators, then guarded render (23:40 launch).
- 23:41 Fig 5 rendered from `hazard` (sim-curves worktree figures/epi_impact*.png). k* median (malariasimulation):
  29% at 5% PfPR, 40% at 10%, 55% at 20%, 63% at 30%, 69% at 40%, 74% at 50%, 79% at 60%; hazard_no_pbo 48-54% at
  40-60%.
- 01:28 queue done (24 jobs, all exit 0). `evidence.R` -> ml/evidence.csv, figures/evidence.png (log BF + weights
  panel). Log BF vs free (theta_D scale 1.5): with PBO reversion-only -1.31 (SE 0.58), superiority-only +0.16 (0.55),
  churcher -7.60 (0.60); weights free 0.41, reversion 0.11, superiority 0.48. Without PBO (2 seeds; seed spread
  <= 0.05 for the mechanistic scenarios, 0.52 churcher): reversion -0.50 (0.40), superiority +0.09 (0.41), churcher
  -8.36 (0.50); weights 0.37 / 0.23 / 0.41. Prior scale of theta_D moves the weights (free 0.48 at 0.75, 0.37 at 1.5,
  0.17 at 3; reversion 0.17 / 0.23 / 0.41): the data do not separate the mechanisms; weights mostly reflect the
  prior on theta_D. Concave gamma <= 1 vs linear: log BF -2.23 (0.55); gamma median 0.93 [0.69, 1.00].
  Divergent: 1 (free, scale 0.75), 5 (superiority, scale 0.75), else 0.
- `plot_scenarios.R` with PBO -> figures/scenarios.png. Ratio at k = 0.1 / 0.5 / 1: free 3.13 / 1.82 / 1.37;
  reversion 2.82 / 1.37 / 1.00; superiority 3.11 / 1.88 / 1.46; churcher 2.07 / 1.71 / 1.55.
- Fig 5 sensitivity: make_draws.R for the with-PBO scenario fits (draws_reversion/superiority/churcher.csv) and
  make_draws_bma.R (draws_bma.csv: 410 free, 110 reversion, 480 superiority); mint_sim/curves.R new draw sets
  hazard_reversion, hazard_superiority, hazard_churcher, hazard_bma; k_star_scenarios.R ->
  mint_sim/figures/k_star_malariasimulation_scenarios.png. k* median at 40% PfPR: free 69, reversion 38,
  superiority 77, mixture 69, churcher 72 (churcher: none at 60%). The scenarios the data cannot separate span
  38-77% at 40% PfPR. Fig 5 stays on the free model (it contains both mechanisms; mixture ~ free).
- 2 Dec morning (Nick): Fig 5 = effective coverage + cost-effectiveness map; cases averted deferred to a future paper
  (would need net use in the simulation design and emulator, and use bins in the per-cell draws). Simulations use 60%
  use after one campaign (mint_sim/common.R), ~45% averaged over a 3-year cycle; 2025 use weighted by population at
  risk: all nets 30.1%, pyrethroid-only 10.0, PBO 7.5, dual-AI 12.5. Nearby-bioassay agent: dual_ai/joint_v4_nearby/.

## FINISHING PLAN (agreed with Nick 2 Dec 2026, ~09:40 AWST)
Running: Fig 5 draws rerun (test then full run, sim-curves worktree, scratchpad draws_rerun/; PBO and dual-AI use sums,
one-cell chunk fixes; OpenBLAS preloaded); nearby-bioassay agent (dual_ai/joint_v4_nearby/, radii 10/25/50 km, trial
year +-1 or all years with location slopes); genotype literature agent (dual_ai/hut_genotypes/); greta port
(dual_ai/joint_v4_greta/, deprioritised: model and evidence stay in Stan).
1. Hut model decisions: adopt the nearby-bioassay component (and which option) only if it helps separate the scenarios;
   genotype data probably to Nick's polygenic score model, not this paper; Stan stays the implementation (evidence needs
   tempering; greta port for interest only).
2. If the model changes: final fit -> scenario evidence (stepping stone) -> make_draws -> mint_sim curves -> Fig 5.
3. Fig 5 after the draws: A with PBO and dual-AI effectiveness (PBO hut-mortality draws through the emulator;
   no-resistance line at each net's susceptible effectiveness); B = "Most cost-effective" panel (mock-up 3,
   scratchpad/panel_b/mockup3.R, awaiting Nick); C unchanged; supp versions for reversion-only and superiority-only;
   numbers: gain in the >=90% class, class shares of PAR.
4. Text: model doc (supp_hut_trial_model.md) for any model change; captions and methods, shown to Nick in chat.
5. Data: Nick's review of data_v5 and the 4 open questions in data_v5/NOTES.txt.
6. Commit sim-curves, merge into epi-impact (local WIP 6f7e88b unpushed; rebase if origin/epi-impact moved); PR #76
   description update shown to Nick first.
7. Later with #77: rerun the 6 h draws with the new net use.
- 2 Dec ~10:05 AWST: Savage-Dickey check (savage_dickey.R -> ml/savage_dickey.csv, figures/savage_dickey.png), from the
  Stan free fits' draws, reflection kernel density at 0: log BF vs free, SD (SS): with PBO reversion -1.18 (-1.31),
  superiority +0.20 (+0.16); without PBO reversion +0.27 (-0.49), superiority +0.38 (+0.09). All within 2 SS SEs;
  SD sits 0.0-0.8 above SS, and halving the bandwidth lowers it (reflection overstates the density at 0 when it rises
  away from 0), so the gap is partly the boundary estimate. Draws test passed 09:55; full draws run launched 09:55.
  Nick: greta port + tuning proceed in parallel (RunPod, $15 cap); nearby bioassays into greta only if the Stan runs
  show they help; evidence in greta later by a weight on the repo's beta-binomial.
- 2 Dec afternoon (Nick): NEW MODEL joint_v5 (dual_ai/joint_v5/; doc/supp_hut_trial_model.md "Insecticide hazards"):
  per-chemical hazards lambda_pyr = (eta0 + eta1 k) 2^(-A/T_pyr), lambda_PBO = phi eta1 (1-k) 2^(-A/T_PBO),
  lambda_chl = eta_chl 2^(-A/T_chl); nets P = lambda_pyr, B = ell_B lambda_pyr + lambda_PBO, D = ell_D lambda_pyr +
  lambda_chl; ell ~ LogNormal(0, 0.5). "Reversion" renamed interference; for new nets the old lambda_D is equivalent to
  ell_D = 1 - lambda. Sensitivity tests vs the base by Bayes factor: ell_D = 1 (advantage only), power term on k,
  possibly the mixture form of k (1 - S = k(1 - e^-h_sus) + (1-k)(1 - e^-h_res)); evidence demos without PBO arms.
  OPEN (asked 3x): ell_D estimated in the main model, or fixed at 1 there. No common physical-decay term (not
  identified without chemical-degradation data; sentence in the doc). Figures: plot_net_types.R -> fit_*, resistance_*,
  age_* (behaviour set: no data, no background; fit set: with data). greta port done (joint_v4_greta/NOTES.md):
  matches Stan, ~9x slower on an 8-vCPU pod; volume x48lck7qih kept pending Nick. Dosing review
  (dual_ai/net_dosing/NOTES.md): Interceptor G2 has half Interceptor's alpha-cypermethrin (100 vs 200 mg/m2; measured
  ratio 0.40-0.58), lower cone mortality vs Kisumu, binder retains pyrethroid better with use; no washed nets in data_v5.
