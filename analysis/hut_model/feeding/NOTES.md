# Feeding / deterrence / exiting likelihoods for the hut model — working notes

Started 5 Dec 2026 (agent run without Nick's input; every decision below has its reason).
Task: extract blood-feeding (and, per Nick's scope extension, all usable hut outcomes) for every data_v7 arm,
add optional feeding + deterrence (+ exiting if coverage allows) likelihoods to share_v1/joint_cond.stan sharing
the net hazard H_a and trial effects, fit on the box, compare derived dn0/rn0/sn with Churcher's net_params().

## Files
- data/arm_paper_map.csv: every data_v7 arm (322) with the paper(s) behind its mortality (from
  bioassay_audit/fulltext_check_2026-12-04.csv), the location of the mortality numbers, and the extraction group.
- compilations/: Nash 2021 Database A2 and Churcher 2024 appendix 2 "Data 2" exported to CSV (unchanged values),
  used as cross-checks only (the papers are the source of record).
- extract/group_<k>_arms.csv, extract/group_<k>_trials.csv: per-group extraction (one agent per group).
- data/arms_outcomes.csv: merged wide table (all arms). data/trials_outcomes.csv: merged per-trial table.
- data/arms_feeding.csv: the feeding columns only, as first specified.

## Extraction conventions (columns of extract/group_<k>_arms.csv and data/arms_outcomes.csv)
One row per data_v7 arm_id. Counts are mosquitoes (female Anopheles of the species the arm's mortality counts).
- arm_id, trial, paper_id: keys (paper_id = INDEX.csv paper_id of the source used).
- location: table/figure/page of the numbers used (e.g. "Table 2 p5", "S1 Table").
- species: species/strain as printed for these counts.
- n_collected: total collected in the arm as printed in the table used for feeding/entry (alive + dead, all
  compartments). n_v7_match: "yes" if equal to data_v7 n, else "no: <why>" (subset, pooling, etc.).
- hut_nights: number of hut-nights (huts x nights) the arm was tested, as printed or computed from the design
  (e.g. 1 hut per arm x 54 nights = 54); nights_flag: printed / derived_design (computed from the design; say how
  in notes) / not_reported.
- entry_pct_printed / deterrence_pct_printed: as printed (deterrence = reduction in entry vs untreated).
- fed_alive, fed_dead: counts as printed (NA if not split). fed_total: all blood-fed among collected
  (alive + dead). fed_denominator: the number the fed count/percentage refers to (usually n_collected).
  fed_pct_printed: the % blood-fed printed (NA if only counts printed).
  fed_flag: count (printed counts) / derived_pct (count = round(pct x denominator / 100); denominator stated) /
  digitised (read from a figure) / not_reported. fed_includes_dead: yes / no / unclear (from the paper's definition).
- bfi_pct_printed: blood-feeding inhibition as printed; pp_pct_printed: personal protection as printed.
- exited: number found in the verandah / exit traps (alive + dead); exit_denominator; exit_pct_printed;
  exit_flag (same values as fed_flag); exit_definition: what the paper counts as exiting (verandah trap, exit trap,
  window trap) quoted.
- d24_printed, d72_printed: mortality counts as printed in the same table; mort_consistency: "ok" if they equal
  data_v7 d24/d72 (or both NA), else "diff: <values and why>". data_v7 is NOT changed.
- quote_fed, quote_entry, quote_exit: exact short quotes or the table row as printed.
- notes: anything else (pooling across rounds/years done to match data_v7, washed/aged status, etc.).

Per-trial table (extract/group_<k>_trials.csv): trial, paper_id, hut_design, n_huts, n_nights (collection nights
in total for the arms used), sleepers_per_hut, rotation (Latin square, weekly rotation of arms...), collection
(who/when/compartments: room, under net, verandah, exit traps), holding (24/72 h), species, quote, location, notes.

Flags: digitised values read from figures; derived counts from % flagged derived_pct; NA where not reported.

## Decisions (with reasons)
1. Papers are the source of record; Nash A2 / Churcher Data 2 compilations are used only to cross-check and,
   for arms whose mortality came only from a compilation, as the source (flag compilation).
2. Extraction split into 7 groups of papers (data/arm_paper_map.csv, column group), one agent per group, brief in
   extract/BRIEF.txt. Group 0 (29 arms) I handle: Churcher 2024 unpublished dual-AI rows (dual_w2, w4-w9, w11, w12,
   w14, w16-w18: only Churcher's Fig. 1A circles, no outcome but mortality public) and Nash trial 37 (unpublished;
   P50, U29) -> all outcomes NA, not_reported.
3. Hut-nights: one hut per arm per night x collection nights where the design is a Latin square (flag
   derived_design); counted from published per-hut-night datasets where available (flag printed).

### Extraction findings, by group (agents' reports, 5 Dec)
- Group 6 (kibondo2022, lissenden2025, oruni2026): counts from published per-hut-night datasets (Kibondo Additional
  file 3; Lissenden Additional file 2); Oruni % only (derived_pct). Kibondo untreated feeding very low (13%, 4%, 7%;
  Ifakara huts, 81% of the untreated arm in exit traps); Kibondo "BF inhibition" (Additional file 1 Table 2) is the
  mean % unfed per hut-night, not inhibition. Lissenden exiting not published. All mortality matches data_v7.
- Group 7 (martin2024a, sanou2026): Martin counts from S1 Data summed by round x net x age x species (S1 hut-nights:
  new nets 24, field nets 120, untreated 144 per round); S2/S3 differ from S1 for G11, G20, G32, G37 (S1 = data_v7).
  Martin untreated feeding 22-37%. Sanou Supp Table 1 (image, read at 300 dpi), pooled 2019-2021 as data_v7; hut-nights
  not reported (huts per arm unknown). All mortality matches data_v7.
- Group 4 (agbevo2025, bayili2017, camara2018, ngufor2022, nounagnon2025, syme2021, tchouakui2023, zahouli2023): all
  printed counts. Bayili 2017 printed % are not ratios of its counts (means); hut-nights NA (nights per week not
  printed). Camara 2018: Nash A2/Churcher compilation mortality counts differ from data_v7 (paper prints only %, data_v7
  agrees with the paper); hut-nights 36 from the printed catch per night. Syme 2021 deterrence/BFI/PP printed relative to
  a no-net hut (not a data_v7 arm). Tchouakui 2023: whether "Blood Fed" includes "Blood Fed Dead" is unclear (fed_total
  = Blood Fed row). Agbevo 2025 M'be: printed catch per night implies ~82 nights vs the stated 54 (54 kept).
- Group 5 (agbevo2024, fagbohoun2026, sovegnon2024, syme2023a/b, syme2025): counts (Agbevo S1 with fed alive/dead;
  Sovegnon from the public figshare dataset; Syme/Fagbohoun tables). The agent filled A29/A30 from S2 as printed, i.e.
  the opposite of Nick's 4 Dec decision (data_v7 changes.csv: S2's new Interceptor G2 columns are swapped; A29 = 6 m =
  73/43, A30 = 24 m = 166/112). DECISION 4: all outcome columns of A29 and A30 are swapped together in the merge
  (R/merge_extract.py), so A29 = 73 caught, 21 fed, 40 exited, A30 = 166, 64, 111; this follows Nick's decision and
  matches data_v7 n/d72. Sovegnon: gravid females are not counted as fed (as the paper's rate); long-rainy-season
  dataset 72 h counts implausible (untreated 51%) and not in data_v7 (unchanged). Sovegnon untreated feeding 12%/24%.
- Group 1 (asale2014, corbel2010, guillet2001, ketoh2018, koudou2011, kweka2017, malima2008/2013, mosha2008): counts or
  derived_pct; koudou2011 treated-arm feeding not reported. Malima 2008/2013 and Tungu 2010 multiply verandah catches
  by 2 (paper's adjustment): their totals/exits are adjusted counts (kept: they are what the paper and data_v7 use).
  Mosha 2008 control (U12) is an untreated bed sheet, not a net. Corbel Pitoa control: compilations' N_fed 109 is a
  typo for 209 (paper 52.1% of 401; personal protection back-calculates to 209); paper used.
- Group 2 (nguessan2010/2016, ngufor2014a/b, ngufor2016stm, ngufor2017, pennetier2013, toe2018, tungu2010, tungu2021):
  counts mostly; ngufor2017 exiting not reported; Toe 2018 per-arm tables only in a Wiley supplement that could not be
  fetched -> fed/exited from the Nash A2 compilation (flag compilation; data_v7 mortality for these arms came from the
  same compilation). Q51 compilation N_exited = 685 = its N_24h_mort: likely a copy error. DECISION 5: Q51 exited set
  NA in the merge.
- Group 3 (adeogun2012, allossogbe2017, alou2026, bayili2019, hughes2020, kweka2019, mahande2018, menze2020,
  oumbouke2019b, tungu2021veeralin, whopes2012, yewhalaw2022): counts or derived_pct; no paper splits fed alive/dead.
  Hughes 2020 n_collected includes mosquitoes that escaped during holding (169 vs data_v7 167 etc.). WHOPES 2012
  treated-arm totals not printed (fed derived on data_v7 n). Yewhalaw 2022 per-hut fed % sum to 19 vs 26 fed in the
  text: possibly human-blood-fed only. Mahande 2018 "BFI" column is personal protection.

### Merge and model data (5 Dec, ~08:45 AWST)
6. Excluded from the behavioural likelihoods (kept in mortality): U12 (Mosha 2008 control is an untreated bed sheet,
   not a net, so not the untreated-net reference for feeding/entry); B44, Q57 (Yewhalaw 2022, fed may be human-fed only).
7. Experiment blocks (R/make_blocks.py, data/blocks.csv; 89 blocks): the block, not the data_v7 trial, carries p0
   (untreated feeding), c (untreated entry rate) and e0 (untreated exiting), because several data_v7 trials pool
   separate experiments with their own untreated controls, nights and seasons (dual_w20: Agbevo 2024 / Fagbohoun 6 m /
   Syme 2023b T1 / T2; dual_w21: Fagbohoun 24 m / Syme 2025; dual_w22: Kibondo main / design 1 / design 2; Martin
   dual_w26/27: 12/24/36-month rounds; kweka2019_MAGNet: Kweka 2019 / Tungu 2021 Veeralin; Malima Nash trials 10/11:
   An. gambiae vs An. funestus counts). Default block = the data_v7 trial. The mortality trial effects are unchanged.
   This is my reading of "p0_j per trial" in the spec: j = the experiment whose untreated arm identifies p0.
8. Deterrence uses arms with n_collected and hut-nights, in blocks with >= 2 such arms (comparison within block);
   entry count = n_collected as extracted (Hughes: includes escapees; Malima/Tungu 2010: verandah x2 adjusted totals).
   Arms without hut-nights (Sanou, Bayili 2017, Ngufor 2014a/b, unpublished) contribute no entry term.
9. Feeding uses fed_total / fed_denominator for every flag (count, derived_pct, compilation); arms with fed NA contribute
   nothing. 288 feeding arms in 74 blocks; 267 deterrence arms in 66 blocks; 258 exiting arms in 65 blocks.
10. Exiting coverage is good (258 arms), but the primary fit is mortality + feeding + deterrence as Nick specified;
    exiting is coded (exitl switch) and fitted as a variant only if time allows.
15. (Nick, 5 Dec ~13:40 AWST; from feedpw3 on; DO NOT UNDO) Ifakara huts merged into East African for the feeding
    baseline alpha_f and rho_fed (two levels, West African and East African). Reason: all three Ifakara-hut trials
    (dual_w22, dual_w23, pbo_alou2026_Lupiro) are at one site, Lupiro (Tanzania), so an Ifakara effect is identified by
    a single site and confounded with Lupiro's site effect; the new-trial check redraws the site effect and
    overpredicted feeding for a new "Ifakara site" (untreated 0.18 predicted vs 0.04-0.14 observed), and its KS test
    treated 17 arms of one site as independent. Lupiro's low feeding is now carried by its site and trial effects.
    Mortality's own hut handling is unchanged. Also commented at the mapping in R/build_data.R. The feeding/entering
    residual tests (R/pit_beh_tests.R) group hut design by the model's two levels for these fits.

### Model (share_v1/joint_cond.stan, header comment "Behavioural outcomes")
Backup of the model before editing: share_v1/logs/joint_cond_before_feed.stan. Developed in stan/joint_cond_feed.stan,
then copied to share_v1/joint_cond.stan (identical, md5 8511ef17...). Default-off fields (feed = deter = exitl =
beh_split = 0, empty arrays; R/beh_defaults.R) added to every share_v1/runpod/data/*.rds (fields added only, no value
changed; same as the net_decay switch was added), so old data still run.
Switch-off identity (R/check_switch_off.R, logs/check_switch_off.log): on f3a_splPDENL_v7's data, 20 random
unconstrained points (762 parameters; 10 at sd 0.5, 10 at sd 1), log density and gradient of the edited model with
the switches off equal the pre-edit model's exactly (max |diff| 0 and 0).
Specification (H_a = the mortality model's insecticide hazard of arm a: exposure with site/trial/era/dual-AI arm
effects, product effect, chemical decays; 0 for untreated):
  feeding:    fed_a ~ BB(n_a, p0_b exp(-lam_fed H_a), rho_fed), logit p0_b = mu_p0 + sigma_p0 z_b
  deterrence: collected_a ~ NegBin2(c_b w_a exp(-lam_det H_a), phi_det), log c_b = mu_c0 + sigma_c0 z_b, w_a hut-nights
  exiting:    exited_a ~ BB(n_a, 1 - (1 - e0_b) exp(-lam_exit H_a), rho_exit)  (variant only)
  beh_split:  exponent lam (H_a - Hc_a) + lam_c Hc_a, Hc_a the chlorfenapyr part (dual-AI arms), for every outcome.
Priors: lam_* ~ LogNormal(0, 1); mu_p0 ~ N(0.5, 1.5) (logit; untreated feeding ~62% a priori, 95% 9-97%); sigma_p0 ~
N+(0, 1); mu_c0 ~ N(1.5, 2) (log entering per hut-night; ~4.5); sigma_c0 ~ N+(0, 2); 1/sqrt(phi_det) ~ N+(0, 1);
rho_fed, rho_exit logit-normal(logit 0.15, 1) as rho_h; mu_e0 ~ N(0, 1.5), sigma_e0 ~ N+(0, 1).
Fits (box only, tmux + systemd-run --scope MemoryMax=8G CPUQuota=400%, 4 chains, 1000 warmup + 2000, adapt 0.8,
treedepth 12, seed 2026 = main fit's settings; R/fit_feed.R):
  f3a_splPDENL_v7_feed (primary: + feeding + deterrence), _feedsplit (chlorfenapyr scalings), _feedonly (+ feeding).

## Results
### Extraction (data/arms_outcomes.csv, data/arms_feeding.csv, data/trials_outcomes.csv; results/extract_summary_*.csv)
Feeding flags over 322 arms: count 245, derived_pct 34, compilation 12 (Toe 2018), not_reported 31 (27 unpublished
Churcher/Nash-37 arms, Koudou 2011 treated arms, others). Exiting: count 201, derived_pct 47, compilation 11, digitised 2,
not_reported 61. Hut-nights: printed 68, derived_design 206, not_reported 48. Untreated feeding (72 arms with counts):
median 49%, 10-90% 14-69%, range 4% (Kweka 2017, 3/75) to 84% (Ketoh 2018); not "mostly high". Low values checked
against the quoted sources: Kweka 2017 Table 1 (3/75), Kibondo 2022 dataset (exit-trap Ifakara huts, 4-13%), Koudou
2011 text (8.5%), Guillet 2001 Table 1 (13%), Tungu 2021 trial 2 (14%), Sovegnon 2024 dataset (12%); East African /
Ifakara hut trials are systematically lower than West African ones.
### Primary fit f3a_splPDENL_v7_feed (08:45-09:05 AWST 5 Dec, 18.4 min sampling; logs/fit_f3a_splPDENL_v7_feed.log)
3 divergences, max Rhat 1.006, min ESS 495 (mu_c0), no treedepth hits. lam_fed 0.59 (0.47-0.72), p0 (typical block)
0.38 (0.33-0.43), sigma_p0 0.88, rho_fed 0.047; lam_det 0.19 (0.13-0.27), mu_c0 1.83 (6.2 per hut-night), sigma_c0 1.11,
1/sqrt(phi_det) 0.29. Mortality parameters move (results/params_f3a_splPDENL_v7_feed.csv): g(k) up 25-40% (g(0.5) 0.18 ->
0.25), phi West 0.17 -> 0.26, phi East 0.48 -> 0.63, beta_f PBO 1.9 -> 1.45, sigma_f 0.94 -> 1.21; half-lives, era,
eta_chl, ell_B within their intervals.
Behavioural residuals (results/pit_beh_tests_f3a_splPDENL_v7_feed.csv; figures/pit_beh_*.png): entering passes
everywhere at the adjusted level; blood-fed fails adjusted for PBO East (mean z < 0: less feeding than predicted),
aged nets (< 0), East African and Ifakara huts (< 0; the new-trial p0 comes from the all-block mean, and these huts
have low untreated feeding) and 4 trials (dual_w22 Kibondo, dual_w26 Martin, pbo_alou2026_Lupiro, nguessan2010).
Dual-AI arms feed more than predicted (mean PIT 0.6), PBO less (0.35): one scaling does not fit both.
Mortality residual verdicts change (R/compare_verdicts.R; 6 PIT seeds): main fit 1/0/0/0/0/0 adjusted failures,
primary 3/1/4/4/2/1; pyrethroid-only 72 h deaths fails in all 6 seeds (median p 0.0002, main 0.014): the feeding
likelihood pulls the shared hazard up and pyrethroid-only 72 h mortality is overpredicted (new-trial mean PIT 0.36).
### Split variant f3a_splPDENL_v7_feedsplit (09:06-09:27 AWST, 21.2 min; 0 divergences, max Rhat 1.006, min ESS 386 mu_c0)
lam_fed (pyrethroid + PBO-restored part) 1.17 (0.96-1.39), lam_fed_c (chlorfenapyr) 0.18 (0.07-0.30); lam_det 0.30
(0.20-0.42), lam_det_c 0.16 (0.07-0.28); p0 0.41 (0.35-0.46); rho_fed 0.031 (primary 0.047). Feeding residuals: every
arm group passes the adjusted level (PBO East and untreated fail at 0.05 only); dual-AI/PBO biases gone (mean obs vs
pred: dual 0.285/0.279, PBO 0.178/0.200); obs-pred correlation 0.93 (primary 0.89). Still failing adjusted: aged nets
(less feeding than predicted), East African and Ifakara huts (new-trial level), trials dual_w10, dual_w22, dual_w26,
pbo_alou2026_Lupiro. Mortality verdicts: 5/0/1/3/4/1 adjusted failures over 6 seeds (main 1/0/0/0/0/0); pyrethroid-only
72 h deaths fails in 4 of 6 seeds (median p 0.0005), dual-AI East African huts in 2.
DECISION 11 (primary): the split variant, f3a_splPDENL_v7_feedsplit. Reasons: chlorfenapyr is slow-acting and not
expected to stop feeding (lam_fed_c 0.18 vs 1.17 for the pyrethroid part, intervals far apart); with one scaling the
feeding residuals fail for net types in opposite directions (dual-AI underpredicted, PBO overpredicted), with the split
they pass; mortality verdicts are similar at the adjusted level (14 vs 15 adjusted failures summed over 6 seeds) but
worse at 0.05 (median 24.5 vs 18 of 102 facets; main fit 18). Both are mortality + feeding + deterrence.
DECISION 12: no further model terms tried. The mortality misfit introduced by the behavioural likelihoods (pyrethroid-only
72 h deaths overpredicted; already borderline in the main fit, p 0.014) and the remaining feeding misfit (aged nets,
East African/Ifakara huts) are reported for Nick with the views, not fixed (misfit process: no random effects, no
causes from a limited view; model changes are Nick's).
### Feeding-only variant f3a_splPDENL_v7_feedonly (09:27-09:43 AWST, 15.7 min; 0 divergences, max Rhat 1.003, min ESS 1228)
lam_fed 0.55 (0.43-0.69), p0 0.37, rho_fed 0.048 (one scaling, as the first specification).
DECISION 13: exiting variant f3a_splPDENL_v7_feedexit = primary (split scalings, beh_split 1) + exiting likelihood
(258 arms in 65 blocks: coverage is good). Started 09:43 AWST after the feeding-only fit (one fit at a time).
Feeding-only mortality verdicts: 1/0/1/1/1/0 adjusted failures (pyrethroid-only 72 h deaths in 4 of 6 seeds, median
p 0.0007): the feeding likelihood alone already moves the shared pyrethroid hazard enough to tip that facet; deterrence
adds to it (primary one-scaling 6 of 6). g(0.5): main 0.18, feedonly 0.22, feed 0.25, feedsplit 0.24.

### dn0 / rn0 / sn0 (R/dn0_compare.R; results/dn0_<fit>.csv, dn0_curves_<fit>.csv, figures/dn0_<fit>.png)
New nets, typical trial (site/trial/arm/product effects 0, era 0), 1000 draws. Three versions:
- "Churcher chain": mint_sim/common.R net_params() on our 72 h hut mortality with background (the Fig. 5 input).
- "Ours, no-net reference": Churcher's construction exactly with our fitted relations: det = 1 - exp(-lam_det H),
  suc = p0 exp(-lam_fed H) (1 - m) (fed and alive, as their N fed x proportion surviving), m = hut mortality with
  background, kp0 = 0.699 (their no-net feeding, Lines 1987 / Curtis 1990), cap kp1 <= kp0. Like-for-like comparison.
- "Ours, untreated-net reference": kp0 = p0 and m = killing above background: the insecticide's effect on top of an
  untreated net (our data's own scale; dn0 = rn0 = 0 at H = 0).
Primary (feedsplit), no-net reference vs Churcher chain, k = 50%: pyrethroid-only dn0 0.23 vs 0.18, rn0 0.48 vs 0.74,
sn0 0.29 vs 0.08; PBO West dn0 0.34 vs 0.26, rn0 0.49 vs 0.70, sn0 0.17 vs 0.04; PBO East dn0 0.40 vs 0.31, rn0 0.48 vs
0.66, sn0 0.12 vs 0.03; dual-AI dn0 0.52 vs 0.40, rn0 0.37 vs 0.59, sn0 0.11 vs 0.01. Our relations give more killing,
much less repelling and much more successful feeding per attempt than Churcher's chain applied to the same mortality;
the dual-AI vs pyrethroid-only gap in sn0 (0.29 -> 0.11) is wider in absolute terms than in Churcher's (0.08 -> 0.01).
Using these in malariasimulation would need: (1) a decision on the reference (no-net kp0 = 0.699 with rnm handling
worn nets, or untreated-net reference with the barrier effect elsewhere); (2) decay: our behavioural relations are
for the hazard at any age, so dn(t), rn(t) would follow from H(t) (chemical half-lives) rather than one gamman;
(3) per-draw dn0/rn0 by k and net type passed to set_bednets in place of net_params(m); (4) the residual misfits below
resolved first. Simulation inputs NOT changed.
### Exiting variant f3a_splPDENL_v7_feedexit (09:43-10:11 AWST, 26.8 min; 1 divergence, max Rhat 1.014 (mu_c0; z_c0 of
West African blocks 1.010-1.012), min ESS 308 mu_c0)
lam_exit 0.44 (0.34-0.56), lam_exit_c 0.19 (0.09-0.29), e0 typical block inv_logit(-0.17) = 0.46, sigma_e0 0.95,
rho_exit 0.039; feeding/deterrence parameters as the primary. Exiting residuals fail badly: hut design (all three
levels adjusted, East African p 7e-13), aged nets (p 1e-7), derived_pct flag, 9 trials adjusted. The exiting count
means different things by hut design (verandah traps in West African huts; window/exit traps in East African and
Ifakara huts; Malima/Tungu verandah catches x2) and the single-scaling form does not fit; exiting is not ready to use.
The mu_c0 / z_c0 mixing (Rhat 1.014) would need the block entry effects recentred before this variant is relied on.
Exiting variant mortality verdicts: 1/2/3/2/1/2 adjusted failures over 6 seeds (median 25.5 at 0.05).

## Variant feedhz (Nick, 5 Dec ~11:00 AWST): feeding in hazard form, the structure of the mortality model
Spec (after Nick's correction): P(fed_a) = exp(-F_a), F_a = exp(alpha_f[h(a)] + sigma_0f z_r0f[site] + sigma_eps0f
z_eps0f[trial]) + lam_fed (H_a - Hc_a) + lam_fed_c Hc_a; H_a = E_a H0_a exactly the mortality model's insecticide
hazard (exposure on the insecticide term only); baseline by hut design (data_v7 site/trial effects, non-centred);
no per-experiment p0_b. Deterrence as feedsplit (per-experiment entry rate). Mortality unchanged. Switch value feed 2.
Priors: alpha_f ~ N(log 0.7, 1); sigma_0f, sigma_eps0f ~ N+(0, 1); lam_fed, lam_fed_c ~ LogNormal(0, 1); rho_fed as before.
Hut design per feeding observation from share_v1/fit_data.R's hut table (4 Dec full-text corrections): 192 West
African, 79 East African, 17 Ifakara feeding arms; none unknown.
Code: share_v1/logs/joint_cond_before_feedhz.stan = model before this edit. New data fields NH, hut_f (size NF only
when feed 2) added with defaults (NH 0) to every share_v1/runpod/data/*.rds (fields only). Earlier B_f draft (exposure on
the whole hazard) was replaced before fitting, per Nick's correction.
Identity checks (R/check_identity.R): feed 0 on f3a_splPDENL_v7 data vs the pre-feeding model: 20 points, 762
parameters, max |log density diff| 0, max |grad diff| 0 (logs/check_feedhz_off.log).
Identity check feed 1 on f3a_splPDENL_v7_feedsplit data vs the model before this edit: 950 parameters, max |log density diff| 0, max |grad diff| 0 (logs/check_feedhz_feed1.log). Fit f3a_splPDENL_v7_feedhz started 11:04 AWST (compile + sampling).

## Variant feedhz2 (Nick, 5 Dec ~11:15 AWST): feedhz + deterrence entry rate with the mortality's trial structure
deter 2: log c_a = mu_c0 + sigma_cs z_cs[site] + sigma_ct z_ct[trial] + sigma_c0 z_c0[experiment] (data_v7 site and
trial as mortality; experiment block nested), non-centred, sigma_cs, sigma_ct ~ N+(0, 2) (sigma_c0 already N+(0, 2)).
Everything else as feedhz. Identity checks: feed 0 on the main data vs the pre-feeding model 0 / 0 (762 parameters;
logs/check_feedhz2_off.log); deter 1 (feedhz data) vs the model that fitted feedhz (stan/joint_cond_feed_hz1.stan) 0 / 0
(978 parameters; logs/check_feedhz2_hz1.log). Installed after the feedhz fit ended (share_v1/logs/joint_cond_before_feedhz2.stan
= the feedhz version); fit queued in tmux feedhz2_fit.
feedhz fit (11:04-11:28 AWST): R exited 1 AFTER saving the fit: I edited R/fit_feed.R while it ran and R read the changed tail of the file (syntax error after the sampling loop). The saved fit (share_v1/fits/f3a_splPDENL_v7_feedhz.rds, 11:28) is complete.
### feedhz results (fit 11:04-11:28 AWST, 22.1 min sampling; 6 divergences, max Rhat 1.007, min ESS 489 mu_c0)
lam_fed 1.18 (0.96-1.40), lam_fed_c 0.16 (0.06-0.28); alpha_f West -0.42 (-0.69 to -0.16), East 0.16 (-0.28 to 0.58),
Ifakara 0.56 (-0.38 to 1.43) (untreated fed at a typical site/trial exp(-exp(alpha_f)): 0.52, 0.31, 0.18);
sigma_0f (site) 0.43 (0.20-0.70), sigma_eps0f (trial) 0.36 (0.25-0.51): both levels used; rho_fed 0.032.
Feeding residuals (new trial): hut design no longer fails at the adjusted level (0.05 only); arm groups pass adjusted
(dual-AI and PBO West at 0.05); aged nets still fail adjusted (p 0.0002, less feeding than predicted); "All" and the
count flag fail adjusted because the PITs are hump-shaped (too few in the tails at both levels: the beta-binomial
predictive is too wide for many arms, overdispersion not uniform across arms); trials dual_w10 and
pbo_allossogbe2017_cove fail adjusted.
DECISION 14: no experiment-level random effect on log B_f (Nick's condition: only if the residuals show experiment-level
differences in untreated feeding that exposure cannot carry). Evidence: untreated arms in trials with several
experiments (dual_w20/21/22/26/27, Malima trials 10/11, kweka2019_MAGNet), fitted-level PITs 0.21-0.998; the only
extremes are dual_w20's untreated arms, which are ALL high together (U54 0.98, U56 0.998, U77 0.91, U55 0.62): a
trial-level offset between the trial's treated and untreated arms, not differences between its experiments; Kibondo's
three designs (13%, 4%, 7% fed) and Martin's rounds are covered (PITs 0.34-0.91). Block mean z within these trials
-0.5 to 0.9, no adjusted block failures.
feedhz mortality: 6-seed adjusted failures 1/4/2/3/2/4 (main 1/0/0/0/0/0, feedsplit 5/0/1/3/4/1); pyrethroid-only 72 h
deaths fails in 6/6 seeds (median p 0.0004), alpha-cypermethrin pyrethroid-only 4/6. Standard figure
share_v1/figures/fit_resid_f3a_splPDENL_v7_feedhz.png: pyrethroid-only 72 h panel p 0.009 (main 0.164), pyrethroid-only
aged-net panel p 0.001, red (main 0.012); PBO East aged 0.025 (main 0.208). Mortality parameters as feedsplit (g(0.5)
0.24, phi West 0.29, T_pyr 9.9 y; main 0.18, 0.17, 6.4).
share_v1/plot_net_types_cond.R: added f3a_splPDENL_v7_feedhz and _feedhz2 to its pyr_form lookup (it stopped with
"subscript out of bounds"); backup share_v1/logs/plot_net_types_cond_before_feedhz.R.
### feedhz2 results (fit 11:28-11:53 AWST, 25.7 min; 8 divergences, max Rhat 1.005, min ESS 835 sigma_ct)
Entry rate levels: sigma_cs (site) 0.66 (0.25-1.07), sigma_ct (trial) 0.67 (0.28-0.99), sigma_c0 (experiment) 0.50
(0.32-0.76): all three used; mu_c0 1.85 now mixes well (ESS 3523; 489 in feedhz). lam_det 0.30 (0.20-0.42), lam_det_c
0.17; feeding parameters identical to feedhz (lam_fed 1.18, lam_fed_c 0.16, alpha_f -0.43 / 0.16 / 0.55, sigma_0f 0.44,
sigma_eps0f 0.36).
Fit-name patterns: share_v1/fit_data.R and plot_net_types_cond.R matched _feed[a-z]* and so treated
f3a_splPDENL_v7_feedhz2 as a data_v6 fit (pit_hist stopped); changed to _feed[a-z0-9]* (backup
share_v1/logs/fit_data_before_feedhz2.R), and the same in feeding/R/fit_data.R. pit_beh.R skipped entering for deter 2
(condition deter == 1); fixed to deter >= 1 and rerun.
feedhz2 residuals: entering passes at the adjusted level everywhere (by arm group, net age, hut design, flag; no trial
fails even at 0.05; the new-trial level keeps each arm's fitted entry rate, so it tests the deterrence relation given
density); feeding as feedhz (aged nets, count flag, "All" adjusted; Ifakara adjusted here, 0.001 in feedhz:
Monte Carlo PIT noise around the 0.0009 threshold). Mortality 6-seed adjusted failures 1/2/4/3/2/1 (pyrethroid-only
72 h deaths 5 of 6 seeds); mortality parameters as feedhz. Standard figures share_v1/figures/fit_resid_*,
pit_covariates_*, pit_*_{new,fitted} for _feedhz and _feedhz2.

## Variants feedpw / feedpw2 (Nick, 5 Dec ~12:20 AWST): power link + feeding overdispersion by hut design
fed_pow 1: feeding insecticide term lam_fed (E_a (H0_a - Hc0_a))^g + lam_fed_c (E_a Hc0_a)^g, one g ~ LogNormal(0, 0.5);
fed_rho_hut 1: rho_fed[h] by hut design (same logit-normal prior each). feedpw = feedhz + both; feedpw2 = feedhz2 + both.
CHANGE beyond spec (name only): the exponent is called gam_fed in the code, because gamma_f is already the aged-share
parameter of the mortality model. powz(x, g) returns 0 at x = 0 (pow(0, g) has an undefined derivative in g; untreated
and non-dual components are exactly 0).
Backup: share_v1/logs/joint_cond_before_feedpw.stan (= stan/joint_cond_feed_hz2.stan, the code that fitted feedhz2).
Identity: feed 0 on the main data vs the pre-feeding model: log density and gradient diff 0 at 20 points
(logs/check_feedpw_off.log). Switches off on feedhz data vs the feedhz model: diff 0 at 20 points (logs/check_feedpw.log).
gam_fed = 1 with equal rho_fed[h] vs the feedhz model (one compiled model, R/check_pw_debug.R, logs/check_pw_debug.log),
after removing the extra prior terms (lognormal(1 | 0, 0.5) and two extra logit-normal rho priors): at 20 feedhz
posterior draws max |diff| 1.3e-10 on log densities ~ 2.9e5 (rounding); at 20 random points (sd 0.5 / 1 on the
unconstrained scale) diffs up to 10 only where the log density is -1e14 to -2.5e25 (net hazards to 1e23), i.e.
relative 1e-16 to 1e-20 = double rounding; at all points with |lp| < 1e12 |diff| <= 2e-4. Exact to rounding.
The deter 2 code path is unchanged from feedhz2 (checked in round 2).
feedpw fit started 12:28 AWST and was KILLED at ~12:29 on Nick's instruction (superseded: only feedpw2 is run); no output
kept. feedpw2 started ~12:29 AWST (tmux feedpw2_fit).

Extraction flag facet (pit_beh_tests.R): groups each residual by the source flag of that arm's observation in
data/arms_outcomes.csv: Blood-fed by fed_flag (count / derived_pct / compilation), Entering by nights_flag (printed /
derived_design: source of the hut-nights offset, not of the entry count), Exiting by exit_flag.

### feedpw2 results (fit 12:29-12:51 AWST, 22.0 min; 0 divergences, 0 treedepth hits, max Rhat 1.009 (s_0), min ESS 666 sigma_ct)
gam_fed 0.535 (0.436-0.646): concave link, prior median 1 excluded. lam_fed 1.07 (0.94-1.22), lam_fed_c 0.12 (0.04-0.24)
(units of H^gam_fed now). rho_fed West 0.035 (0.027-0.046), East 0.016 (0.008-0.031), Ifakara 0.025 (0.009-0.079)
(feedhz2 common 0.032). alpha_f -0.50 / 0.12 / 0.51; deterrence as feedhz2 (lam_det 0.23, sigma_cs/ct/c0 0.66/0.67/0.48).
Mortality: g(0.1/0.5/0.9) 0.109 / 0.205 / 0.61 (feedhz2 0.132 / 0.237 / 0.59; main 0.107 / 0.182 / 0.49); T_pyr 10.2;
sigma_x / epsx / xi 0.57 / 0.46 / 0.33; mu_x 1.04.
Feeding residuals (new-trial KS, threshold 0.00089): All 0.0056 (feedhz2 6e-5 adjusted fail); aged 0.0023 (feedhz2
0.00027 adjusted fail); West African huts 0.057, East 0.012, Ifakara 0.00057 (adjusted fail, 17 arms, mean z -0.35);
PBO West and Central 0.0038; trials dual_w10 and pbo_allossogbe2017_cove still adjusted fails. Hump: SD of z 0.79
(feedhz2 0.75), PITs in outer deciles 10.8% (expect 20%): per-hut rho did NOT remove the hump. Entering passes everywhere.
Mortality 6-seed adjusted failures 0/0/1/0/2/2 (feedhz2 1/2/4/3/2/1, main 1/0/0/0/0/0); pyrethroid-only 72 h deaths 0 of 6
seeds (median p 0.0027; feedhz2 5 of 6). fit_resid: pyrethroid-only 72 h p 0.053, aged pyrethroid-only 0.005 (orange).
dn0 table results/dn0_hz_f3a_splPDENL_v7_feedpw2.csv (R/dn0_hz.R).

## Variants feedpw3 / feedpw3t (Nick, 5 Dec ~13:40 AWST)
feedpw3 = feedpw2 with Ifakara merged into East African for the feeding baseline (decision 15); data only (NH 2), the
model code is feedpw2's (stan/joint_cond_feed_pw2.stan = share_v1/logs/joint_cond_before_feedpw3t.stan). Started 13:45.
feedpw3t = feedpw3 + re_t 1: every non-centred random effect ~ Student-t(nu, 0, 1) times its sigma, one shared
nu ~ Gamma(2, 0.1) (Juarez & Steel 2010). Families: bioassay model z_a, z_b (site level, slope), z_c (populations),
z_e, z_d (grid cells); hut background and exposure site/trial z_r0, z_eps0, z_rx, z_epsx (the prior is on the
rotated effects, which the single-trial-site rotation leaves unchanged); dual-AI arms z_xi; products z_nu; 24 h share
trials z_f; feeding baseline z_r0f, z_eps0f; entry rate z_c0, z_cs, z_ct (z_p0, z_e0 too, unused here).
NOT changed: spline increments dz_s (half-normal smoother of the k curve, not a grouping effect). Started 13:52.
Identity: re_t 0 on feedpw3 data vs the feedpw2 code: log density and gradient diff 0 at 20 points; feed 0 on the main
data vs the pre-feeding model diff 0 (logs/check_feedpw3t_off.log); re_t 1 at large nu vs re_t 0 (logs/check_feedpw3t.log, R/check_t.R):
the difference (Gamma prior of nu removed) is -0.29 / -0.029 / -0.0029 / -0.00029 / -0.000027 at nu = 1e3 ... 1e7
(exactly 1/nu, same at every point), then -0.00011 and -0.00083 at 1e8, 1e9: lgamma rounding of the t normalising
constant over the 1021 random effects, which R reproduces (-0.00083 at 1e9). The t switch reduces to feedpw3.
Check scripts: new-trial redraws of random effects use t(nu) draws when the fit has nu_re (rz() in share_v1/pit_hist.R,
feeding/R/pit_hist.R, feeding/R/pit_beh.R; new products in share_v1/plot_net_types_cond.R); unchanged for normal fits
(same rnorm calls). Backups share_v1/logs/pit_hist_before_feedpw3t.R, plot_net_types_cond_before_feedpw3t.R.
Fixed-nu fallback (nu = 4): coded and identity-checked as a standby while feedpw3t chain 4 was slow in early warmup
(~13:55-14:10); not needed (nu mixed: ESS 616, Rhat 1.002), so removed again (model, data field, scripts).

### feedpw3 results (fit 13:45-14:16 AWST, 30.4 min while feedpw3t ran; 1 divergence, max Rhat 1.013 sigma_ct, min ESS 467 sigma_ct)
alpha_f West -0.49, East (incl. Ifakara) 0.22 (untreated fed at a typical site 0.54 / 0.29); rho_fed 0.035 / 0.015;
gam_fed 0.53; lam_fed 1.07, lam_fed_c 0.12; mortality parameters as feedpw2 (g(0.5) 0.205, T_pyr 10.2).
Feeding (new-trial KS, threshold 0.00089): All 0.013, aged 0.029, West African 0.035, East African 0.20 (96 arms),
PBO West and Central 0.0025; trials failing adjusted dual_w10, pbo_allossogbe2017_cove and now dual_w22 (Lupiro:
every Lupiro arm sits low, untreated new-trial prediction 0.28 vs observed 0.04-0.13: a new East African site is
predicted to feed more than Lupiro; the trial KS again treats arms of one trial as independent). Entering: All 0.020,
everything else >= 0.03. PIT hump unchanged (SD of z 0.81, outer deciles 11%).
Mortality 6-seed adjusted failures 0/0/2/1/0/0; pyrethroid-only 72 h 0 of 6 (median p 0.0016). fit_resid: pyrethroid-only
72 h p 0.039, aged pyrethroid-only 0.005 (orange), PBO East aged 0.094.
### feedpw3t results (fit 13:52-14:24 AWST, 31.7 min; 0 divergences, max Rhat 1.008, min ESS 318 lp__, nu ESS 616)
nu 11.2 (4.1-44) (prior Gamma(2, 0.1) median 16.8): mild heavy tails, weakly identified. Random-effect SDs slightly
lower (sigma_0 0.67 vs 0.77, sigma_f 1.15 vs 1.31, sigma_ct 0.56 vs 0.68; t(11) has SD 1.1 sigma). Other parameters
as feedpw3. Feeding: All 0.0053, aged 0.032, West 0.024, East 0.29; same trials fail adjusted. Entering All 0.041.
Mortality 0/1/0/1/2/0; pyrethroid-only 72 h 0 of 6 (median 0.0015); fit_resid aged pyrethroid-only p 0.003 (red).
Verdict: the t random effects do not improve any check; feedpw3 is the better (simpler, equal or better) fit; dn0
table from feedpw3 (results/dn0_hz_f3a_splPDENL_v7_feedpw3.csv).

## FINAL hut model (Nick, 5 Dec ~14:40 AWST): f3a_splPDENL_v7_feedpw3
feedpw3 (normal random effects, Ifakara merged into East African for the feeding baseline) is the final hut model.
feedpw3t (Student-t random effects) is NOT adopted; the re_t switch stays in share_v1/joint_cond.stan, default off.

## No-net arms in the hut-extraction papers (5 Dec ~15:00 AWST; reading only, no fits)
Searched all 50 local papers of data/arm_paper_map.csv (pdftotext into extract/tmp_nonet/; the 2 unpublished sources
have no text) for no net / bare / unprotected / without a net / untreated hut / unsprayed / IRS or wall lining alone,
then read every hit, plus the Nash A2 and Churcher Data 2 compilations (no no-net arms). Findings in
data/no_net_arms.csv (23 rows; data_v7 and arms_outcomes.csv untouched), condition column:
- no_net_clean (4): a sleeper with no net and no insecticide.
  syme2021 untreated hut (Cove 2018, explicit): 711 in, 675 fed (95%), 12 dead 72 h, 322 exited; untreated net U39 55% fed.
  asale2014 unsprayed hut (Gilgel-Gibe 2011, implied): 793, 641 fed (81%), 324 dead 24 h, 335 exited; U1 59% fed.
  ngufor2014a trial-1 control, untreated wall lining (Tiassale 2012, implied): 53, 50 fed (94%), 9 dead; U14 (trial 2) 57%.
  ngufor2014b trial-1 control, untreated lining (VK5 2011, implied): 995, 781 fed (78%), 81 dead; U17 79%, U18 45% (later trials).
- no_net_IRS (5) and no_net_wall_insecticide (14): no net but insecticide on the walls (IRS, wall linings, net wall
  hangings): feeding is near the no-net level for non-repellent IRS (Syme 2021 91-92%), mortality/exiting are not a reference.
All are West African huts in the model's classes (Asale's Ethiopian plywood hut is classed West African). No East
African (or Ifakara) no-net arm exists in these papers. No paper says explicitly that a no-net arm was not used.
Cited no-net studies at the same site: Syme 2021 (Cove) cited by syme2023a, syme2023b; Ngufor 2014a (Tiassale) cited by
zahouli2023; Ngufor 2014b (VK5) cited by toe2018 (VK5 trial); Asale 2014 cited by yewhalaw2022 (Asendabo). For East
Africa only older cited work, not local and not checked: Lines, Myamba & Curtis 1987 (Med Vet Entomol 1:37-51, hut
trials of permethrin nets and eave curtains in Tanzania; cited by malima2008 at Muheza, and guillet2001) and Smith 1965
(Bull Ent Res 56:161-167, "egress ... from an untreated hut", the East African verandah-trap hut; cited by malima2008,
malima2013, mosha2008); whether either has a no-net arm with feeding counts needs the papers.

## Variant feedpw3nn (Nick, 5 Dec ~14:55 AWST): feedpw3 + the four clean no-net arms + a net-barrier term per outcome
Data (R/build_nn.R): NN1 syme2021 untreated hut (in trial syme2021_cove_2018), NN2 asale2014 unsprayed hut (in Nash
trial 3), NN3 ngufor2014a and NN4 ngufor2014b trial-1 controls, each in a NEW trial (ngufor2014a_tiassale_t1,
ngufor2014b_vdk_t1) at the existing site (Tiassale, VDK), because trial 1 is a separate six-week trial before the
trials in data_v7; site, era and bioassay population from the matching trial. Mortality as reported (NN1 72 h, the
others 24 h only), feeding for all four, entering for NN1, NN2 (hut-nights 96, 40 as U39, U1; same experiment blocks).
IRS / wall-lining no-net arms NOT used. data_v7 untouched: feeding/data/data_v7nn/ = data_v7 with these rows appended
(share_v1/fit_data.R and feeding/R/fit_data.R point _nn fits there; backup share_v1/logs/fit_data_before_feedpw3nn.R).
Model (nn switch, default off; net_a 1 for every arm with a net, untreated included, 0 for no-net arms):
  feeding F = exp(alpha_f[h] + site + trial) + bn_fed N + insecticide term (alpha_f = no-net baseline), bn_fed ~ N+(0, 2);
  background L72 = exp(alpha + site + trial) + bn_mort N + E H0, bn_mort ~ N(0, 0.2) truncated below at
    -min over trials with a net arm of exp(alpha + site + trial) (bound bm_lb(), parameter-dependent; the truncation
    term -normal_lccdf(lb) included);
  entering log mean = log c_a + log w_a - bn_det N - insecticide term, bn_det ~ N(0, 1).
CHANGES beyond spec (flagged): code names bn_fed / bn_mort / bn_det (beta_f is the 24 h share coefficient); no-net
arms carry type code 0 (no insecticide: zero net hazard; the untreated arms' 24 h share coefficient and tempering);
the truncation keeps the background of every trial WITH a net arm positive (L > 0 there; no-net arms have no bn term);
new-trial residual draws clamp exp(alpha + new effects) + bn_mort at 0 (pit_hist.R) if bn_mort < 0.
Identity (R/check_nn.R, logs/check_feedpw3nn.log): nn 0 on feedpw3 data vs the feedpw3 code: lp and gradient diff 0 at
20 points; nn 1 with every arm netted and bn_fed = 1e-300, bn_mort = bn_det = 0 vs nn 0, barrier priors removed:
|diff| <= 3e-6 where |lp| < 5e10, 0.88 at |lp| 5e16 (relative 2e-17: rounding). Feed 0 vs pre-feeding model: 0.
Check scripts: pit_hist.R (share_v1 and feeding) subtract bn_mort N from L72 before recovering H and add it back at
the new-trial level; pit_beh.R adds bn_fed N to the feeding baseline (entering: lc_d already includes -bn_det N) and
reads arms from fit_data()'s dir; no-net arms are labelled "No net" in the behavioural tests and fed_obs_pred (black);
plot_net_types_cond.R curves use the background with a net (exp(alpha) + bn_mort). Backups share_v1/logs/*_before_feedpw3nn.R.
Fit started 15:08 AWST (tmux feedpw3nn_fit); battery logs/post_feedpw3nn.sh chained (tmux post_nn).
### feedpw3nn results (fit 15:08-15:27 AWST, 18.6 min; 25 divergences (feedpw3: 1), 0 treedepth hits, max Rhat 1.006, min ESS 597 sigma_ct)
bn_fed 0.263 (0.162-0.360); bn_mort 0.004 (-0.029-0.029); bn_det 0.37 (-0.09-0.85). alpha_f West (no-net baseline)
-1.19, East -0.08 (East identified only jointly with bn_fed). Feeding-baseline SDs rose (sigma_0f 0.46 -> 0.72,
sigma_eps0f 0.38 -> 0.62: the same spread in untreated feeding now sits on a smaller exp(alpha_f + RE) part of the
hazard); mu_c0 1.84 -> 2.19 (no-net entry rate). Mortality parameters unchanged (g(0.5) 0.201, T_pyr 10.2).
Model no-net reference, West typical site: P(fed) 0.739 (0.597-0.843), P(survive 72 h) 0.921, kp0 = 0.678
(0.549-0.786) (Churcher 0.699); untreated net P(fed) 0.569, P(not deterred) 0.70 (0.43-1.11).
No-net arm residuals (fitted / new-trial PIT): fed NN1 0.93/0.90, NN2 0.43/0.61, NN3 0.59/0.89, NN4 0.40/0.58;
entering NN1 0.43/0.44, NN2 0.64/0.63; mortality NN1 (72 h) 0.38/0.13, NN2 (24 h) 0.25/0.99 (Gilgel-Gibe's high
background), NN3 0.92/0.86, NN4 0.48/0.62.
Checks: feeding All 0.033, aged 0.013, hut design passes (W 0.20, E 0.10), PBO West 0.0024; trials dual_w10, dual_w22,
pbo_allossogbe2017_cove fail adjusted (as feedpw3). Entering All 0.043. Mortality 6 seeds 1/0/3/0/0/0 (feedpw3
0/0/2/1/0/0); pyrethroid-only 72 h 0 of 6 (median 0.0023); fit_resid pyrethroid-only 72 h 0.033, aged pyrethroid-only
0.004 (red). dn0 table results/dn0_nn_<fit>.csv (R/dn0_nn.R), no-net reference results/noref_<fit>.csv.

## feedpw3nn DROPPED (Nick, 5 Dec ~16:30 AWST); figure of net probabilities from feedpw3
feedpw3 stays final; feedpw3nn is not reported; the nn switch stays in the code, default off. share_v1/plot_net_types_cond.R
restored from logs/plot_net_types_cond_before_feedpw3nn.R (the nn background edit had also swallowed the gamma_k
argument behind a comment; it only affected the dropped feedpw3nn figures).
Figure (R/plot_net_probabilities.R): share_v1/figures/net_probabilities_f3a_splPDENL_v7_feedpw3.{png,pdf}, quantiles in
results/net_probabilities_f3a_splPDENL_v7_feedpw3.csv. Sequential split of doc/supp_hut_trial_model.md (East African huts,
typical site and trial, 0.699), new nets, product-weighted as the hut predictions. Without product effects it reproduces
Nick's split_compare.R at k = 50% (pyrethroid-only d 0.18, r 0.63, s 0.18; dual-AI 0.53 / 0.41 / 0.06); with them dual-AI
is d 0.49, r 0.43, s 0.08 (Interceptor G2's product effect nu = -0.18).
Figure revised (Nick, 5 Dec ~17:10 AWST): rows = partition of attempts (feeding prevented 1 - s_n0 = entered and survived
but blocked + entered but killed d_n0 + repelled from entering 1 - p_enter; checked per draw to 1e-10); columns
pyrethroid-only, PBO (East solid + band; West and Central dashed median, dotted 95% bounds), dual-AI; untreated net grey
line + band behind; x labels bottom row only. CSV rewritten with the new quantities (and untreated-net rows).
Figure revised again (~17:30 AWST): PBO West and Central lines black; background stacks of the composition at the
posterior mean (bottom up repelled from entering, entered but killed, entered and survived but blocked; tints of the
column colour at 22/13/6% strength, PBO: East), repeated in all rows; CSV gains a posterior-mean column. No key (every
panel is filled by the stack up to row A's mean): layers described in the caption.
Figure revised (~17:45 AWST): untreated-net layers removed (untreated net kept in the CSV: prevents 0.616 of attempts, mean, all as entered and survived but blocked); lines are posterior means (row A's line = top of the stack), West and Central dashed line too; bands unchanged.
New figure (~18:00 AWST): share_v1/figures/net_composition_f3a_splPDENL_v7_feedpw3.{png,pdf} (R/plot_net_composition.R, results/net_composition_<fit>.csv): stacked composition (repelled / killed / blocked / fed), rows upper 95% / mean / lower 95% of feeding prevented as kernel-weighted conditional compositions in rank space over all 8000 draws; kernel SD 0.01 (0.005 left visible wiggles; 280 effective draws); parts sum to 1 (2e-16), fed/blocked boundary within 0.0027 of the pointwise quantile; PBO = East only.
net_composition revised (~18:20 AWST): interval rows washed out (fills 50% towards white), Mean row full colour (legend); PBO column fills = East, black dashed lines = PBO West and Central's three internal layer boundaries (its own means / own-ranked conditional bounds); CSV now also has PBO, West and Central.

## Composition figures, revision (5 Dec 2026)
net_composition_f3a_splPDENL_v7_feedpw3.png and new net_composition_age_f3a_splPDENL_v7_feedpw3.png (AGE=1 in
R/plot_net_composition.R): rows Mean (top), Upper 95%, Lower 95%; layer colours more saturated (#6F98B8, #B5523B,
#DDBF7E, #6E9E5F); PBO West and Central boundaries dark grey #404040, washed 50% towards white in the bound rows. The age
figure is against net age 0-3 y at bioassay mortality 50% (k_behaviour of share_v1/plot_net_types_cond.R's age figure),
hazards decayed by each chemical's half-life (T_pyr, T_PBO, T_chl); bound rows ranked by feeding prevented at each age.

## Net draws for simulation design v5 (5 Dec 2026)
mint_sim/make_net_draws_v5.R (ir_cube_epi_impact working tree, uncommitted) writes
mint_sim/results/net_draws_f3a_splPDENL_v7_feedpw3.csv (+ _check.csv): s, q, dn0, rn0, gamman per type (pyr, pbo_east,
pbo_west, dual), 200 draws x k 0-1. gamman: least squares of dn0 exp(-t/gamman) on the hut model's d_n0(t), 0-3 y,
logistic retention 2.5 y, k 20. 186 of 80,400 fits at the 1e6-day bound (k >= 0.88: d_n0 does not fall with age,
as entry rises while killing among entrants falls).

## Composition figures, Nash order and comparison (5 Dec 2026)
Classes stacked in Nash's order, bottom up (Mosq-Net-Efficacy "R code/Fig 1 LGH v2.R", rand_draws(): Fed, Repelled,
Deterred, Killed): fed successfully (muted red #C0625A), entered and survived but blocked (= Repelled, muted orange
#E0A85E), repelled from entering (= Deterred, muted green #86AE6E), entered but killed (= Killed, muted blue #6A93BA).
Direct labels in the Mean / pyrethroid-only panel; a class too thin for its label gets it just below with a leader.
Interval rows washed 35% towards white (fills and PBO West lines). NASH=1: net_composition_nash_[age_]<fit>.png, Nash's
exact colours (Paired #FB9A99, #FDBF6F, #B2DF8A, #A6CEE3; label text darkred, darkorange, darkgreen, darkblue) and
classes by Churcher's construction on hut-scale probabilities (Fed n1n0 suc_hut, Repelled n1n0 rep_hut, Deterred
1 - n1n0, Killed n1n0 mort_hut; mort_hut with background, no 0.699 scaling).

## Variant feedpw3d (Nick, 5 Dec ~18:15 AWST): feedpw3 + power link on deterrence
det_pow 1 (switch, default off): entering insecticide term lam_det (H - Hc)^zeta_d + lam_det_c Hc^zeta_d, one zeta_d ~
LogNormal(0, 0.5) (lam_det, lam_det_c = Nick's theta_d, theta_dc). Data: R/build_pw3d.R (feedpw3 data + det_pow 1).
Identity (R/check_pw3d.R, logs/check_feedpw3d.log): det_pow 0 vs feedpw3 code: lp and gradient diff 0 at 20 points;
det_pow 1 with zeta_d = 1 vs det_pow 0 (prior removed): relative diff <= 1e-17 (rounding). Backups share_v1/logs/
joint_cond_before_feedpw3d.stan, plot_net_types_cond_, pit_beh_, fit_feed_, dn0_hz_before_feedpw3d. pit_beh.R: zeta_d in
the entering exponent; also fixed the nn edit's if_else (FALSE not recycled) that broke non-nn fits.
Fit 18:24-18:52 AWST, 27.3 min; 1 divergence, max Rhat 1.008, min ESS 1020 (sigma_ct).
zeta_d 0.41 (0.25-0.61); lam_det 0.37 (0.27-0.48) (feedpw3 0.23); lam_det_c 0.16 (0.07-0.27). Entering residuals all pass
(All 0.096; feedpw3 0.020). Feeding All 0.021 (0.013). Mortality 6 seeds 2/0/2/2/0/2 (feedpw3 0/0/2/1/0/0):
alpha-cypermethrin pyrethroid-only fails adjusted in 4 seeds. Deterrence comparison: results/deter_compare_*.csv
(R/deter_compare.R). Net-age figure vs Nash / MINT: share_v1/figures/net_composition_age_vs_nash_<fit>.png.

## Variant feedpw3r (Nick, 5 Dec ~20:10 AWST, corrected spec): regional effect of resistance only
reg_res 1: log g_r(k) = log g(1) + rho_r [log g(k) - log g(1)], rho_WC = 1, log_rhoE ~ N(0, 0.5^2) at east_s sites;
g_r replaces g in every outcome (PBO restoration phi_r (g(1) - g_r(k))). (The first spec, a level multiplier m_E, was
stopped before sampling ended and its code removed.) Identity (R/check_pw3r.R, logs/check_feedpw3r.log): reg_res 0 vs
feedpw3 code diff 0; reg_res 1 with log_rhoE = 0 relative diff <= 1e-17. Fit 20:16-20:41 AWST, 25.2 min, 0 divergences,
max Rhat 1.007, min ESS 846 (sigma_ct). (fit_feed.R was edited while it ran for feedpw3ro: only its final print failed,
after saveRDS.) log rho_E -0.09 (-0.46 to 0.25). Mortality 6 seeds 0/3/2/2/1/0 (feedpw3 0/0/2/1/0/0).
Scripts: R/region_resid_plot.R, R/region_re.R, R/g_region.R (all by fit).

## Variant feedro (Nick, 5 Dec ~21:40 AWST): feedpw3ro with the feeding power removed (fed_pow 0)
Data analysis/hut_model/feeding/R/build_ro.R (feedpw3ro data, fed_pow 0); post battery feeding/R/run_post_ro.sh (repo code).
Fit 22:08-22:47 AWST, 38.2 min; 30 divergences, max Rhat 1.004, min ESS 1278 (sigma_eps0). log rho_or (kill E, feed WC,
feed E, enter WC, enter E): 0.12 (-0.16 to 0.48), -0.74 (-1.15 to -0.44), -0.98 (-1.58 to -0.46), -0.44 (-1.03 to 0.15),
-0.62 (-1.39 to 0.18). lam_fed 0.54. Feeding All 0.00088 (fails adjusted); entering All 0.055. Mortality 6 seeds
0/0/0/1/0/1 (feedpw3 0/0/2/1/0/0, feedpw3ro 0/3/3/0/0/0).
