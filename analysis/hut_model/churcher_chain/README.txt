Churcher et al. 2024: the chain from experimental hut outcomes to malariasimulation net parameters
Read-only check, 30 Nov 2026. No fitting; small formula checks only.

Sources read
  churcher_check/papers/churcher2024_supp/mmc1.txt   appendix 1 (S18-S27 at lines 348-500, Table S2 430-452)
  churcher_check/papers/churcher2024.txt              main text (methods 155-182, discussion 747-755)
  churcher_check/papers/churcher2024_supp/mmc3-5.csv  appendices 3-5 (= parameters/*_march2024.csv)
  nash_replicate/Mosq-Net-Efficacy (057ac81)          Part 3, Part 4, Part 5 (all), Part 6, Stan models, parameters/
  mint_noise/mint_v2_userguide_wayback20240316.txt    MINT v2 guide (= mmc6)
  dual_ai/mint_rerun/repos/malariasimulation (3.0.1)  R/vector_control.R, R/vector_control_parameters.R,
                                                      R/biting_process.R, R/mosquito_biology.R, vignette
  dual_ai/mint_rerun/repos/CosmoNaught_MINT, CosmoNaught_spearMINT, site, africa_LSM_impact

Scripts and outputs here
  check_part3.R / .out         rows in the Part 3 fits by net class; Part 3 posterior summaries;
                               pyrrole rows: 24 h vs 72 h deaths, feeding, bounds on fed-and-dead
  check_dead_comb.R / .out     N_dead_comb is 24 h for pyrethroid-only and PBO rows, 72 h for pyrrole rows
  check_chain.R / .out         the chain at the median Part 3 parameters; rn0 = g(dn0) across all tables;
                               half-life formula vs the May 2022 and March 2024 tables; gamman units
  check_feeding_fit.R / .out   observed fed-and-alive and entry ratios vs the Part 3 curves; washed pyrrole rows
  check_sensitivity.R / .out   dN0, rN0, sN0 under Part 3 draws, under P_control, and with fed-then-dead as bites

Notation: m = hut mortality (proportion of mosquitoes entering the treated hut that die), s = 1 - m.
"resistance" in every table = bioassay survival (proportion).

1. Hut outcomes to per-attempt probabilities (Part 5 march 2024.R 244-287; Part 5 median.R 222-265)
   deterred      D = e * exp(d * (1 - exp(c*s)) / c)         [S18; c=delta3, d=delta2, e=delta1]
   fed & alive   K = 1 - exp(b * (1 - exp(a*s)) / a)         [S19; a=4.17, b=0.0194; S19 as printed swaps theta1/theta2]
   exit unfed    J = 1 - K - m
   n  = 1 - D ;  k' = min(n*K, k0) ;  l' = n*m ;  j' = n*J + (1 - n) ;  k0 = 0.699
   sN0 = k'/k0 ;  dN0 = (1 - sN0) * l'/(l' + j') ;  rN0 = (1 - sN0) * j'/(l' + j')
   malariasimulation: dn0 = dN0, rn = rN0, rnm = 0.24, gamman = 365 * H / ln 2 (days; H = half-life in years)
   Medians used (not draws): c 1.494, d 0.1261, e 0.4123, a 4.170, b 0.0194. Cap k0 never binds (max n*K = 0.178).
   "Killed" = N_dead_comb = all dead, fed or unfed: 24 h for pyrethroid-only and PBO rows, 72 h for pyrrole rows.
   Fed-and-alive in the fit data = N_fed * (1 - m) (Part 3 line 309): feeding assumed independent of death.
   So fed-then-died mosquitoes are in m and become dN0.
   malariasimulation: dn = killed without biting. prob_bitten = prob_bitten_survives = 1 - phiB + phiB*sN
   (R/vector_control.R 84-94); nets have no bite-then-die pathway (IRS does, via ss).
   Pyrrole rows, public file (10 unwashed): 24 h 0.497, 72 h 0.565 (12% of 72 h deaths after 24 h); fed 0.344;
   share of 72 h deaths that had fed: 9% to 44% (bounds), 30% if independent. No fed x dead counts in the data.

2. Deterrence and feeding
   Fitted together to all unwashed WHO-recommended nets incl. pyrrole (public file: 48 pyr-only, 27 PBO, 10 pyrrole).
   One curve for all net types; only medians reach the tables and MINT.
   rn0 = g(dn0) to within 0.003 across all net types in every table (May 2022, Mar 2024, Jul 2024, site).
   Curves vs data: fitted fed-and-alive is 2-5x below observed (pooled pyrrole 0.043 vs 0.175; pyr-only 0.082 vs
   0.194); Fig S1B shows the same. Entry ratio used, 1 - D = 0.59-0.67, vs observed N_total/N_Control pooled 0.86 (median row 0.74)
   (pyr-only 0.98, PBO 0.74, pyrrole 0.77). The Stan model's entry ratio is (1 - D)/P_control; Part 5 drops
   P_control (not in the saved extract). With P_control 0.75, dN0 would be ~30% higher.
   Feeding Stan priors in the repo (a ~ N(8, 0.3), b ~ N(0, 0.01)) do not match the saved posterior (a = 4.17).

3. Durability
   H(m) = 2.64 * P(m_max) / P(m),  P(m) = plogis(mu + rho*m),  m_max = pyr-only m at 0% bioassay survival.
   May 2022 tables: mu 2.66157, rho -4.05578 (= Table S2); gamman column = half-life in years; pyrrole gamman is
     the pyrethroid-only value at the same bioassay level (Part 5 median.R line 496; commit 6bdbdce, 17 May 2022).
   Mar 2024 tables (Appendices 3-5): mu -2.36, rho -3.05 (not Table S2); gamman = H/ln2; pyrrole H =
     max(own-mortality H, pyr-only H at the same dn0) -> longer than pyr-only (3.0 vs 2.64 yr at 0%).
   Jul 2024 (MINT emulator): gamman = H/ln2 from own mortality (pyrrole shorter than pyr-only at 100%).
   malariasimulation: bednet_decay = exp(-t/gamman): gamman is a mean lifetime. The 2022 validation scripts
     passed H*365 directly (effective half-life 0.69 H). Part 6 and the site package divide by ln 2.
   User guide "pyrrole impact constant over time": sits with the IRS-susceptibility bullet; appendix 905-908 says
     chlorfenapyr resistance is not modelled. Read as "no chlorfenapyr resistance". No public table or
     malariasimulation 3.0.1 option keeps a non-decaying pyrrole component; the whole dn0 decays with gamman.
   Retention: same for all nets. Guide v2: half still using nets at 3 years (v1: 5 years). retention in
     malariasimulation = mean of an exponential; MINT v2 value not public.

4. Other: rnm 0.24 (Griffin 2010), same for all nets; repellence and killing decay together; exiting mosquitoes
   survive and retry; one parameter set for all species; washing data for pyrrole nets not used (20 washes:
   no consistent fall in 72 h mortality); control mortality not subtracted (untreated arms of the pyrrole trials: 0-23% dead at 72 h);
   Part 5 evaluates the pyrrole curve (fitted on 72 h pyr-only mortality) at 24 h pyr-only hut mortality.

The full write-up went to the caller in the final report.
