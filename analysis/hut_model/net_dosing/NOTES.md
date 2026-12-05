# Pyrethroid dose on dual-AI nets vs the pyrethroid-only nets they were compared with (2 Dec 2026)

Literature and specifications only. Nothing was fitted. Data read from `joint_v4/data_v5/arms.csv` and `trials.csv` (not modified).
Units throughout: g/kg = grams of active ingredient (AI) per kg of netting; mg/m2 = mg of AI per square metre of netting;
denier = yarn linear density (g per 9000 m); "ratio" = dual-AI net's pyrethroid divided by the pyrethroid-only net's, same units top and bottom.

## Answer

Yes, the dose differs, and the direction depends on the product.

- **Interceptor G2 (IG2)** carries **half** the pyrethroid of its comparator, Interceptor: 100 vs 200 mg/m2 alpha-cypermethrin by
  specification (2.4 vs 5.0 g/kg on the same 100-denier, 40 g/m2 polyester). Measured contents of unwashed nets (8 measurements
  from 7 trials) give ratios of 0.40-0.58 (median 0.50). This is the comparison in 34 of the 38 trials that have both types, covering 58 of the 65
  dual-AI arms (15 of the 34 trials are unpublished Churcher 2024 rows whose products are assumed).
- **PermaNet Dual** carries **1.5 times** the pyrethroid of its comparator, PermaNet 2.0: 84 vs 55 mg/m2 deltamethrin (2.1 vs
  1.4 g/kg on 100-denier polyester). Measured ratios: 1.83 (Syme 2023a, g/kg), 1.26 and 1.70 (Zahouli 2023, two batches, mg/m2).
  Only 2 trials and 3 arms.
- The other 2 pairs are not same-pyrethroid comparisons by dose: IG2 vs PermaNet 2.0 (alpha-cypermethrin vs deltamethrin;
  dual_w3, dual_w19), and IG2 vs Royal Sentry (dual_w32: 100 vs 261 mg/m2 alpha-cypermethrin, ratio 0.38, but coated polyester vs
  incorporated polyethylene).

So within IG2 trials the dose ratio is consistent (one manufacturer, fixed specifications, measured values close to them).
Across dual-AI products it is not: one average "dual-AI" pyrethroid level would be, in effect, IG2's level (62 of 65 dual-AI arms
are IG2), with PermaNet Dual's 3 arms on the opposite side of their comparator.

## Products in the data (pyrethroid and dual types only)

Full specifications, sources and disagreements: `products.csv`. Columns: arms = data_v5 arms of that product (all ages);
unused = age_years 0; trials = distinct data_v5 trials; loading in mg/m2 (nominal); content in g/kg (nominal).

| product | type | arms | unused | trials | pyrethroid | pyrethroid g/kg | pyrethroid mg/m2 | second AI (mg/m2) | fabric, technology |
|---|---|---|---|---|---|---|---|---|---|
| Interceptor G2 | dual-AI | 62 | 47 | 37 | alpha-cypermethrin | 2.4 (100 den); 3.2 (75 den) | 100 | chlorfenapyr 200 | polyester, coated |
| PermaNet Dual | dual-AI | 3 | 3 | 2 | deltamethrin | 2.1 | 84 | chlorfenapyr 200 | polyester 100 den, coated |
| Interceptor | pyr-only | 59 | 46 | 36 | alpha-cypermethrin | 5.0 (100 den); 6.7 (75 den) | 200 | - | polyester, coated |
| PermaNet 2.0 | pyr-only | 21 | 21 | 21 | deltamethrin | 1.4 (100, 150 den); 1.8 (75 den) | 55 | - | polyester, coated |
| Royal Sentry | pyr-only | 1 | 1 | 1 | alpha-cypermethrin | 5.8 | 261 | - | polyethylene 150 den, incorporated |
| DuraNet, MAGNet | pyr-only | 6, 2 | 6, 2 | 6, 2 | alpha-cypermethrin | 5.8 | 261 | - | polyethylene 150 den, incorporated |
| Royal Sentry 2.0 | pyr-only | 1 | 1 | 1 | alpha-cypermethrin | 5.8 | 203 | - | polyethylene 120 den, incorporated |
| Olyset Net | pyr-only | 14 | 14 | 13 | permethrin | 20 | not in WHO spec; papers 860 or 1000 | - | polyethylene 150 den, incorporated |
| DawaPlus 2.0 | pyr-only | 3 | 3 | 3 | deltamethrin | 2.0 (100 den); 2.7 (75 den) | 80 | - | polyester, coated |
| Yorkool LN | pyr-only | 1 | 1 | 1 | deltamethrin | 1.8 (75 den) | 55 | - | polyester, coated |
| PermaNet (2000 product) | pyr-only | 1 | 1 | 1 | deltamethrin | not stated | 50 | - | polyester, coated |

Sources: WHO specifications 454+570/LN (IG2), 454/LN/1 (Interceptor), 333/LN/1 (PermaNet 2.0, Yorkool), 333/LN/2 (DawaPlus 2.0),
454/LN/2 (DuraNet, MAGNet, Royal Sentry), 454/LN/4 (Royal Sentry 2.0), 331/LN (Olyset); WHO PQ WHOPAR P-03228 Part 4 (PermaNet
Dual); WHOPES 2017 report section 2 (IG2); Guillet 2001 abstract (PermaNet). Tolerance is +/-25% of the declared g/kg for all.
No product in any dual-AI trial has part-net differences (roof vs sides); the only mosaic product in these papers is PermaNet 3.0,
a PBO net, outside this comparison.

## Measured pyrethroid content of the nets tested (unwashed, new)

Ratio = IG2 alpha-cypermethrin / Interceptor alpha-cypermethrin (both 100-denier polyester, so g/kg and mg/m2 ratios agree).
Per-trial detail and sources: `trials.csv`.

| trial | source | IG2 | Interceptor | ratio | note |
|---|---|---|---|---|---|
| Nash trial 13 | N'Guessan 2016 Fig 2A | 96 mg/m2 | 165 mg/m2 | 0.58 | unused nets; hut nets after trial 79 vs 161 mg/m2 (0.49) |
| Nash trial 26 | Tungu 2021 Table 4 | 2.12 g/kg | 3.63 g/kg | 0.58 | after trial only; Interceptor below its lower limit (3.75 g/kg) |
| Nash trial 33 | WHOPES 2017 Table 2.6 | 2.10 g/kg | 5.20 g/kg | 0.40 | converted by WHOPES from mg/m2 at 40 g/m2 |
| Nash trial 35 | Tungu 2021 Table 4 | 2.81 g/kg | 5.55 g/kg | 0.51 | |
| dual_w1 | WHOPES 2017 Table 2.10 | 2.72 g/kg | 6.19 g/kg | 0.44 | means of 2 nets each; one Interceptor net 6.86 g/kg, above limit |
| dual_w20 | Agbevo 2024 Table S2 | 2.6 g/kg | 6.3 g/kg | 0.41 | |
| dual_w20 | Syme 2023b Table S1 | 2.6 g/kg | 5.3 g/kg | 0.49 | trial 1, before trial |
| dual_w21 | Syme 2025 Table S3 | 2.6 g/kg | 6.3 g/kg | 0.41 | same values as Agbevo 2024: probably the same analysis, not independent |
| dual_w26, w27 | Mosha 2022 appendix S5 | 2.5 g/kg | 4.7 g/kg | 0.53 | new nets of the Misungwi cRCT supply, not the hut nets themselves |

PermaNet Dual / PermaNet 2.0 (deltamethrin): dual_w3 2.29 / 1.25 g/kg = 1.83 (Syme 2023a Table 5); dual_w33 batch A
1.84 g/kg x 39.8 g/m2 = 73 mg/m2, batch B 2.41 x 41.1 = 99 mg/m2, PermaNet 2.0 1.34 x 43.4 = 58 mg/m2, ratios 1.26 and 1.70
(Zahouli 2023 Table 2).

No chemistry for the hut nets in Ngufor 2017, Sovegnon 2024, Fagbohoun 2026 (hut nets), Kibondo 2022, Lissenden 2025,
Oruni 2026, Sanou 2026 or Tchouakui 2023. Unwashed pyrethroid-only nets in 24-hour-only trials (no dual-AI arm), where found,
were close to specification (e.g. PermaNet 2.0 1.31-2.53 g/kg, Corbel 2010, the Pitoa net above its 2.25 g/kg limit;
Olyset Net 19.7 g/kg, Pennetier 2013).

## Washing

- Every pyrethroid and dual-AI arm in data_v5 is either a new unwashed net (age_years 0) or a household-used net
  (age_years 0.5-3, "G" arms). No arm is a laboratory-washed net. data_v5 has no washing column: washing shows only in three
  product strings ("unwashed": B8, B16, B43) and in "new" (Martin 2024a arms).
- Most dual-AI papers also tested nets washed 20 times (some 15 times); those arms were left out. I checked each published
  dual-AI trial's arms against the paper's unwashed columns by n caught: all match. Lissenden 2025 states "Nets were unwashed"
  (the review page had this as not mentioned). The 15 unpublished Churcher rows are unwashed per Churcher 2024 Methods ("Data were
  restricted to unwashed WHO recommended ITN products").
- 24-hour-only pyrethroid arms: Nash 2021 Database A1 gives N_washes = 0 for all; where a paper was read, the arm matches the
  unwashed column. Not verified: pbo_allossogbe2017_cove, pbo_nguessan2010_Akron_2008 (papers not read).
- So the within-trial comparisons are unwashed vs unwashed. Washing would shift the ratio: after 20 washes IG2 kept 59-81% of
  its alpha-cypermethrin and Interceptor 9-44% (N'Guessan 2016, Tungu 2021, WHOPES 2017 for Camara, Syme 2025). Household use
  does the same more slowly: Benin cohort (Agbevo 2024 Table S2) ratio 0.84, 0.75, 1.11 at 12, 24, 36 months; Tanzania cohort
  (Mosha 2022/2024 appendices) 0.57, 0.44, 0.88. This matters for the field-aged G arms.

## Other material and manufacturing differences

- IG2 vs Interceptor: same manufacturer (BASF), same fabric (multifilament polyester, 100 denier, 40 g/m2 in every trial that
  states it), both coated. The binder differs: WHOPES 2017 describes IG2's AIs as "bound to the fibres in a resin coating";
  N'Guessan 2016 reads IG2's better wash retention as "stronger binding of pyrethroid in Interceptor G2 compared to Interceptor".
  Laboratory wash-resistance index for alpha-cypermethrin: IG2 96.9%, Interceptor 90.8% (WHOPES 2017 Phase I; retention after
  25 washes 42.7% vs 9.0%).
- PermaNet Dual vs PermaNet 2.0: same manufacturer (Vestergaard), 100-denier polyester, 40 g/m2, both coated. Deltamethrin
  retention after 20 washes 42% vs 17% (Syme 2023a), 43% vs 6% (Zahouli 2023 batch B), 24% vs 12% (Syme 2024 laboratory).
- Royal Sentry (dual_w32) differs in fabric (150-denier polyethylene monofilament) and technology (incorporated), as well as dose.

## Evidence on the pyrethroid's bioavailability or effect on dual-AI nets

Susceptible An. gambiae Kisumu, WHO cone, 3-minute exposure, new unwashed nets (% mortality; hours = holding time):

| source | IG2 | comparator | other |
|---|---|---|---|
| WHOPES 2017 Phase I laboratory (Table 2.9) | 33% (24 h), 48% (72 h); knockdown 100% | not in table | 82% (72 h) after 1 wash |
| N'Guessan 2016 | 58% (72 h); WHOPES 2017 text gives 49% | Interceptor 100% | chlorfenapyr-only net 42% |
| Camara 2018 Table 2 | 42% (72 h), knockdown 61% | Interceptor 99%, knockdown 97% | both 100% after 20 washes; IG2 35% after the hut trial |
| Kibondo 2022 | 42.2% (72 h); 2/60 pieces pass | Interceptor 88.3%; 50/60 pass | Ae. aegypti 6.0% vs 44.7% |
| Martin 2024b Table S3 (Misungwi new nets) | 38% (24 h), knockdown 91%; 11/30 nets pass | Interceptor 96%, knockdown 99%; 30/30 pass | |
| WHOPES 2017 text (Tungu trial 1) | 60% (24 h), 100% (72 h) | Interceptor 96% (72 h) | Tungu 2021 text instead says IG2 100% at 24 h |
| Syme 2023a Table S2 | 17% (72 h), knockdown 77% | PermaNet 2.0 100%, knockdown 100% | PermaNet Dual 46%, knockdown 90% |
| Syme 2024 laboratory (PLoS One) | 33% (24 h) | PermaNet 2.0 44% | PermaNet Dual 72% (preliminary test); 39% unwashed in the wash study |
| Zahouli 2023 | - | PermaNet 2.0 above 80% | PermaNet Dual 70% and 76% (unused batches A, B); knockdown 90-100% |

- In overnight tunnel tests with Kisumu, IG2 and its comparators all kill 94-100% (N'Guessan 2016; Kibondo 2022: 94.0% vs
  99.1%; WHOPES 2017 Phase I 94-98%; Syme 2024: all three products at least 99%).
- What the authors say: Camara 2018, "the washing procedure increased the bio-availability of the active ingredient on the net
  surface"; Syme 2024 attributes the higher cone mortality of washed PermaNet Dual and PermaNet 2.0 to deltamethrin crystallising
  on the surface of new nets and washing leaving the "amorphous bioavailable insecticide"; Martin 2024b notes Interceptor "uses a
  different treatment technology than Royal Guard, which could lead to differences in insecticide surface concentration"; WHOPES
  2017 records IG2's alpha-cypermethrin regeneration time as 1 day; N'Guessan 2016 shows alpha-cypermethrin crystals on the
  IG2 fibre surface (SEM, Fig 2B) and concludes both AIs were "bio-available".
- In huts, N'Guessan 2016 attributes IG2's blood-feeding inhibition to its alpha-cypermethrin, "as indicated by the similarity
  of response between mixture LN and pyrethroid-only LN" (60% vs 57% unwashed); Tungu 2021 draws the same inference.
- Limits: a 3-minute cone mostly measures the pyrethroid (chlorfenapyr-only nets gave 42% in N'Guessan 2016 and 2% at 24 h in the
  WHOPES 2017 preliminary test), but the chlorfenapyr contributes something at 72 h. No study measured surface (bioavailable)
  pyrethroid directly. Ngufor 2024 (Benin cohort) tested alpha-cypermethrin by cone on Interceptor and Royal Guard only, not on IG2.

## Flags

1. The 15 unpublished Churcher rows (dual_w2, w4-w9, w11-w18) have assumed products. Churcher 2024 included PermaNet Dual as well
   as IG2, so some rows could be PermaNet Dual with a PermaNet 2.0 comparator.
2. Martin 2024a's ratio comes from the cRCT's new nets (Mosha 2022), not from the hut nets.
3. Agbevo 2024 and Syme 2025 print identical new-net contents; treat them as one measurement.
4. WHOPES converted N'Guessan 2016 and Bayili 2017 contents from mg/m2 to g/kg at a nominal 40 g/m2.
5. Tungu 2021 and WHOPES 2017 disagree on IG2's 24-hour cone mortality in Tungu trial 1 (100% vs 60%).
6. Olyset Net has no mg/m2 in its WHO specification; papers give 860 or 1000 mg/m2. Not used in any dual-AI comparison.
7. Oruni 2026 Table 1 calls IG2 "polyester and polyethylene"; every other source says polyester.
8. Non-dual pyrethroid-only trials: measured contents taken only where quickly found (`trials.csv` marks the rest "not
   extracted" or "not checked").

Files: `products.csv` (one row per normalised product), `trials.csv` (one row per data_v5 trial with a pyrethroid or dual arm;
dual-AI trials first). Both CSVs are written by `build_net_dosing.py` (data_v5 counts plus the hand-entered, sourced values in the script).
