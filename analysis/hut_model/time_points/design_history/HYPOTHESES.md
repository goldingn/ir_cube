# Why might pre-2014/15 hut trials kill more, and later trials fewer, than bioassays predict? Hypotheses (4 Dec 2026)

(Written by a literature-review agent. Follows REPORT.md in this folder, which covers holding time, holding
temperature in the WHO texts, the control-mortality rule and hut design. Those points are not repeated here except
where a new source adds to them.)

All times count from the morning collection. "Untreated 24 h" = (dead at collection + dead by 24 h of holding) / n in
the untreated-net arm.

## 0. A fact from our own data that ranks the hypotheses

Untreated-arm mortality fell sharply, but only from 2017, and mostly at sites in the IVCC/LSHTM quality-management
(GLP) network. Source: `joint_v4/data_v5/arms.csv` (untreated arms with a 24 h count) and `trials.csv` (trial year).

Untreated 24 h mortality by era. Columns: arms = number of untreated arms; n = mosquitoes collected in them; pooled =
100 × sum of dead / sum of n (%); median and IQR = across arms (%).

| Trial year | arms | n | pooled (%) | median (%) | IQR (%) |
|---|---|---|---|---|---|
| before 2014 | 22 | 9254 | 9.8 | 7.5 | 4.1-13.9 |
| 2014-2016 | 14 | 8397 | 8.7 | 6.9 | 2.8-10.9 |
| 2017 on | 22 | 20069 | 2.9 | 2.4 | 0.8-4.6 |

Same sites before and after. Columns: pooled untreated 24 h mortality (%) per era; number of untreated arms in
brackets; GLP = site's OECD GLP certification (sources in section 3).

| Site (operator) | before 2014 (%) | 2014-2016 (%) | 2017 on (%) | GLP |
|---|---|---|---|---|
| Covè, Benin (CREC/LSHTM) | 5.5 (1) | 3.3 (3) | 1.1 (5) | QMS built 2015-2018; certified Jan 2019 |
| Muheza area, Tanzania (NIMR Amani: Zeneti, Muheza, Welamasonga) | 11.3 (6) | 10.0 (2) | 2.9 (8) | in IVCC project from 2016; planned 2020; not on the 2023 certified list |
| Tiassalé, Côte d'Ivoire (CSRS) | 15.4 (1) | - | 0.1 (2) | in IVCC project; certified by 2023 |
| M'bé, Côte d'Ivoire (IPR) | - | 5.8 (2) | 4.2 (1) | in IVCC project; certified by 2023 |
| Vallée du Kou, Burkina Faso (IRSS) | 6.4 (3) | 13.0 (3) | - | planned Q3 2020; not on the 2023 certified list |
| Tengrela/Tiefora, Burkina Faso (CNRFP/LSTM) | - | 7.2 (2) | 7.0 (3) | not in the IVCC GLP list |

Untreated 24 h mortality was no lower in trials that also held to 72 h: before 2017, 9.5% (30 arms, 24 h only) vs 7.7%
(6 arms, 72 h held); 2017 on, 2.5% (9 arms) vs 3.1% (13 arms). So the drop goes with era and site, not with the
72 h holding of chlorfenapyr trials.

What this implies: a background (untreated) mortality that was about 7-10% before 2017 and about 2-3% after explains
the untreated part of the offset directly. If background acts as an independent hazard, it moves a treated arm with
insecticide mortality p by about (1 - p) × 5-7 percentage points (pp): 5-7 pp at low p, 1-2 pp at p = 0.7. A larger
treated-arm offset needs a treated-specific mechanism as well (H6, H7, H12). Caveat: in the old per-trial residuals
(`share_resid/resid_m0.csv`, dual-AI arms, an earlier model) Tiassalé 2020-21 trials are high (z 3.4-4.6) despite
0-0.4% control mortality, and Tengrela/Tiefora 2019 low (z -2.0, -3.4) despite 7-9%, so the handling story does not
explain every trial.

Nash 2021 reported no trend in untreated mortality; its database holds few trials from 2017 on.

## 1. Hypotheses

Columns: Mechanism; Timing = when the change happened (evidence in section 2); Direction and size = effect on measured
24 h hut mortality, early minus late, in percentage points; Untreated? = whether untreated arms move too; Test =
variables to code per trial; Evidence = strength that the change happened and that it moves mortality in this
direction (strong / moderate / weak).

| # | Mechanism | Timing | Direction and size (treated; untreated) | Untreated? | Test (variables per trial) | Evidence |
|---|---|---|---|---|---|---|
| H1 | Holding and handling quality. Quality-management systems (SOPs, trained staff, controlled insectary holding at 25-27 C with humidity, data loggers, cool-box transport with damp towels, at most 20 mosquitoes per cup, short aspiration times) cut deaths from heat, desiccation and handling. | WHO 2013: 25 ± 2 C, 75% RH holding. KCMUCo QMS 2013-2017, certified Apr 2017. CREC QMS 2015-2018, certified Jan 2019. IVCC 7-site GLP project from 2016; IHI, CSRS, IPR certified by 2023. I2I hut SOP Oct 2020. PQ 2023: logged 27 ± 2 C. | Early higher. Untreated: +5 to +8 pp (our data). Treated: about (1 - p) × that if additive; more if heat/handling stress and sublethal insecticide act together (Glunt 2014, 2018: temperature changes pyrethroid toxicity). | Yes, the main effect | Untreated 24 h mortality as a per-trial background covariate (or a per-trial background term); site in GLP/QMS network at trial date; holding place (field room vs insectary) and stated holding temperature/RH; data logger stated. | Strong that control mortality fell and that handling/holding drive it (PQ 2023 says so); moderate that it explains the treated offset |
| H2 | Contamination of controls and huts. Shared aspirators, cups, hands and net-cutting tools carry pyrethroid to control mosquitoes; huts used for IRS or rotated nets leave residues on walls/floors. Later SOPs: separate labelled aspirators per arm, control nets cut first, nylon floor sheets, weekly cleaning, wall contact bioassays, re-plastering and a month's curing before trials. | WHO 2005: weekly hut cleaning. WHO 2006: refurbish huts after IRS. WHO 2013: wall contact bioassays; re-plaster after IRS. I2I SOP 2020 and PQ 2023: separate aspirators per arm, cleaned in 10% bleach. Covè papers state re-plastering from 2020. | Early higher in all arms; in untreated, more where the site also ran IRS or carbamate/OP trials. Size unknown; a few pp plausible. | Yes | Site ran IRS in the same huts within 12 months before the trial (from site publication lists); contamination checks or re-plastering stated; separate equipment per arm stated. | Moderate (guidance names the risk); no measured effect found |
| H3 | Validity rules select low-control trials and nights. Days or trials with control mortality > 10% (24 h) or > 20% (extended holding) are discarded or repeated; earlier trials with high control mortality were published. | WHO 2013 (cone/tunnel), Massue 2016 ("repetition of experiments should control mortality exceed 10%"), Kweka 2017 (discarded results with control > 20%), WHO 2019/2024 (< 20%), PQ 2023 (invalidates > 10% at 24 h). CREC annual quality indicator: control-hut mortality <= 20%. | Early higher in untreated (truncation); treated also if bad nights are dropped from all arms. | Yes | Flag trials with control mortality > 10% and refit without them; flag "nights discarded" if stated. If the early offset survives among early trials with control < 5%, H3 and H1 are not enough. | Moderate |
| H4 | Trap confinement deaths. Mosquitoes held overnight in exit/veranda traps die of starvation, desiccation, heat or predators (spiders, lizards, ants) and are scored dead at collection; pyrethroid-irritated mosquitoes exit more, so treated arms gain more. Later SOPs put 10% glucose in the traps and clear predators daily. | Okumu 2012 (1960s reports of excess trap deaths). Oxborough 2014 (Moshi) "10% glucose pads ... to prevent death by starvation"; Martin 2022/2024 (Tanzania); I2I SOP 2020; PQ 2023 (clean out spiders and lizards each night). Not in WHO 2005-2013. | Early higher; mainly the immediate (dead at collection) part in veranda/exit compartments. | Yes, smaller than treated | Sugar in traps stated; immediate mortality by compartment (room vs veranda) where printed; immediate share of 24 h deaths by era. | Weak-moderate |
| H5 | Resistance intensity and metabolic resistance not seen by the discriminating dose. Tube mortality saturates near 0-10% while resistance strength keeps rising (VK: 54-fold to > 1000-fold, 2011-2013, with DD mortality flat at 1-6%). Hut kill falls at the same k. | Toé 2014; Bagi 2015; WHO intensity (5x, 10x) tests in 2016 Test procedures; Hancock 2020 trends. | Later lower, treated only; biggest at low k (pyrethroid-only and the pyrethroid part of PBO/dual nets). Several pp to tens of pp at low k. | No | Intensity (5x/10x) or LT50/LD50 where reported (mostly 2016 on); PBO-synergist bioassay; kdr and CYP6P3/CYP6M2/CYP6P9a/b frequencies; an interaction of k with year. | Strong for the mechanism; does not explain untreated arms |
| H6 | Net bioefficacy changes. PermaNet 2.0 made from 2013 had much lower cone mortality than nets made before 2013 (PNG); more generic products tested later. Affects pyrethroid-only arms and the reference (comparator) arms of later trials. | Vinit 2020: change occurred in 2013 ("This indicates that the change occurred in 2013"). Sherrard-Smith 2022 cites it as a possible cause of falling hut efficacy. | Later lower, treated only, product-specific. In PNG cone tests, nets meeting WHO criteria fell from 100% to 17%. | No | Product brand and manufacture year/batch; pre-trial cone or tunnel mortality against a susceptible strain; chemical content vs target. | Moderate (one brand, one country; timing exact) |
| H7 | Mosquito age structure. ITN scale-up (mostly 2008-2014) shortens survival, so wild populations get younger. Older females die more in holding and are more susceptible to pyrethroids (17-19 day females near fully susceptible where 3-5 day F1 were strongly resistant). | Jones 2012 (age effect). ITN coverage rises at hut sites over the 2000s-2010s (MAP). | Early higher in both arms. Size unknown. | Yes | MAP ITN use at site and year; parity where reported. | Weak-moderate (mechanism shown; age shift at hut sites not shown) |
| H8 | Bioassay-hut mismatch. Early trials often lack a concurrent bioassay of the hut population; if the bioassay used was taken after the trial, during years of fast-falling mortality, k is too low and predicted hut mortality too low. Also tube vs bottle, F0 vs F1 vs colony, permethrin vs the net's pyrethroid. | Resistance rose fastest about 2008-2015. PQ 2023 makes it a validity factor: "mosquito phenotypic resistance should be characterized before or dur[ing]" the trial. | Early higher, treated only, if bioassays post-date trials (wrong sign if they pre-date). | No | Bioassay year minus trial year; concurrent flag; bioassay insecticide equals net's pyrethroid; F0/F1/colony. | Weak (codeable now; our site-trajectory model already absorbs part) |
| H9 | Species shift. An. gambiae s.s. replaced by An. arabiensis and An. funestus in parts of East Africa (NE Tanzania by 2012), coluzzii-dominated West African sites. Species differ in exiting, resting, handling survival and resistance mechanisms. | Derua 2012 (NE Tanzania). Later East African trials: Lupiro, Misungwi, Welamasonga, Mayuge (funestus-rich). | Either sign; treated mostly. | Possibly | Species composition per trial (PCR share); a species term. | Weak |
| H10 | Site turnover and new huts. Early trials at Malanville, Akron, Yaokoffikro, Pitoa, Zeneti; later at Covè (74 huts), M'bé, Tiassalé, Za-Kpota, Lupiro, Misungwi. New or rebuilt huts, larger hut parks with dedicated ITN huts. | Site histories; Covè 74 huts by 2023 (Ngufor 2023). | Either sign; a site-level shift. | Yes | Site; hut age or rebuild year; huts dedicated to ITNs. | Weak (descriptive; confounded with era) |
| H11 | Data source. Early arms come from the Nash 2021 database (WHOPES reports, authors' raw data), later from papers. | Our extraction. | Small. Our check found 63 of 74 untreated arms agree with the papers (4 disagree, 7 not checkable). Compiled values above the paper in Camara 2018 (untreated 24 h 74 vs 43 of 611, figure read) and N'Guessan 2016 (Nash 24 h 125 vs 100 dead at collection). | Yes, but small | Source flag (compilation vs paper); re-extract treated arms of 5-10 early Nash trials from their papers. | Weak |
| H12 | Hut design and exit (eave baffles, Ifakara huts, closed vs open exits). | See REPORT.md. | Either sign; large. | Yes | Hut design class. | See REPORT.md |
| H13 | 72 h holding forced better holding in chlorfenapyr trials (control <= 20% at 72 h). | WHO 2019; PQ 2023. | Would lower 24 h control mortality in 72 h trials. | Yes | 72 h held flag. | Against: our data show no difference within era (section 0) |

## 2. Key evidence (quotes)

Quality management and handling (H1)
- WHO PQ 2023, IG Module 5, experimental hut tests (s.7.3, holding): "High control mortality is generally linked to
  poor mosquito handling or suboptimal holding conditions (too hot, not sufficiently humid or poor cleanliness) and will
  invalidate the test." Transit: "placed into a cooler box lined with damp towels and with a data logger".
  https://extranet.who.int/prequal/key-resources/documents/ig-experimental-hut-method (copy: lit/who_pq_hut/)
- WHO 2013 (WHO/HTM/NTD/WHOPES/2013.1, s.1): "Standardized procedures and good quality assurance systems are
  essential for generating high-quality, reproducible data." Holding: "held at 25 ± 2 °C and 75 ± 10% relative
  humidity for 24 h".
- Small G (IVCC) 2019, "Good Laboratory Practice for vector control product testing in Africa", IVCC Stakeholder
  Forum, slides 4, 6, 8, 10: "until recently, lack of quality management systems at these trials sites made it
  impossible to determine whether studies had been conducted correctly"; "IVCC initiated a project in 2016 to support
  a network of 7 African trials sites towards Good Laboratory Practice (GLP) certification". KCMUCo before/after
  list: "Temperature monitoring devices not externally or internally verified" -> "monitored in real-time by data
  loggers"; "Decontamination procedures not in place" -> "Staff trained in decontamination". Status table:
  KCMUCo-PAMVERC "GLP Certified, April 2017"; CREC-LSHTM "GLP Certified January 2019"; IHI planned Q4 2019; NIMR
  Muheza, CSRS, IPR planned Q2 2020; IRSS/Centre Muraz planned Q3 2020.
  https://www.ivcc.com/wp-content/uploads/2019/11/IVCC-Stakeholder-Forum-2019-Graham-Small-IVCC.pdf
- Begg S et al. 2020, "Developing laboratory capacity for Good Laboratory Practice certification: lessons from a
  Tanzanian insecticide testing facility", Gates Open Res: "In April 2017 it became the first facility in sub-Saharan
  Africa to be GLP certified"; project ran 2013-2017. https://pmc.ncbi.nlm.nih.gov/articles/PMC7399503
- Ngufor C 2023, IVCC Stakeholder Forum slides: CREC/LSHTM "Established OECD GLP System (2015-2018)", "Inspection by
  Accreditation Body (SANAS) (December 2018)", "OECD GLP Certification (January 2019)"; quality indicator "Overall
  level of mortality in control huts for all hut trials performed during the year 20% max"; "74 experimental huts in
  Cove". https://www.ivcc.com/wp-content/uploads/2024/03/Session-6_Ngufor_IVCC-stakeholder-Forum_October-2023.pdf
- IVCC press release 17 Jan 2019 (CREC): "As a team, we have worked hard over the past 2 years".
  https://www.ivcc.com/wp-content/uploads/2019/03/GLPcertificationCRECFINAL170119.pdf
- IVCC GLP project page: PAMVERC-KCMUCo, IHI, CSRS, CREC/LSHTM and IPR VCPEC certified "as of 2023"; the remaining
  supported facilities "expected to become GLP certified by the end of 2023".
  https://www.ivcc.com/project/good-laboratory-practice/
- WHO 2024 comparative-efficacy protocol (update of the 2019 non-inferiority protocol): "Quality-assured (Good
  Laboratory Practice-compliant) test facilities are required for vector control product evaluation." (lit/who2018_noninf/)
- I2I SOP "Experimental Hut Preparation and Running" (I2I-SOP-009, first published 30 Oct 2020, v2 Jul 2022; with
  CREC, IHI, KCMUCo): live mosquitoes "held at 25°C ± 2 °C and 75% ± 10% relative humidity"; "Use one cup for every 20
  mosquitoes"; floor aspiration "Do not exceed 3 minutes for each cup used as the aspirator may kill mosquitoes if
  used for too long".
  https://innovationtoimpact.org/wp-content/uploads/2022/07/Experimental-Hut-Preparation-and-Running_SOP.pdf
- Syme T et al. 2025 (Covè): "Control mortality was consistently low (< 5%) in experimental hut trials".
  https://pmc.ncbi.nlm.nih.gov/articles/PMC12010526

Contamination (H2)
- WHO 2006 (WHO/CDS/NTD/WHOPES/GCDPP/2006.3, s.3.1): "Experimental huts should be completely refurbished before each
  new trial and carefully cleaned, sprayed surfaces replaced and absence of contamination demonstrated by appropriate
  bioassay tests."
- WHO 2013 (s.3.1): "Contact bioassays should be conducted on the walls to rule out contamination that could affect the
  outcome of the study. If the huts were used recently to evaluate a residual insecticide, replastering of the walls is
  recommended." s.3.4: "At the end of each weekly rotation of nets, all the huts should be thoroughly cleaned and
  ventilated to avoid contamination among the treatment arms."
- WHO PQ 2023 (s.7): "Separate aspirators must be prepared and labelled for the negative control, positive control,
  and each treatment. Each individual must have a separate aspirator to avoid contamination of samples".
- I2I SOP 2020/2022: "For each net with different AI(s), use different or cleaned equipment ... Cut control nets first,
  then single AI nets, then mixture AI nets"; a nylon floor sheet "to ensure no contamination of chemicals from the net
  is transferred to the floor".
- Ngufor C et al. 2020 (Covè IRS): "To prevent contamination from previous trials, hut walls were re-plastered and the
  concrete allowed to cure for a month before the trial." https://pmc.ncbi.nlm.nih.gov/articles/PMC7359555 (same
  wording in N'dombidjé 2026, Agbevo 2026; none found in the 2004-2016 papers searched).

Validity rules (H3)
- WHO PQ 2023: "negative control mortality must not exceed 10% after 24 hours holding or 20% at extended holding
  times"; "If mortality at 24 hours exceeds 10% the test should be discarded and repeated."
- Massue DJ et al. 2016, Malar J 15:165: "repetition of experiments should control mortality exceed 10 %".
  https://pmc.ncbi.nlm.nih.gov/articles/PMC4793500
- Kweka EJ et al. 2017 (Tanzania): "all results in control with mortality rates above 20% were discarded."
  https://pmc.ncbi.nlm.nih.gov/articles/PMC5242039
- Our early data include published trials with high control mortality: Asale 2014 (GG Dam, 2011) 57.5%; Tiassalé 2012
  15.4%; Zeneti 2008 14.9%.

Trap confinement (H4)
- Oxborough RM et al. 2014 (Moshi, KCMUCo), Parasit Vectors: "10% glucose pads were placed in the window traps and
  verandahs to prevent death by starvation." https://pmc.ncbi.nlm.nih.gov/articles/PMC3914366
- Martin JL et al. 2022 (Tanzania trial protocol): "Sugar solution is provided at night in the window traps to reduce
  mosquito mortality." https://pmc.ncbi.nlm.nih.gov/articles/PMC8934498
- I2I SOP 2020/2022: glucose in "the sugar bowls in the verandah and exit traps to ensure that mosquitoes can sugar
  feed and do not die from desiccation"; remove "spiders, spider webs and lizards".
- WHO PQ 2023: "Experimental huts and exit traps should be cleaned to remove predators such as spiders and lizards."

Resistance intensity (H5)
- Toé KH et al. 2014, Emerg Infect Dis, "Increased pyrethroid resistance in malaria vectors and decreased bed
  net effectiveness, Burkina Faso": discriminating-dose mortality to deltamethrin and permethrin "range 1%-6%" with "no
  significant differences ... between results of the 3 successive years", while resistance ratios rose to "54-fold,
  141-fold, and 730-fold in the 3 successive sampling periods" and "> 1,000 fold in 2013".
  https://pmc.ncbi.nlm.nih.gov/articles/PMC4193182
- Bagi J et al. 2015, Malar J, "When a discriminating dose assay is not enough": "Three years of monitoring ...
  using discriminating dose assays showed no significant difference in percentage mortality between the years but when
  a more quantitative measure was used ... resistance was found to have increased ten-fold in a single year."
  https://pmc.ncbi.nlm.nih.gov/articles/PMC4455279
- WHO 2016, Test procedures for insecticide resistance monitoring in malaria vector mosquitoes, 2nd ed.: adds
  intensity bioassays at 5x and 10x the discriminating concentration. https://www.who.int/publications/i/item/9789241511575

Net bioefficacy (H6)
- Vinit R et al. 2020, Nat Commun, "Decreased bioefficacy of long-lasting insecticidal nets and the resurgence
  of malaria in Papua New Guinea": "of n = 167 tested LLINs manufactured after 2013, only 17% are fulfilling the
  required ... bioefficacy standards ... In contrast, all (100%, n = 25) LLINs with manufacturing dates prior to 2013";
  "This indicates that the change occurred in 2013"; PermaNet 2.0 "had the largest market share in the LLIN industry in
  2014". https://pmc.ncbi.nlm.nih.gov/articles/PMC7371689
- Sherrard-Smith E et al. 2022, Nat Commun, "Inferring the epidemiological benefit of indoor vector control interventions against malaria from mosquito data": "the entomological efficacy of pyrethroid-nets has diminished over
  time, probably due to the rise of pyrethroid-resistant mosquitoes, though there may be some manufacturing changes";
  "If EHT data is to be increasingly used to support policy, then there is a further need to ensure reproducibility of
  results." https://pmc.ncbi.nlm.nih.gov/articles/PMC9256631

Age (H7) and species (H9)
- Jones CM et al. 2012, Malar J 11:24, "Aging partially restores the efficacy of malaria vector control in
  insecticide-resistant populations of Anopheles gambiae s.l. from Burkina Faso": deltamethrin mortality rose "from
  levels indicative of strong resistance in three to five day old F1 mosquitoes, to near full susceptibility in the
  17-19 day old cohort". https://pmc.ncbi.nlm.nih.gov/articles/PMC3312828
- Derua YA et al. 2012, Malar J 11:188 (NE Tanzania, abstract): An. gambiae s.s. went from the most abundant to the
  rarest member of the complex and An. arabiensis from the rarest to the most common.
  https://pmc.ncbi.nlm.nih.gov/articles/PMC3469399

Reporting of practices in papers (all hypotheses)
- A crude text search of the 147 open-access hut papers (Europe PMC sample, 2004-2026; `lit2/practices_by_paper.tsv`)
  finds GLP mentioned in 0% of papers to 2016, 4% in 2017-2020 and 19% in 2021-2026; intensity bioassays 0% to 2013,
  11-12% 2014-2020, 27% 2021-2026. Holding temperature, hut cleaning, ant moats and scavenging are mentioned at similar
  rates in all periods, and sugar in traps, wall contamination checks and control-mortality limits in under 10% of
  papers in any period. Methods are often cited by reference, so this measures reporting, not practice; per-trial
  coding needs the trial's own protocol or the site's SOP history.

## 3. GLP timeline of hut sites in our data

| Site in our data | Facility | GLP status |
|---|---|---|
| Lower Moshi, Mabogini, Harusini | KCMUCo-PAMVERC | QMS project 2013-2017; certified Apr 2017 (SANAS G0023) |
| Covè, Za-Kpota | CREC/LSHTM | GLP system 2015-2018; certified Jan 2019 |
| Lupiro, Bagamoyo | IHI | planned Q4 2019; certified by 2023 (SANAS GLP0003 per Odufuwa 2024) |
| Zeneti, Muheza, Welamasonga | NIMR Amani | planned Q2 2020; not on the 2023 certified list |
| Tiassalé | CSRS | planned Q2 2020; certified by 2023 |
| M'bé | IPR Bouaké | planned Q2 2020; certified by 2023 |
| Vallée du Kou | IRSS/Centre Muraz | planned Q3 2020; not on the 2023 certified list |
| Tengrela, Tiefora, Malanville, Pitoa, Mibellon, Elende, GG Dam, Misungwi, Mayuge, Kolokope, New Bussa, Magugu | other | not in the IVCC list (not checked further) |

Certification itself (2017-2020) comes after the 2014/15 break in the treated residuals. The SOP and quality work
before it (KCMUCo 2013 on, CREC 2015 on, the IVCC network 2016 on) and the WHO 2013 guideline fit the break better.

## 4. Ranked summary

1. H1 + H3, holding/handling quality and the control-mortality rules. Untreated 24 h mortality fell from about 8-10%
   to about 2-3%, from 2017, within sites in the IVCC/LSHTM quality network (Covè 5.5 -> 1.1%, Muheza area 11.3 ->
   2.9%, Tiassalé 15.4 -> 0.1%) but not at Tengrela/Tiefora (7.2 -> 7.0%). WHO PQ says high control mortality comes
   from handling and holding. This is the only hypothesis with direct evidence for the untreated part of the offset.
   It gives about 5 pp on low-mortality treated arms, less on high ones. Test: a per-trial background term (or
   untreated mortality as a covariate) plus a refit dropping trials with control mortality > 10%. If the treated offset
   remains, add H5/H6.
2. H5, resistance intensity beyond the discriminating dose. Strong mechanism and timing (VK: more than tenfold rise in
   resistance strength 2011-2013 with flat DD mortality). Treated arms only, biggest at low k. Test: k by year
   interaction; intensity or synergist data where available.
3. H6, net bioefficacy (PermaNet 2.0 manufacture from 2013; generics). Timing exact; treated (pyrethroid-only and
   reference) arms only. Test: brand and manufacture year; pre-trial cone mortality against a susceptible strain.
4. H2, contamination via shared equipment and IRS-used huts. Named risk in WHO 2006-2023 and SOPs; separate equipment
   per arm only from 2020-2023. Shared by all arms. No effect size found.
5. H4, overnight trap deaths without sugar. Shared, larger in treated arms; sugar in traps appears in 2014 (Moshi) and
   later SOPs. Test: compartment-level immediate mortality.
6. H7, younger populations after ITN scale-up. Both arms; test with MAP ITN use at site and year.
7. H8, bioassay-trial mismatch (timing, test type, insecticide). Codeable now; sign depends on whether early bioassays
   post-date trials.
8. H9 species, H10 site turnover, H11 data source: weak or confounded. Our checks found compiled untreated counts
   mostly agree with the papers.
9. H13, 72 h holding: our data argue against it (no 24 h control difference within era).

## 5. Files (this folder)

- `lit2/ivcc/`: IVCC GLP slides (Small 2019, Ngufor 2023), CREC press release (PDF + text).
- `lit2/i2i/`: I2I experimental hut SOP (2022, v2).
- `lit2/papers/`: Toé 2014, Bagi 2015, Vinit 2020 full text.
- `lit2/corpus/`: full text of the 147 hut papers in `sample/hits.tsv`; `lit2/practices_by_paper.tsv`: per-paper flags
  with the matched text.
- `scripts2/fetch_ncbi.py`, `scripts2/code_practices.py`.
