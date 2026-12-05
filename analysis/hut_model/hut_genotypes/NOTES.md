# Hut trials with mosquitoes genotyped by outcome

Search run 2 Dec 2026, 08:55-10:00 AWST. Written by Claude (agent) for Nick Golding.

Question: which experimental hut trials (EHTs) of nets (and IRS or wall linings, flagged) genotyped the hut-collected Anopheles at resistance markers by outcome (dead/alive, fed/unfed, room/veranda, or arm), and which also ran bioassays and genotyped the bioassay survivors or dead.

## Files

- `hut_genotypes.csv`: 326 rows, one per study x arm x hut collection group x marker. 22 studies.
- `work/build_csv.py`: builds the CSV. All values are typed in by hand from the sources named in `value_source`.
- `work/search/`: Europe PMC queries (`query_log.tsv`, `queries/*.json`), 767 merged hits (`merged_hits.tsv`), the automated full-text screen (`screen_fulltext.tsv`), hand verdicts (`screened_decisions.tsv`), and full texts that are not stored elsewhere (`fulltext/`). About 99 MB, mostly PMC XML.
- `work/supp/`: unpacked supplements (Menze 2022, Mugenzi 2019 Source Data, Menze 2020) and `work/notes_draft_*.md`.

## CSV columns

| column | meaning (units) |
|---|---|
| study_id | short key (first author, year) |
| citation, doi, pmcid | reference; pmcid empty if not in PMC |
| country, site | as printed |
| latitude, longitude | decimal degrees, converted from the printed degrees/minutes (the printed form is in brackets); empty if not printed |
| trial_years | when the hut collections were made, as printed; empty or "not printed" if absent |
| species | as printed. M form = An. coluzzii, S form = An. gambiae s.s. |
| mosquito_source | "wild free-flying", or RELEASE-RECAPTURE of a lab strain or hybrid (flagged) |
| arm | product or treatment, with dose where printed. [trial 1]/[trial 2] marks sequential trials in one paper |
| arm_type | pyrethroid-only net, PBO net, dual-AI net, untreated, non-pyrethroid net, IRS, wall lining (IRS and wall lining flagged) |
| all_genotyped_arms | every arm the study genotyped |
| collection_group | outcome group for this row (alive, dead, blood-fed, unfed, veranda, room, ...) |
| marker | locus and assay |
| n_group | number in the group (unit given in n_unit) |
| n_unit | mosquitoes, or alleles (Ngufor 2011) |
| SS, RS, RR | genotype counts (mosquitoes). SS = homozygous susceptible, RR = homozygous resistant (for ace-1, R = G119S; for 6.5kb SV, R = SV present) |
| pct_SS, pct_RS, pct_RR | genotype percentages as printed (Corbel 2004 only) |
| R_allele_freq | resistant-allele frequency as printed (0-1; Corbel 2004 % divided by 100) |
| printed_values | the numbers exactly as printed in the source, for checking |
| value_source | table, figure or text location |
| exact_or_figure | "exact (table)", "exact (counts in text)", "exact (source-data counts)", "figure only (not digitised)", or not accessible |
| data_v5_trial | trial name in joint_v4/data_v5/trials.csv, or "no" |
| bioassays_same_study | bioassays in the same paper: insecticide, dose, n tested, mortality |
| bioassay_genotyped | whether bioassay survivors/dead were genotyped, with counts where printed |
| sequencing_data | WGS/amplicon accessions |
| notes | derivations, discrepancies, caveats |

Where a paper prints genotypes as "% alive (live/total)" (Ngufor 2014 x2) or "dead/total" (Chandre 2010), the other outcome's count is total minus the printed count; `printed_values` keeps the original. Figure-only data were not digitised.

## Search strategy

1. **Local texts first.** I scored 482 local .txt files (over 5 kB) under `~/ir_cube_checks/2026-11-30_epi_impact/`. These cover `va/`, `va/newer_pyr/`, `irc_check/.../papers_text/`, `pbo/`, `citn/`, `durability/`, `joint_v2/` and `churcher_check/`. The score counted marker words (kdr, L1014/L995, CYP6P9, ace-1, GSTe2, CYP9K1, allele, genotyp*) within 150 characters of an outcome word (alive, dead, surviv*, fed, unfed, veranda, exit) and within 600 characters of "hut". I read the matching passages of all 70 files that scored.
2. **Europe PMC REST.** 18 queries were run on 2 Dec 2026, 08:59-09:23 AWST, giving 14-353 hits each (exact strings and counts in `work/search/query_log.tsv`). They covered:
   - "experimental hut" with kdr, genotyp*, ace-1, CYP6P9*, GSTe2, CYP9K1, structural variants, WGS/amplicon/MalariaGEN, TaqMan/RFLP;
   - dead/alive/surviv* and fed terms;
   - release-recapture;
   - paint, wall lining and IRS;
   - preprints (SRC:PPR);
   - RAFT consortium and Wondji-group authors 2022-26;
   - Cameroon and Côte d'Ivoire dual-AI trials 2023-26;
   - household dead/alive collections.

   This gave 767 unique hits. 706 PMC full texts were downloaded and screened automatically, about 45 were read by hand, and 9 more were read via PDF, preprint XML or web page. Non-PMC papers were checked on publisher pages via doi.org, LJMU repository copies and Research Square/medRxiv. A sub-agent did step 2 to my brief; I checked its data-bearing passages myself.
3. No Vector Atlas, IR Mapper or MTM API calls. No unpublished manuscripts.

Not accessed (paywall, or the IRD Horizon repository was offline):
- Diabaté 2006 (TMIH; probably qualifies, see below)
- Asidi 2004 (Med Vet Ent)
- Chandre 2000 (Med Vet Ent)
- N'Guessan 2001 (Med Vet Ent)
- Mosqueira 2015 (Acta Trop)

## Inclusion decisions

**Included** (22 studies in the CSV): hut-collected mosquitoes genotyped and reported by outcome, or by arm with outcome.
- Release-recapture of lab strains or hybrids is included but flagged in `mosquito_source`: Mugenzi 2019, Weedall 2019, Mugenzi 2020, Menze 2022, Tchouakui 2024, Oruni 2026 (genotyped trial), Fotso 2026, and the An. gambiae part of Thiomela 2024.
- IRS-only and wall-lining arms are flagged in `arm_type`. Thiomela 2024 is an IRS-only trial.

**Excluded, with the reason:**
- Genotyped hut mosquitoes but reported pooled, not by outcome:
  - **Tungu 2021/2026, Muheza** (Nash trials 26/35). The 2021 Methods say dead and surviving were kept for kdr. The 2026 paper (PMC13041117) reports all 833 An. gambiae s.s. pooled: 252 SS, 387 RS, 194 RR for L1014S. The marker is not fixed, so by-outcome data probably exist with the authors.
  - **Sanou 2026 preprint, Tengrela/Tiefora** (dual_w30/w31). L995F frequency 0.49-0.80 by species and site only.
  - **Toe 2018** (by site).
  - **Okumu 2012** (all An. arabiensis kdr-negative).
  - **Ngufor 2014 Tanzania wall hangings** (47 pooled).
  - **Bayili 2022 VECTRON IRS.** The Zenodo raw file has no outcome column.
  - **Oxborough 2013.** Only 80 survivors were typed, all wild type.
- Population or bioassay genotyping only: Corbel 2010, N'Guessan 2007, Koudou 2011, Ketoh 2018, Agossa 2014/2015, Pennetier 2009, Darriet 2000, Djènontin 2009, Mosqueira 2010.
- Strain-level comparison, no individual genotypes: Chandre 2000 (abstract only).
- Corbel 2003 used a biochemical AChE assay on survivors only, not genotyping.
- Cone or bioassay genotyping only, no hut: Riveron 2019, Tchouakui 2021, Mugenzi 2024 (4.3kb SV), Tchouakui 2022 (6.5kb fitness), Tatchou-Nebangwa 2024, Tekoh 2025, Kengne-Ouafo (CYP6P3 preprint).
- Not huts:
  - Village houses: Mosqueira 2015, Dabiré 2006.
  - Household collections: Asidi 2012, Ochomo 2013 (all kdr homozygous, no dead/alive split).
  - By arm only: Poda 2018 (OP paint houses), Yovogan 2025 (CRT), Namuli-Kayondo 2026 (LLINEUP WGS by arm and time).

No study was found that sequenced (WGS or amplicon) hut survivors versus dead. The accessions in Weedall 2019 and Mugenzi 2020 are for other samples.

## Leads checked

- **Ngufor 2014, Malar J 13:396 (Tiassalé).**
  - The Vector Atlas groups are hut mosquitoes, not bioassay mosquitoes. They are Table 4: kdr allele frequency in live and dead collections for all 11 arms across two trials.
    - Trial 1: deltamethrin wall lining, and pirimiphos-methyl wall lining and net wall hanging, each on walls only or on walls and ceiling.
    - Trial 2: untreated net, PermaNet 2.0, the two pirimiphos-methyl treatments, and each of them combined with PermaNet 2.0.
  - The mean kdr frequency is 0.855 in both live and dead, matching the ~0.86.
  - Table 5 has the genotype counts.
  - The WHO deltamethrin test (99 tested, 43% mortality) was not genotyped.
  - Trial 2's PermaNet 2.0 and untreated arms are Nash trial 14.
- **Mosqueira 2015.** Village houses with paint, not huts. kdr and ace-1 frequencies over time; whether dead and alive were split is unknown (paywalled).
- **Asidi 2005.** Yes for ace-1: counts by live/dead for 4 arms. kdr was not split (it was over 90% in controls).
- **Ngufor 2011.** Yes: kdr allele counts by live/dead for 4 arms (chlorfenapyr IRS, IRS + LLIN, LLIN, untreated).
- **Pennetier 2008.** Yes: kdr and ace-1 allele frequency with n, surviving vs dead, for 3 net arms (S form only).
- **Martin 2026 (RAFT, Tanzania).** Genotyped by treatment x survival, but the data are in "Additional file 1", which medRxiv does not host ("available upon request"). The markers are fixed or absent in the text summary. The RAFT Cameroon and Côte d'Ivoire hut papers were not found.

## Ranked: most useful for linking genotype to hut mortality

"Most useful" here means: genotype counts by dead/alive in a pyrethroid-only or dual-AI arm, wild mosquitoes, a marker that is not fixed, and bioassays in the same study.

1. **Djoko Tagne 2025** (Genetics; Elende, Cameroon; wild An. funestus; 2022).
   - Hut counts: CYP9K1 G454A counts in the text for Royal Sentry (pyrethroid-only; alive RR/RS/SS 7/23/20, dead 2/23/24) and PermaNet 3.0 (alive 5/55/13, dead 5/25/20).
   - The R allele is about 0.3-0.5, so all three genotypes are common.
   - WHO tubes in the same paper (alpha-cypermethrin, deltamethrin, permethrin) give mortality, and survivors and dead were genotyped with counts. Cone survivors and dead were genotyped too.
   - The site and two arms match dual_w32 (Tchouakui 2023), but the paper does not say these are the same collections.
2. **Ngufor 2014, Tiassalé** (Nash trial 14).
   - kdr counts for PermaNet 2.0 (alive 0/10/31, dead 2/13/47, as SS/RS/RR).
   - ace-1 counts for the pirimiphos-methyl arms, where ace-1 is about 0.45 and so not fixed.
   - kdr is about 0.85, with few SS.
   - WHO deltamethrin and pirimiphos-methyl tests are in the paper but were not genotyped.
3. **Kolaczinski 2000** (Yaokoffikro, Côte d'Ivoire).
   - kdr counts live/dead for alpha-cypermethrin (n 350) and etofenprox (n 136) dipped, holed nets. These include 49 heterozygotes and 17 SS in the alpha-cypermethrin arm.
   - It is the only accessed study where kdr was significantly higher in survivors (P = 0.008 etofenprox, 0.0009 alpha-cypermethrin).
   - No wild bioassay, and no trial year printed.
4. **Chandre 2010** (Vallée du Kou, 2005).
   - kdr dead/total by genotype for Olyset and permethrin wall-lining arms, split by M and S form.
   - The kdr contrast is mostly between forms (M form 0.07, S form 0.92), not within one.
   - Small n (202 typed). No wild bioassay.
5. **Ngufor 2014, VK5** (Nash trial 17).
   - kdr counts for PermaNet 2.0, but only n 36, and kdr is 0.85-0.95.
   - WHO deltamethrin test: 100 tested, 2% mortality.
6. **Corbel 2004** (Cotonou).
   - kdr genotype percentages with N for dead, alive, fed, unfed and veranda, at 5 permethrin doses. kdr is about 0.7 and SS is 0-17%.
   - Counts can only be approximated as % x N.
   - Lab tunnel tests with known-genotype strains in the same paper link genotype to mortality directly, but only for lab strains.
7. **Mugenzi 2019.** Exact CYP6P9b and CYP6P9a/b counts from the Nature Communications Source Data file: PermaNet 2.0 dead/alive, and fed/unfed for all arms. But these are released lab hybrids.

**Weaker:**
- **Allele frequency only:** Djènontin 2010 (PermaNet 2.0 and bendiocarb arms; kdr about 0.9, ace-1 about 0.1), Pennetier 2008, Ngufor 2011.
- **Figure only:**
  - Menze 2020 (wild An. funestus, Mibellon, GSTe2; in data_v5 as pbo_menze2020_mibellon_2016).
  - Tchouakui 2023 (wild An. funestus, Elende, GSTe2; Interceptor G2 and Royal Guard arms, the only wild-mosquito dual-AI arms with visible by-outcome genotypes; dual_w32).
  - Weedall 2019, Mugenzi 2020, Menze 2022, Tchouakui 2024, Oruni 2026, Fotso 2026 (all released hybrids).
  - Thiomela 2024 (IRS).

No dual-AI arm has printed genotype counts. Dual-AI by-outcome data exist only as figures (Tchouakui 2023, 2024; Oruni 2026; Fotso 2026) or in an unreleased supplement (Martin 2026).

## Caveats

- **Djènontin 2010.** Values come from the PMC web rendering of a scanned PDF (download was blocked), so check them against the PDF. The "(a/b)" in its table is not defined.
- **Ngufor 2014, Tiassalé.** The Table 4 n and the Table 5 totals differ by one for some arms.
- **Chandre 2010.** Methods exclude the "ITPS + torn untreated net" arm from genotyping, but the table's arm is just "ITPS + untreated net".
- **Pennetier 2008.** Methods say genotyping was of control-hut mosquitoes, but Table 3 is by treatment.
- **Diabaté 2006** (VK; permethrin plastic sheeting; kdr by mortality according to the abstract) is listed with no data because the full text could not be reached. IRD copy: `horizon.documentation.ird.fr/exl-doc/pleins_textes/2025-01/010035630.pdf`.
- **Ask-the-authors candidates for by-outcome counts with non-fixed markers:**
  - Tungu (Muheza, kdr L1014S about 0.47; Nash trials 26/35).
  - Sanou 2026 (L995F 0.49-0.80; dual_w30/w31).
  - Martin 2026.
  - Figure-only Wondji-group studies (they publish Source Data or supplements on request).
