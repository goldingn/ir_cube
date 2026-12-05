# Bioassay vs experimental hut mortality: data and code provenance

Compiled 30 Nov 2026 for the check of the bioassay-to-EHT-mortality relationship used in the
Imperial pyrethroid-only net models (Churcher et al. 2016; Nash et al. 2021; Sherrard-Smith et
al. 2022 Lancet Planet Health and Nat Commun; Churcher et al. 2024 Lancet Glob Health). The
findings are in `report_literature.md`.

All supplements were downloaded from the Europe PMC REST endpoint
`https://www.ebi.ac.uk/europepmc/webservices/rest/<PMCID>/supplementaryFiles` (a zip of the
journal's supplementary files), unless stated otherwise.

## Source files (unchanged copies)

| File | Origin | Contents |
|---|---|---|
| `data/source/nash2021_mmc2_DatabaseA1.xlsx` | Nash et al. 2021, Curr Res Parasitol Vector-Borne Dis 1:100047, doi 10.1016/j.crpvbd.2021.100047, PMC8906077, Supplementary file 2 (`mmc2.xlsx`) | "Database A1: Pyrethroid resistance and ITN survival". Sheets: References (35 trial codes), Data (98 rows), Key (column definitions). The sheet notes "Full dataset included 2 additional unpublished studies". |
| `data/source/nash2021_mmc3_DatabaseA2.xlsx` | same paper, Supplementary file 3 (`mmc3.xlsx`) | Database A2: all-ITN hut outcomes (deterrence, feeding); no bioassay data. |
| `data/source/churcher2024_appendix2_mmc2.xlsx` | Churcher et al. 2024, Lancet Glob Health 12:e1973-83, doi 10.1016/S2214-109X(24)00329-2, PMC11584316, `mmc2.xlsx` (appendix 2) | Sheets: Trial studies; "Data 1 mortality Nash update" (= Nash Database A1 minus trial 35, plus columns nsites and rep_studies, and a line "UNPUBLISHED DATA AVAILABLE ON REQUEST, SUBJECT TO PERMISSIONS FROM DATA OWNERS"); Data 2 Experimental Hut studies; pyrrole and PBO comparison data. The "Trial studies" sheet lists trial codes 36 (Rowland et al. unp) and 37 (Ngufor et al. unp) as "Not included in Nash et al supplementary material". |
| `data/source/churcher2024_appendix{3,4,5}_*_mmc{3,4,5}.csv` | same paper, appendices 3-5 | MINT net parameters (dn0, rn0, gamman) by resistance (bioassay survival 0-1 in steps of 0.01) for pyrethroid-only, pyrethroid-PBO and pyrethroid-pyrrole nets. |
| `data/source/churcher2016_fig2_sourcedata2_M1.xlsx` | Churcher et al. 2016, eLife 5:e16090, doi 10.7554/eLife.16090, PMC5025277, Figure 2 source data 2 | Meta-analysis M1: 20 data rows of bioassay (tested, dead) and hut (collected, dead). |
| `code/nash2021_A1_loglogistic.stan`, `code/nash2021_A1_logistic.stan` | Nash et al. 2021 Supplementary files 4 and 5 (zips `mmc4.zip`, `mmc5.zip`) | Stan code fitting the bioassay-EHT relationship (A1), log-logistic and logistic. |
| `code/nash2021_A2_deterrence.stan`, `code/nash2021_A2_successfully_fed.stan` | Nash et al. 2021 Supplementary files 6 and 7 | Stan code for the A2 hut-outcome relationships. |
| `code/churcher2016_openbugs_code1.{docx,txt}` | Churcher et al. 2016, Source code 1 (`elife-16090-code1.docx`) | OpenBUGS code for the Figure 2 and 3 fits (M1 relationship included). |

Papers and appendices read are in `papers/` (Nash 2021 main text and Supplementary file 1;
Churcher 2024 main text and appendix 1; Churcher 2016 full-text XML; Sherrard-Smith 2022 Lancet
Planet Health main text (LSHTM Research Online eprint 4664482) and appendix 2 from
`https://ars.els-cdn.com/content/image/1-s2.0-S2542519621002965-mmc2.pdf`; Sherrard-Smith 2022
Nat Commun 13:3862 full text and supplements, PMC9256631). Original trial papers used for site
coordinates and dates are in `orig/` (Europe PMC full-text XML).

## Derived tables

| File | Built by | Contents |
|---|---|---|
| `data/nash2021_databaseA1_bioassay_eht.csv` | `build_data.R` | All 98 rows of Nash Database A1 with the reference (author, year, title, link) joined from the References sheet, `bioassay_mortality` = Bioassay_N_dead / Bioassay_N_tested and `eht_mortality` = N_dead / N_total (proportions), and four flags: `used_in_nash_fit` (Hut is East or West; Nash excluded Ifakara huts), `in_churcher2024_data1` (row also in Churcher 2024 appendix 2 "Data 1"; FALSE only for trial 35), `churcher2024_listed_product` (Net is one of the pyrethroid-only products listed in Churcher 2024 appendix 1 section 1.2), `candidate_churcher2024_figS1A` (listed product and East/West hut). One row = one (bioassay, EHT arm) pair, so an EHT arm with two bioassays appears twice and one bioassay paired with three nets appears three times. All nets unwashed (N_washes = 0). Bioassay_N_known = 0 means the paper did not give the number tested and Nash set it to 50. Bioassay_type "pre2000" rows are trials before 2000 that Nash assigned 50 tested, 50 dead (no resistance). Est_Start is Nash's trial start year, "estimated from the average time from the study until publication" where not given (the file does not flag which). |
| `data/source/mosqnetefficacy_mortality_data_from_Nash2021.csv` | GitHub EllieSherrardSmith/Mosq-Net-Efficacy, `data/mortality_data_from_Nash2021.csv` (commit d61c4f5) | Data behind the Churcher 2024 log-logistic fit: Nash A1 + 3 unpublished rows (trial 36 Rowland et al., Lower Moshi, Interceptor, 2014; trial 37 Ngufor et al., Cové, Olyset Net, 2018). |
| `data/mosqnetefficacy_bioassay_eht_with_churcher2024_fit_flag.csv` | `build_data.R` | The above with proportions, `in_nash_public_file`, and `in_churcher2024_fit` (the Part 1 filter). |
| `code/mosqnetefficacy_Part1_log_logistic_fit.R`, `code/mosqnetefficacy_Part5_parameter_determination_median.R` | same repo, `R code/` | Fit script (its Stan model is byte-identical to Nash Supplementary file 4) and the script turning the fit into malariasimulation/MINT parameters. |
| `refit/refit.R`, `refit/refit.log` | this check | Refit of the log-logistic to the Churcher 2024 subset and to all 80 East/West rows, to check the published estimates. |
| `data/q5_low_bioassay_mortality_arms_unpublished_mosqnet.csv` | `build_q5.R` | The 2 rows of unpublished trial 37 below 30% bioassay mortality. |
| `data/churcher2024_appendix2_data1_mortality_nash_update.csv` | `build_q5.R` session (readxl export) | Churcher 2024 appendix 2 "Data 1" sheet as CSV. |
| `data/churcher2016_M1_bioassay_eht.csv` | `build_data.R` | Churcher 2016 M1 rows with proportions and the Nash trial matched on identical hut counts (N_total, N_dead). Unmatched: row 2 (Tanzania, Olyset; Kitau et al. 2014 by elimination from Table 3; the "bioassay" is a 3-min ball bioassay on Olyset netting, see report), row 12 (Nigeria; Adeogun et al. 2012b), rows 13-14 (Burkina Faso; Toé 2015 PhD thesis; near-identical to Nash trial 23 Tengrela rows, 923/179 vs 922/179 and 858/165 vs 859/173). |
| `data/trial_site_details.csv` | by hand from the original papers | Site name, coordinates and trial and bioassay dates as printed in the original papers (with the paper used), for the trials with bioassay mortality below 30% plus a few others. Blank or "not checked" where the paper was not accessible. |
| `data/q5_low_bioassay_mortality_arms_nash.csv` | `build_q5.R` | Nash A1 rows with bioassay mortality < 20% and 20-30%, joined to the site details. |
| `data/q5_low_bioassay_mortality_arms_churcher2016_only.csv` | `build_q5.R` | Churcher 2016 M1 rows below 30% not present in Nash A1. |
| `data/churcher2024_figS1A_blobs_rough.csv` | `digitise_figS1A.R` | Rough pixel digitisation of the orange points in Churcher 2024 appendix 1 Figure S1A (embedded 900 x 386 PNG): blob centroids in % bioassay survival (x) and % hut survival (y). Overlapping points merge into one blob. Used only to check which rows appear in the figure. |

## Which paper's subset each row belongs to

- Nash et al. 2021 fit (A1): rows with `used_in_nash_fit` TRUE (77 public rows, 32 trials,
  50 distinct EHT arms, 53 distinct bioassays). The paper reports "107 datapoints ... from 34
  EHTs"; the public file has 30 rows fewer. The References sheet says "Full dataset included 2
  additional unpublished studies", and Churcher 2024 lists them as trial codes 36 (Rowland et al.
  unp) and 37 (Ngufor et al. unp); whether they account for all 30 rows cannot be checked.
- Churcher et al. 2024 fit and Fig S1A: rows with `in_churcher2024_fit` TRUE in
  `data/mosqnetefficacy_bioassay_eht_with_churcher2024_fit_flag.csv` (51 rows).
  - Source: GitHub `EllieSherrardSmith/Mosq-Net-Efficacy`, file `data/mortality_data_from_Nash2021.csv`
    (last changed in commit d61c4f5, 30 Apr 2022; repo head 057ac81, 15 Jul 2024). The file is Nash
    Database A1 (all 98 rows) plus 3 rows of the unpublished trials 36 and 37.
  - The filter comes from `R code/Part 1 log logistic fit.R` (copy in `code/`): Hut not Ifakara and
    Net in a list of 14 product names, which includes generic "PermaNet". That script also draws Fig
    S1A (orange points, yellow band).
  - The 51 rows are the 47 `candidate_churcher2024_figS1A` rows (which include trial 35), the
    pre-2000 "PermaNet" row of trial 27, and the 3 unpublished rows.
  - The rough digitisation of Fig S1A (`data/churcher2024_figS1A_blobs_rough.csv`) matches these
    points, including trial 36 at 28% bioassay survival and 39% hut survival.
  - Flag `in_churcher2024_fit` is also added to `data/nash2021_databaseA1_bioassay_eht.csv`.
- Churcher et al. 2016 M1: `data/churcher2016_M1_bioassay_eht.csv`.
