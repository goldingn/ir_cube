# 24 h and 72 h hut mortality: phase 1, primary dual-AI trials (2 Dec 2026)

Data only. Nothing in `joint_v4/` or `va/` was changed.

## Scope
Target: trials in `joint_v4/data_v5/arms.csv` with a new (age 0) dual-AI arm that has d72 but no d24, excluding
the trials on churcher_* sites. That gives 22 trials, 33 dual-AI arms and 17 papers. For each trial, every
reported arm of a type in arms.csv (untreated, pyrethroid-only, PBO, dual-AI; new, field-aged and washed) is extracted.

Not extracted: Royal Guard (PPF) arms, chlorfenapyr-only CTN or IRS arms, double-net combinations
(Syme 2023b), partly treated nets (Lissenden 2025 roof-only and sides-only), and the Kibondo 2022 window-netting or
cloth-window huts (the same exclusions as arms.csv).

## Files
- `time_points_primary.csv`: one row per arm (192 rows). Columns:
  - `arm_id`: the arms.csv id, blank if the arm is not in arms.csv (washed arms, MAGNet, Martin's std_interceptor).
  - `age_years`, `washes`: net age in years and number of washes.
  - `n`, `d_immediate`, `d24`, `d72`: mosquitoes collected, dead at collection, dead by 24 h, dead by 72 h (cumulative counts).
  - `d24_status`: one of `reported`, `reported (24 h only)`, `derived from dataset`, `figure read` or `not reported`.
  - `derived`: TRUE where counts were computed from percentages, a figure or a per-mosquito dataset.
  - `new_d24`: TRUE where arms.csv has d24 = NA and this extraction found a 24 h count.
  - `armscsv_*`: the arms.csv values, for comparison.
  - `source`: table or file, and how the counts were summed.
- `d72_disagreements.csv`: places where arms.csv and this extraction differ.
- `rise_24_72_by_type.csv`: summary of the 24 to 72 h rise. `rise` = (d72 - d24)/n. `surv` = (d72 - d24)/(n - d24), the
  share of 24 h survivors dead by 72 h.
- `scripts/rows.py` holds the hand-entered values, with the source for each. `scripts/build.py` writes the three CSVs.
  `work/martin_sums.csv` holds the sums from the Martin 2024 S1 Data.
- `lit/camara2018/`: the Europe PMC figure bundle for Camara 2018 (Fig. 3).
- The other sources were already on disk, in `va/lit/` (txt, xml, supp).

## Method
Every value was read from the paper's tables, its supplement or its published dataset, not from compilations:
- Supplement docx files were converted with `scripts/docx2txt.py`.
- Datasets were summed with small R calls: Kibondo xlsx, Sovegnon Figshare xlsx, N'Guessan S1 xlsx, Martin .dta and Lissenden csv.
- The VA extraction values (`va/extract/`) were re-checked against those sources. All agree.

## Result
- 20 of the 33 target dual-AI arms (15 of the 22 trials) now have both time points:
  - 17 from printed counts or a published dataset;
  - 2 derived from Sovegnon's per-mosquito dataset;
  - 1 read from a figure (Camara).
- 24 h is genuinely not reported for 13 target arms. These come from 7 papers, plus Kibondo 2022's hut-design experiments:

| Paper | Where checked | What is reported |
|---|---|---|
| N'Guessan 2016 | text, Tables 2-3, S1 dataset | 72 h total and immediate deaths only |
| Syme 2023a | Table 3, Fig. 3, supplement | 72 h only |
| Syme 2023b | Table 3, supplement | 72 h only |
| Syme 2025 | Table 3, supplement | 72 h only |
| Fagbohoun 2026 | Methods, S2 Table | "recorded after 72 hours" |
| Kibondo 2022 design experiments | Methods, dataset | 72 h columns only (the main trial has 24 h) |
| Oruni 2026 | Table 1 | each net scored at one holding time; IG2 at 72 h only |
| Tchouakui 2023 | Table S1, Fig. 6 | immediate and 72 h only |

- Immediate deaths, a lower bound on d24, are in `d_immediate` for N'Guessan, Tchouakui and Oruni.
- 19 target arms had a 24 h count in the paper or its data that had never been carried into arms.csv (`new_d24`).

## Decisions and problems
1. Sovegnon 2024 prints 72 h only. Its Figshare dataset has one row per mosquito, with `longevity` = days alive after
   collection (Fig. 3: day 0 = collection day). I took d24 = longevity 0 or 1, and checked that d72 (= `mortality.72hrs`)
   reproduces arms.csv exactly. This rests on my reading of the variable.
   Trial 1 (LRS season) is odd: the untreated net's 72 h mortality is 51% (167/325) against 1% at 24 h, and IG2's
   rise is 27 points. Treat this trial's 24 to 72 h rise with caution.
2. Camara 2018 prints no dead counts, only Table 3 (corrected 72 h %) and Fig. 3 (immediate, 24 h and 72 h %, uncorrected).
   - I measured the bar heights from the figure image (about +-1 point) and took counts = round(% x n).
   - The paper's own numbers agree with the figure: control 72 h 9.2% against 9% in the text; IG2 corrected 88% against 87% in Table 3.
   - arms.csv's Camara counts (Churcher / Nash compilations) do not match the paper:
     - control d72: 89 in arms.csv, 56 from the paper (14.6% against the paper's 9%);
     - Interceptor d72: 59 against 50;
     - IG2 d72: 278 against 272.
   - Figure-read arms are left out of the summary.
3. Oruni 2026 prints % only, so its counts are round(% x n), as in arms.csv. The control's holding time is printed as
   "24 h-72 h"; it is entered as 72 h, as in arms.csv.
4. N'Guessan 2016: arms.csv's d24 for U13 (19) and P20 (125) is not in the paper or its dataset. The immediate deaths there
   are 18 and 100; the values come from the Nash 2021 database.
5. Kibondo 2022 main trial: the 24 h and 72 h dataset rows have slightly different totals (control 610 vs 612; Interceptor
   621 vs 620). n is the 72 h total.
6. Sanou 2026 (Research Square preprint) defines Dead_24h as "the count of dead within 24 h post collection". It does not
   say whether immediate deaths are included; I assumed cumulative.
7. Martin 2024 rounds: huttrialno 1-4 = 12 m, 5, 6, 7, 9 = 24 m, 10, 11, 13, 15 = 36 m. These reproduce every arms.csv value.

## d72 checks
Every d72 (and n) matches arms.csv except Camara 2018 (`dual_w1`: U50, D1, A1; see item 2 above). Where arms.csv
already had d24, the values also match, except U50 and D1 (Camara) and U13 and P20 (item 4).

## 24 to 72 h rise, new unwashed nets (figure-read arms excluded)

| Type | Arms (trials) | (d72 - d24)/n, median [range] | Pooled | Share of 24 h survivors dead by 72 h, median [range] | Pooled |
|---|---|---|---|---|---|
| Untreated | 18 (14) | 0.028 [0.001, 0.508] | 0.025 | 0.028 [0.001, 0.511] | 0.026 |
| Pyrethroid-only | 24 (14) | 0.090 [0.000, 0.388] | 0.062 | 0.103 [0.000, 0.489] | 0.072 |
| PBO | 9 (5) | 0.095 [0.000, 0.240] | 0.031 | 0.143 [0.000, 0.500] | 0.050 |
| Dual-AI | 19 (14) | 0.065 [0.000, 0.267] | 0.064 | 0.171 [0.000, 0.798] | 0.121 |

Rows with n >= 50, and the field-aged and washed summaries, are in `rise_24_72_by_type.csv`. The maximum for untreated, pyrethroid-only
and dual-AI nets is the Sovegnon trial 1 arm; for PBO it is a Martin 2024 Olyset Plus arm with n = 25.
All summaries (new, field-aged, washed) exclude the figure-read Camara arms. The washed summary was corrected on 2 Dec to
drop Camara's two washed arms.

# Phase 2: Churcher 2024 compilation trials (2 Dec 2026)

## Scope
These are the 15 trials on churcher_* sites (`dual_w2`, `dual_w4`-`w9`, `dual_w11`-`w18`), with 16 dual-AI and 15
pyrethroid-only arms. They are Churcher 2024's Fig. 1A rows 7, 10-15 and 17-25 (rows 23 and 24 share one pyrethroid-only arm).

## Files
- `time_points_churcher.csv`: one row per arms.csv arm (31 rows), plus 12 extra Martin 2024a arms (see below).
  - `churcher_row`: the Churcher Fig. 1A row.
  - `source_paper`, `phase1_trial`: the published source where one was found, and the phase-1 trial that holds the same mosquitoes.
  - `d24_status`: as in phase 1.
- `bioassays_churcher.csv`: discriminating-dose bioassays found.
- `scripts/build_churcher.py` writes both files and `rise_24_72_by_type_combined.csv`.
- `work/martin_by_huttrial.csv`: the Martin 2024 S1 Data summed per hut trial.

## Tracing
- Churcher's appendix 2 (`mmc2.xlsx`, tab `data_pyrrole_impact_analysis`) lists only the 8 public rows by author. The
  rest of that tab is replaced by "UNPUBLISHED DATA AVAILABLE ON REQUEST, SUBJECT TO PERMISSIONS FROM DATA OWNERS".
- The `Trial_studies` tab names the unpublished data owners: Rowland, Sanou (Essentials x2, plus one), Tungu (Veeralin),
  Moore, Ngufor x2, Toe, Djogbenou x3 (two "short rain 2020/2021"), Emidi, Protopopoff and Zahouli. It does not say
  which owner gave which Fig. 1A row.
- So the source of these rows is unpublished data, which I did not seek or read. I searched for published versions by
  matching numbers. A match needs:
  - the pyrethroid-only proportion dead (exact, or within one death);
  - the dual-AI proportion dead (within 0.06);
  - and the dual-AI n (within a factor of 1.5).
- Candidates checked:
  - the 85 published dual-AI comparisons in `va/dual_ai_eht_comparisons.csv` (the VA literature search, to 2026);
  - every pyrethroid-only x dual-AI pair in phase 1's papers, including aged and washed arms and 24 h comparators;
  - every subset of Martin 2024a's 12 hut trials;
  - the Lissenden 2025 multi-site dataset, where only CSRS and NIMR have a pyrethroid-only arm (both are phase 1).
- Results:
  - **Row 21 (`dual_w15`): exact match** with Martin 2024a, An. gambiae, the first three hut trials of the 12-month
    round (huttrialno 1-3): Interceptor 3/17 and IG2 7/18, against Churcher's 3/17 and 7/18.
  - **Row 19 (`dual_w13`): probable match** with Martin 2024a, An. funestus, the same three trials: Interceptor 2/4
    and IG2 5/9, against Churcher's x = 0.5 (n 10 estimated) and about 5/8.
  - Protopopoff, one of the data owners, is Martin 2024a's senior author. These two Churcher trials are therefore
    early cuts of mosquitoes already in phase-1 trials `dual_w26` and `dual_w27`: **the same mosquitoes are counted
    twice in data_v5.** They are excluded from the combined summary.
  - Rows 7, 10-15, 17, 18, 20, 22, 23/24 and 25 (13 trials) have no published source. 24 h is therefore not
    available, and arms.csv's n and d72 stay Churcher's digitised values.
  - Earlier work had already matched rows 8/9 (Syme 2023a), 16 and 26 (Sovegnon 2024 trials 1 and 2). Those are
    phase-1 trials (`dual_w3`, `dual_w10`, `dual_w19`), not on churcher_* sites.
- For `dual_w13` and `dual_w15`, every Martin arm in hut trials 1-3 is given:
  - untreated;
  - new Interceptor positive control;
  - Olyset Plus new and 12 months;
  - Interceptor and IG2 at 12 months.
  - Royal Guard is not extracted.

## Bioassays
No WHO tube discriminating-dose bioassay exists for any phase-2 trial:
- The 13 unmatched trials have no published source.
- Martin 2024a reports only CDC bottle tests: alpha-cypermethrin 69% and permethrin 25%, n not printed. These were
  dropped from `dual_w26` and `dual_w27` in data_v5 under rule 3.
- `bioassays_churcher.csv` records this.

## Combined 24 to 72 h rise (phases 1 + 2)
The source is `rise_24_72_by_type_combined.csv`. Figure-read arms are excluded, and so are Martin arms that duplicate
phase-1 mosquitoes. Phase 2 adds no independent arms, so the combined figures equal phase 1's.
