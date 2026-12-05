# Holding times behind the 24 h-only hut arms (4 Dec 2026)

Updated 4 Dec 2026 (afternoon): the four papers not checked before (Adeogun 2012, N'Guessan 2010, Mosha 2008, Ngufor 2016
Sci Transl Med) were read in full (PDFs supplied by Nick, in ~/Dropbox/github/ir_cube/data/raw/papers/). Three hold for 24 h
after collection (as modelled); Adeogun 2012 states no holding time. Rows updated in holding_times.csv; no data file changed.
Later on 4 Dec, Nick's decisions added 7 24 h-only arms to data_v7 (N'Guessan 2010 Olyset Net, Allossogbe 2017 LifeNet, Alou
2026 Lupiro x5); their papers are 'as modelled', so the counts in the table include them.

Read only. No data files changed.

## Scope
- The 139 arms in `joint_v4/data_v6/arms.csv` with d24 present and d72 missing.
- Joined to `review_artifact/src/observations.csv` for `paper_id`: 35 papers.
- For each paper I read the Methods (hut collection and holding), the outcome definitions, and the table/figure labels.
- Sources: PDFs in `review_artifact/pdf/`, `pbo/lit/`, `citn/lit/`, and Europe PMC full text already on disk (Tungu 2021 Veeralin).
- Nothing new was downloaded, except one Europe PMC search for Adeogun 2012, which is not indexed.

## File
`holding_times.csv` has one row per paper. Columns:
- `n_24h_only_arms`: number of 24 h-only arms from that paper.
- `holding_times_mentioned`: every holding time the paper gives, hut and bioassay.
- `reported_timepoint`: the time point of the hut mortality the paper reports.
- `measured_from`: collection or exposure, as the paper states it.
- `classification`, `quote`, `location`: the result, the key sentence and where it is (PDF page). `notes` adds detail.

## Result
All times are counted from the morning collection. The model's "24 h" means dead by 24 h of holding after that collection.

| Classification | Papers | Arms |
|---|---|---|
| (1) as modelled: reported mortality = deaths by 24 h of holding | 28 | 126 |
| (2) longer holding: Sovegnon 2024, 72 h printed (the d24 used is derived from daily data) | 1 | 4 |
| (3) immediate only | 0 | 0 |
| (4) mixed/unclear/not stated | 6 | 16 |

Group (4) in detail:
- Holding time not stated: Adeogun 2012, Ngufor 2022, Tungu 2021 Veeralin and WHOPES 2012 (4 papers, 13 arms).
- Contradictory: Bayili 2017 (1 paper, 1 arm).
- Not checked: unpub_pyr (Nash trial 37; unpublished, 2 arms).

- No paper holds mosquitoes for 48 h. No paper labels a longer hold as "24 h".
- Corbel 2010 holds live mosquitoes for 24 h after the morning collection. It states no other holding time. Its "Overall mortality" (Additional file 3) is immediate deaths plus deaths during that 24 h hold.

## Papers that are not "as modelled"
- **Bayili 2017** (1 arm, P44 Interceptor).
  - The Methods say hut survivors were held "for 72 h to assess delayed mortality", but the outcome is defined as dead "when collected and after 24 h".
  - Fig. 2, the only place hut mortality appears, has no time label.
  - The count used (112/519) is from Nash Database A1, trial 33, which labels it 24 h. It may be a 72 h value.
- **Sovegnon 2024** (4 arms, trial 1).
  - The paper prints 72 h only: "delayed mortality was recorded after 72 h for all of the treatments".
  - The d24 used is derived from the per-mosquito Figshare longevity variable: longevity <= 1 day, where day 0 is the collection day (Fig. 3). It is about 24 h after collection if that reading is right.
- **Not stated** (hut holding time absent; entered as 24 h by default):
  - Ngufor 2022: "Mosquitoes were held at 27 ± 2 °C during the observations".
  - Tungu 2021 (Veeralin): "mortality (the proportion of mosquitoes killed)".
  - WHOPES 2012 (Olyset Plus, Muheza): "induced mortality (the proportion of mosquitoes killed, corrected for control)". It prints no counts.

## Wording or reference-point caveats among the 24 h papers
- **Hughes 2020.** Survivors were held until death and scored daily. The 24 h value is "dead on collection or dying within the first 24-hours" (Table S7). The Methods say "24-h post-exposure".
- **Oruni 2026.** Each arm has its own holding time (Table 1). The arms used are all 24 h. The generic definition says delayed deaths are those "after 24 h to 72 h".
- **Mahande 2018.** The hut Methods give no holding time. Only Table 1 has a row "Number dead females after 24 h".
- **Allossogbe 2017.** The definition reads "died 24 hours post observation time".

## Paper does not print the count used
These counts come from a compilation (Nash 2021 or Churcher 2024) or are derived from printed percentages:
- Compilation counts:
  - Toe 2018: counts are in Table S2, which was not obtained.
  - Malima 2008: only percentages are printed.
  - Bayili 2017: figure only.
  - WHOPES 2012: percentages only.
  - (Adeogun 2012 and N'Guessan 2010 were listed here before; their full texts print the counts used: Adeogun Table 2,
    N'Guessan Table 1 'no. dead', control dead derived from 16%.)
- Derived from printed percentages: Mosha 2008 (Table 2: 11.8% of 196, 0.0% of 195), Corbel 2010, Menze 2020, Oumbouke 2019b, Oruni 2026, Allossogbe 2017 (back-calculated from Abbott-corrected percentages), Hughes 2020 and Yewhalaw 2022.
- The timing statements above are the papers'. A compiled count's own time label (Nash: "24 h post-collection") was not checked beyond that.

## Not checked
- unpub_pyr (Nash trial 37) is unpublished and was not sought.
- Adeogun 2012, N'Guessan 2010, Mosha 2008 and Ngufor 2016 (Sci Transl Med), listed here before as not open access, were
  checked on 4 Dec 2026 from the full texts:
  - Mosha 2008: "All the live mosquitoes were held in a field insectary for 24 h" (Methods p. 369): as modelled.
  - N'Guessan 2010: "Live mosquitoes were held for 24 h to determine delayed mortality." (section 2.5): as modelled.
  - Ngufor 2016: "mortality was recorded after a 24-hour holding period"; Table 3 "No. of dead after 24 hours": as modelled.
  - Adeogun 2012: no holding time for hut mosquitoes ("% overall mortality", Table 2): not stated.
