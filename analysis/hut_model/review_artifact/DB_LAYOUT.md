# EHT data review page: database layout

Artifact: https://claude.ai/artifact/7RFjSBmcWa5hz5c41dciXj (private; capability `db` with default rules).
Page source: `src/page.html` + `src/data.json`, assembled into `eht-review.html` by `build/assemble.py`.

**Latest republish: 7 Dec 2026 13:12 AWST, version `1796620369-763f` (exiting removed from the hut outcomes: no model uses it; ids and marks unchanged). Before: 5 Dec 2026 20:54 AWST, `1796475267-23b7` (resistance markers added; see "Resistance markers (5 Dec 2026)" at the end).**

**Data shown (since 4 Dec 2026, republished 14:47 AWST, version `1796366824-328d`):** the hut model's data,
`bioassay_audit/data_v7/` (see "Model data data_v7" below; from 11:36 AWST to then `joint_v4/data_v6/`)
(arms.csv incl. untreated and field-aged arms, bioassays.csv, trials.csv). Rows on the page that data_v6 excludes are still
listed and marked "excluded from the model" with the reason; values data_v6 changed show the model value with the change and
its reason. See "Model data (4 Dec 2026)" below. All of Nick's earlier marks were cleared at this rebuild (backup
`db_backup_2026-12-04.json`).

Nick's review marks live in the artifact's shared database, in three collections. Read them with the
Artifact tool: `action: "read_db"`, `url` as above, `db_op: "list"`, `collection: "obs"` (then `"groups"`,
`"papers"`); add `query: {limit: 1000}` and page with `query.cursor` if a `next_cursor` comes back.
A document exists only once Nick has touched that row, table or source; absent means unmarked.

## Collections

| Collection | Document id | Fields |
|---|---|---|
| `obs` | observation id (below) | `verdict`: `"correct"`, `"incorrect"` or `null` (unticked); `comment`: string; `updated`: ISO 8601 time (UTC) of the last change |
| `groups` | group id, `<paper_id>-g<k>` | `verdict`: `"correct"` (shown as "All correct"), `"incorrect"` ("Some incorrect") or `null`; `comment`; `updated` |
| `papers` | paper id (e.g. `corbel2010`) | `status`: `"todo"`, `"doing"` (In progress) or `"done"` (Reviewed); `comment`; `updated` |

A `comment` field may be missing when only a box was ticked; a `verdict` field may be missing when only a
comment was written.

## Ids

- Hut arms: `arm_id` from `joint_v3/arms.csv` (P..., D..., A..., B..., Q...).
- Untreated (control) arms: `arm_id` from `untreated/data_untreated_arms.csv` (U...), added 1 Dec 2026.
- Field-aged arms: `arm_id` from `untreated/data_aged_arms.csv` (G...), added 1 Dec 2026.
  U and G ids are kept stable by `untreated/build/ids_untreated.csv` and `ids_aged.csv` (a slot keeps its id on rebuilds).
- Bioassays: `BA-<trial>-<ins>-<N>-<D>` built from `joint_v3/bioassays.csv`, where `<trial>` is the trial with
  characters other than letters, digits, `_ - .` replaced by `_`, and `<ins>` is `per`, `del`, `alp` or `lam`
  (permethrin, deltamethrin, alpha-cypermethrin, lambda-cyhalothrin). Example: `BA-Nash_trial_15-per-100-8`.
- Groups: `<paper_id>-g<k>`, the k-th table/set on that paper's page (titles in `src/data.json`, `papers[].groups`).
  Untreated arms are inserted into the existing group that holds the treated arms they serve (right after them), so
  those group ids are unchanged. Field-aged arms get their own groups, appended after a paper's existing groups
  ("Field-aged nets (...)", one per species where a paper has two), so they take the next free `g<k>`.
- Papers: the `id` values in `build/papers_spec.py` / `src/data.json`.

`src/observations.csv` maps every observation id to its paper and group, with the values the model uses
(`obs_id, kind, paper_id, group_id, trial, product_or_insecticide, n, dead_24h, dead_72h, bioassay_N,
bioassay_D, comparator, sources, months, serves_or_reference, excluded_from_model`; the last is the exclusion reason, empty for rows in data_v6; since 5 Dec also `out_collected, out_hut_nights, out_nights_flag, out_fed, out_fed_denominator, out_fed_flag, out_exited, out_exit_denominator, out_exit_flag`, the hut outcomes below, empty for bioassays and excluded arms). `kind` is `arm`, `bioassay`, `untreated arm` or
`field-aged arm`; `months` is the field age (field-aged arms only); `serves_or_reference` lists the treated arms an
untreated arm is the control for, or a field-aged arm's unused reference arm of the same product. For field-aged
arms `comparator` is as in `untreated/data_aged_arms.csv`. 386 observations at first (1 Dec): 207 hut arms, 66 bioassays, 74 untreated arms and 39 field-aged arms; 433 since the 1 Dec bioassay re-extraction (113 bioassays)
(the last two added 1 Dec 2026).

A group verdict stands for every row in that group that has no verdict of its own. The untreated arms were added to
existing groups on 1 Dec 2026, when the database held no marks, so no earlier group verdict covers them. Rows shown on two
pages (the same arm or test reported twice, e.g. `P46` on Ngufor 2017 and the WHOPES 2017 report) have one
`obs` document; group marks belong to the row's main page only (`group_id` in `observations.csv`).

## 24 h / 72 h time points (added 2 Dec 2026)

`build_data.py` overlays the 2 Dec re-extraction on the rows already on the page; no ids were added or changed.
Inputs: `time_points/time_points_primary.csv` and `time_points_churcher.csv` (one row per arm, `arm_id` = page id)
and `joint_v4/data_v6/changes.csv` (the model-data changes Nick decided on 2 Dec; `field` d24/d72, or `row` = dropped).
Extra fields on an observation in `src/data.json` (constants `TP_DATE`, `TP_FILES`, `CHANGES`, `TP_IMG` in the overlay block):

| Field | Meaning |
|---|---|
| `tp` | the re-extraction: `status` (`reported`, `reported (24 h only)`, `derived from dataset`, `figure read`, `not reported`), `n`, `d0` (dead at collection), `d24`, `d72`, `source` (where checked), `notes` |
| `changes` | list of `{field, old, old_model, new, source}`: `old` is the value the page showed before, `old_model` data_v5's; `d24`/`d72` now hold `new` |
| `dropped` | reason the row left the model data (dual_w13, dual_w15: A19, D18, A21, D20); the row stays on the page with its marks |
| `changed_at` | `TP_DATE`; the page shows "Changed after your review" on a row with `changes` whose `obs` mark has `updated` before this date (the mark is kept) |
| `img`, `img_label` | Camara 2018 rows: `digitised/camara2018_Fig3.jpg` (Fig. 3, the bars read) |

Touched rows get the flag "new 2 Dec" (values changed) or "2 Dec: 24 h not reported" (dropped rows: "excluded from the model" since 4 Dec), and the dataset
tag `tp` (filter chip "New 2 Dec (24 h / 72 h)"). 182 rows have `tp`, 32 have `changes`, 4 are dropped. Database backup before
this republish: `db_backup_2026-12-02.json` (15 obs marks, 0 group marks, 2 paper documents; unchanged after it).
`observations.csv` gives the new d24/d72 values.

## Model data (4 Dec 2026)

Rebuilt 4 Dec 2026 (page republished 11:36 AWST) so the values shown are `joint_v4/data_v6`'s. The 2 Dec time-point overlay
(above) is unchanged and now includes `changes.csv`'s Sovegnon trial 1 rows (Nick's decision 7: A16, D15, G25, U52 72 h counts
dropped, 24 h kept). A block after it in `build_data.py` ("model data: joint_v4/data_v6") then:

- takes trial site/year from `data_v6/trials.csv` (Nash trial 13 year 2012 -> 2014; its rows flagged "year corrected");
- sets every arm's n/d24/d72 to `data_v6/arms.csv`; a value that differs is added to `changes` with its reason from
  `data_v6/decisions.csv` (A28 d24 NA -> 488, d72 488 -> 501; P42 d72 35 -> 34);
- sets every bioassay's N/D to `data_v6/bioassays.csv`, matched by `test_id` (= the page id); changes as above (12 rows:
  Nash trials 8, 9, 15, 21, 26, alou2026 M'be, dual_w32);
- a test data_v6 pools with its sibling-species test (`test_id` joined by `+`; the three dual_w10 pairs) keeps its own counts
  and gets `pooled` (the pooled row and reason);
- a page row not in data_v6 gets `dropped` (reason from `changes.csv` or `decisions.csv`; page box "Excluded from the model").

Dataset tags (filter chips) "changed" ("Model value changed") and "excluded" ("Excluded from the model"); flags "model value
changed", "excluded from the model", "pooled in the model". `changes` entries carry `field` d24, d72, n, N or D; for the
4 Dec ones `old` = `old_model` = the value shown before.

Counts: 433 observations (ids unchanged): 320 hut arms (207 treated, 74 untreated, 39 field-aged) and 113 bioassays.
Excluded 27: 9 arms (A19, A21, D18, D20: dual_w13/w15; P46, U26: Nash trial 34; A5, P49, U28: Nash trial 36) and 18 bioassays
(bottle tests, Nash trials 34/36, second copies of shared tests on Nash trial 18 and dual_w19, Hughes 2016wild, Oruni May 2023).
Changed values: 46 rows (34 arms, 12 bioassays). Pooled: 6 rows (3 model rows). In the model: 311 arms; 95 bioassay rows = 92
model rows. Database backup before this rebuild: `db_backup_2026-12-04.json` (15 obs marks, 0 group marks, 2 paper documents,
as on 2 Dec); all were then deleted on Nick's instruction, so the database started empty.

## Model data data_v7; number tested not printed (4 Dec 2026, second rebuild)

Republished 4 Dec 2026 13:31 AWST (version `1796362263-69ef`). The values shown are now `bioassay_audit/data_v7`'s
(data_v6 without Nash trial 12's two hut-survivor bioassays, with the number tested imputed where the source prints
none). Nick's marks were kept: backup `db_backup_2026-12-04b.json` (31 obs marks, 1 group document, 4 paper documents;
36 documents before and after the republish, none changed).

- The extraction (`bioassays_all/data_bioassays_all.csv`) now records N, D = NA where the source prints the % but not
  the number tested (flag N_not_printed, column pct_printed). Those 18 rows show Tested and Dead as "not printed" and a
  third cell "Mortality (printed)"; flag "N not printed"; dataset tag `nimp` (filter chip "N not printed (4 Dec)").
- The 15 of them in the model get `imputed` (`N`, `D`, `pct`, `text`: the model's N = infer_sample_size(%) and dead =
  round(N x % / 100)), shown as a blue box, and `changes` entries for N and D (`old` = `old_model` = data_v6's value,
  `new` = "not printed (model: <value>, imputed)"); flag "N imputed in the model".
- Nash trial 12's two bioassays get `dropped` (the bioassay audit's reason and quote).
- Every row changed by this rebuild (the 18 rows, Nash trial 12's two) has `changed_at` = the build time in UTC (compared
  with the marks' `updated`) and `changed_label` (the same time in AWST, shown in "Changed after your review"); a dropped
  row without `changes` shows that warning too.
- New rows with N not printed (dual_w32 permethrin, deltamethrin) keep their 1 Dec ids (`BA-dual_w32-per-50-30`,
  `BA-dual_w32-del-50-35`), taken from the model data's `test_id`.
- `observations.csv` gives the model's (imputed) N and D for those rows.

Marked items changed by this rebuild: `BA-Nash_trial_8-per-50-22` and `BA-Nash_trial_8-del-50-5` (marked correct at
12:59 AWST; their page shows "Changed after your review"); paper `koudou2011` (status Reviewed) holds them.

## Digitised tests with no N (4 Dec 2026, third rebuild)

Republished 4 Dec 2026 14:47 AWST (version `1796366824-328d`); backup before `db_backup_2026-12-04c.json` (36 documents,
identical to the 13:31 backup), 36 unchanged documents after. The 18 digitised tests with no N printed or stated (Sanou
2026: dual_w30, dual_w31; Oruni 2024: dual_w28, Nov and May 2023) show Tested and Dead as not printed with the %
read from the figure ("Mortality (read from figure)"); the 15 in the model get the imputed box and change entries as
above. Their ids are unchanged (from the model data's test_id, or data_v5's decision key for the three May 2023 tests).
`changed_at` of every row changed on 4 Dec after 11:36 AWST is now this rebuild's time. No marked item changed.

## Full-text check (4 Dec 2026, fourth rebuild)

Republished 4 Dec 2026 15:58 AWST (version `1796371082-9b2b`); backup before: `db_backup_2026-12-04d.json` (55 documents:
47 obs, 1 groups, 7 papers; the 36 of the 14:50 backup unchanged, 19 added 15:14-15:22 AWST); all 55 unchanged after.
Every source was re-read in full (`bioassay_audit/fulltext_check_2026-12-04.csv`). Five rows changed content and carry
`fulltext` (a blue "Full-text check (4 Dec)" box, flag "full-text check 4 Dec", dataset tag `fulltext`, filter chip
"Full-text check (4 Dec)") and `changed_at` = this build: `BA-Nash_trial_24-del-50-50` (N not printed, model 100/100),
`BA-Nash_trial_12-per-100-96`, `BA-Nash_trial_12-del-100-100` (exclusion reason now from the Methods),
`BA-Nash_trial_16-per-100-10`, `BA-pbo_adeogun2012_NewBussa-per-140-106` (source now the paper; values unchanged). None
of them is marked. Rows changed by the earlier 4 Dec rebuilds now keep that rebuild's time (`V7_AT`, 06:46:43 UTC) rather
than each build's, so marks made since are not flagged.

## Nick's decisions and cited sources (4 Dec 2026, fifth rebuild)

Rows touched by Nick's decisions on the full-text check (bioassay_audit/fulltext_decisions/) get a `changes` entry (field
year, year_imputed, n, d24 or d72) or a `fulltext` box with the decision and its quote, the flag "Nick's decision 4 Dec",
dataset tag `fulltext` and `changed_at` = this build. Added rows (B45-B47, Q59-Q63, A52, A53, U77; the Adeogun 2012 and
Lupiro bioassays) are in new tables appended after each paper's existing ones (group ids `<paper>-g<k>` of existing tables
unchanged). The full-text check rows of the previous build keep that build's time (`FT_AT`, 07:56:53 UTC).

Rows whose values come from a paper other than the trial's own are listed under that source paper and cross-listed (`also`)
under the trial's paper, with `cited` (full citation, whether the trial's paper cites it, the citing sentence and its
location) and the flag "from a cited paper (not the trial's paper)" or "from another paper (not the trial's paper; not
cited by it)" (dataset tag `cited`). New paper entries: `oruni2024` (hosted PDF) and `djegbe2011` (no PDF: automated
download refused). The Nash trial 21 test moved from `pennetier2013-g2` (removed) to `djegbe2011-g1`; the dual_w28 tests
from `oruni2026-g1` to `oruni2024-g1`. Ids unchanged, so marks stay on the same rows.

## Hosted non-open PDFs (4 Dec 2026, sixth rebuild)

At Nick's request the page hosts every review-page paper and supplement in `~/Dropbox/github/ir_cube/data/raw/papers/`
(INDEX.csv), whatever the licence: the artifact is private to Nick. Papers newly hosted: mosha2008, ngufor2016stm,
guillet2001, camara2018, djokotagne2025, adeogun2012, allossogbe2017, nguessan2010, whopes2012, tungu2021veeralin (each
with `pdf_note`, its licence or access, shown as an 'Access' line); supplements (`supp_pdfs`): bayili2019, churcher2024 (2),
menze2020, nash2021, oruni2026, syme2023a. A line at the top of the page says it hosts non-open PDFs and must not be shared.
Local copies are in `review_artifact/pdf/` as `<paper_id>.pdf` / `<paper_id>_supp[_k].pdf` (gitignored; never commit
PDFs); `build/pdf_pages.py` reads that folder. Rows changed by the fifth rebuild keep its time (`D4_AT`, 08:47:32 UTC).
Before publishing, run `node --check` on the page's inline script.

## Hut outcomes and data_v7 (5 Dec 2026)

Republished 5 Dec 2026 14:24 AWST (version `1796451899-7da5`). Backup before: `db_backup_2026-12-05.json` (68 documents:
57 obs, 2 groups, 9 papers; also in `~/ir_cube_checks/2026-11-30_epi_impact/dual_ai/review_artifact/`); re-listed after
the publish: the same 68 documents, unchanged (same versions and times). No id added, removed or changed: 450 observations
(331 arms, 119 bioassays), 117 groups, 60 papers, group memberships unchanged; every marked obs, group and paper id is on
the page.

**Hut outcomes.** Input: `feeding/data/arms_outcomes.csv` (in this folder's parent, `analysis/hut_model/`; until 5 Dec read from the working folder, same file) (one row per data_v7 arm, 322; `arm_id` = page
id; definitions and flags in `feeding/NOTES.md`). A block in `build_data.py` ("hut outcomes (5 Dec 2026)") adds `out` to each
of the 322 arms (display only; model data unchanged): `source` (paper short name), `location`, `species`, `n_collected`,
`n_match` (vs data_v7 n), `hut_nights`, `nights_flag` (printed / derived_design / not_reported), `entry_pct`,
`deterrence_pct`, `fed_alive`, `fed_dead`, `fed`, `fed_den`, `fed_pct` (printed), `fed_flag` (count / derived_pct /
compilation / not_reported), `fed_includes_dead`, `bfi_pct`, `pp_pct`, `exited`, `exit_den`, `exit_pct` (printed),
`exit_flag` (as fed_flag, plus digitised), `exit_definition`, `d24_printed`, `d72_printed`, `mort_consistency`,
`quote_fed`, `quote_entry`, `quote_exit`, `notes`, and `any` (some outcome reported). The page shows, under the mortality
counts, a row "Hut outcomes (5 Dec)": Entered (collected), Hut-nights, Blood-fed (count, % of its denominator), Fed alive /
dead (where printed: 80 arms) and Exited, each with how it was obtained under it ("counts printed", "printed", "from printed
%", "from a compilation", "read from figure", "from the design"; the derived ones in orange); and a note "Hut outcomes:
source and quotes" (location, printed %s, fed-includes-dead, exit definition, quotes, mortality in that table against the
model, extractor's note). The 29 arms with nothing reported (Churcher 2024 unpublished rows, Nash trial 37) show one line
saying so. Flags added: "outcomes: n collected differs from model n" (6 arms: B43, Q56, P54, P55, U34, U35) and "outcomes:
mortality in that table differs" (8: A16, D15, G25, U52, A49, D47, Q48, U75). Dataset tag `hutout`, filter chip "Hut
outcomes (5 Dec)": 293 arms, 50 sources. Flags over the 322 arms: blood-fed count 245, derived_pct 34, compilation 12,
not_reported 31; exited count 201, derived_pct 47, compilation 11, digitised 2, not_reported 61; hut-nights printed 68,
derived_design 206, not_reported 48.

`data.json` has `out_at` / `out_label` (`OUT_AT` in the block, 06:24 UTC = 14:24 AWST, the publish): an arm with outcomes
whose `obs` mark is older shows "Hut outcomes added ..., after your mark. Tick again once you have checked them; your mark
is kept" (36 marked arms at the publish). This uses only the mark's `updated`; nothing is written to the database.

**data_v7.** Nothing to change: the page has shown `bioassay_audit/data_v7` since 4 Dec (second rebuild), and data_v7 is
unchanged since then (last commit 4 Dec 16:55 AWST); share_v1's `_v7` fits read the same folder (`share_v1/fit_data.R`).
The build's assertions (every data_v7 arm and bioassay on the page, every outcome row an arm in data_v7) pass.

## Resistance markers (5 Dec 2026)

Republished 5 Dec 2026 20:54 AWST (version `1796475267-23b7`, over `1796451899-7da5`). Backup before:
`db_backup_2026-12-05b.json` (68 documents: 57 obs, 2 groups, 9 papers; identical to `db_backup_2026-12-05.json`);
re-listed after the publish: the same 68 documents, unchanged (same versions and times).

**Added, nothing changed.** Input: `bioassay_audit/data_v7/markers.csv` (built by `bioassay_audit/build_markers.py`;
columns and the `sample_selection` values in data_v7/README.txt "Resistance markers (5 Dec 2026)"): allele frequencies of
resistance markers reported in the papers, random samples and samples selected by exposure or outcome; context only, no
fit reads it. A block in `build_data.py` ("resistance markers (5 Dec 2026)") adds each row as an observation of kind
`marker`, id = `marker_id` (`GM-<paper_id>-<k>`, stable; cannot collide with arm, bioassay or group ids), in up to two
new groups appended after the paper's existing groups and "also" groups: "Resistance markers (5 Dec): random samples"
(`sample_selection` random_adult / random_larvae) and "Resistance markers (5 Dec): samples selected by exposure or
outcome"; each takes the next free `<paper_id>-g<k>`. 220 rows, 12 papers, 14 new groups: corbel2010-g3, ketoh2018-g3,
ngufor2014a-g3 (random) and -g4, ngufor2014b-g3, toe2018-g4, oruni2024-g2, sanou2026-g4, tchouakui2023-g2,
djokotagne2025-g2 (random) and -g3, adeogun2012-g3, menze2020-g2, menze2018-g2. None of these ids had a database document.
Counts now: 670 observations (331 arms, 119 bioassays, 220 markers), 131 groups, 60 papers; existing observations and
groups byte-identical in `data.json` (checked against the 14:24 build). Fields of a marker observation: `marker`,
`allele`, `marker_class`, `freq`, `freq_printed`, `freq_how`, `n_genotyped`, `genotypes`, `sample_selection`,
`sample_type`, `exposure`, `arm_id`, `outcome_group`, `exp_n`, `exp_dead`, `exp_pct`, `exp_src`, `in_pooled_row`,
`species`, `site`, `site_trials`, `year` (collection year as printed), `trial` (the paper's trials), `where`, `quote`,
`note`, `flags`. The page (`markerCard` in page.html) shows the marker and allele, how the sample was selected, the
allele frequency (and how obtained), number genotyped, the exposure's total/dead for selected samples, then quote,
genotypes, sample, exposure, outcome, where the totals come from; same Correct / Incorrect / comment controls. Dataset
tag `markers`, filter chip "Resistance markers (5 Dec)" (12 papers). `observations.csv` rows of kind `marker`:
`product_or_insecticide` = marker, `n` = number genotyped, the rest empty. Papers already marked Reviewed that gained
marker rows: corbel2010, ketoh2018, ngufor2014a (status left as Nick set it). Render check: page loaded in jsdom
(scratchpad), papers opened, marker cards drawn, no script errors; `node --check` on the inline script passes.

## Rebuilding

    (cd analysis/hut_model/bioassay_audit && python3 -I build_markers.py)   # data_v7/markers.csv (5 Dec), if the marker extraction changed
    python3 ../untreated/build/build_untreated.py   # untreated/data_untreated_arms.csv, data_aged_arms.csv (if the checks changed)
    # build_data.py runs from the repository root (its data paths are relative to it):
    python3 analysis/hut_model/review_artifact/build/build_data.py   # src/data.json, src/observations.csv from joint_v3, untreated/, the extraction files, bioassay_audit/data_v7 and feeding/data/arms_outcomes.csv
    python3 build/assemble.py     # eht-review.html

Then copy `eht-review.html` (as `index.html`; plus `pdf/` or `digitised/` files only if they changed) into the scratchpad
and republish the same artifact URL with publish_files (patch mode keeps the other files). `digitised/camara2018_Fig3.jpg`
is kept locally in `review_artifact/digitised/` (from `time_points/lit/camara2018/epmc/parasite-25-42-fig3.jpg`). Republishing the page keeps the database and the hosted PDFs. Changing an observation id
orphans its marks, so keep ids stable when the data change.

Guide text for the untreated and field-aged rows is in `build/papers_spec.py` (`EXTRA`, `AGED_TABLE`, at the end).

Other build scripts: `build/epmc_meta.py` (Europe PMC metadata), `build/fetch_pdfs.py` (open-access PDFs from
the publishers), `build/supp_links.py` (supplement links from the JATS XML), `build/pdf_pages.py` (PDF page of
each table caption, for the page-jump buttons).
