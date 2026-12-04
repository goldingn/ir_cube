nearby_duplicates.csv: IR cube bioassays that come from the trials' own bioassay papers (3 Dec 2026)
DATA ONLY: nothing was changed in data_v7, joint_v4_nearby/nearby/ or own_match_decisions.csv.

HOW
  All 11,365 IR cube modelled pyrethroid bioassays (joint_v4_nearby/ircube_pyrethroid_bioassays_raw.rds; rid = row
  number, the rid of nearby/records.csv), no distance or year filter, against the 39 own-bioassay papers (audit.csv
  paper_ids, incl. Mosha 2008, plus Djegbe 2011, the source Pennetier 2013 cites):
    1. DOI (bioassay_citations.csv, or a DOI in the record's citation/link) or title prefix;
    2. first author + year from the record's study field;
    3. records whose study is an institution, personal communication or unresolvable (no DOI/PMID/title, or no
       author-year): same country, same insecticide, same N and D within 2 of any own row (current or test_id values).
  Each hit classified by hand (nearby_sweep/classify.py holds every decision and its evidence):
    copy = the same test as an own row; same paper, same population, other test; same paper, other population;
    different study; not this paper (route false positive).
  Nearby status uses the chosen rule (nearby_v2: nearest located site within 25 km, kept if within 3 years of a hut
  population at that site).
  Scripts: nearby_sweep/sweep.py (candidates.csv), nearby_sweep/classify.py (writes nearby_duplicates.csv).

COLUMNS
  rid, database, record_id, study, ircube_site, country, year, insecticide, N (tested), D (dead at 24 h): the IR cube row.
  own_paper, route (doi / title / author_year / counts), classification, own_row (the own test or population), evidence.
  nearest_site, km (distance to it), nearby_status (in records.csv / removed in build_nearby / beyond 200 km of every
  site), prior_decision (own_matches.csv), in_nearby_25km_3y (TRUE = in the set the model uses), change.

RESULT: 129 hits on 126 records
  copy 43, same paper same population other test 11, same paper other population 15, different study 58, not this
  paper 2. 38 of the copies were already removed by build_nearby; 5 copies are still in records.csv.

WHAT WOULD CHANGE IN THE 25 km ±3 y SET
  1. Remove (escaped copy): rid 3863, Corbel 2010 Malanville deltamethrin 100/85, IR cube year 2005 = Nash trial 4's own
     test (tested just before the 2008 trial). Escaped because its year is 3 off the population year.
  2. Decide (same paper and population as a trial's own test, currently attached):
     - Malanville (Nash 4, Nash 21), Djegbe 2011: permethrin 2009 100/86, 100/88, 2010 100/29; deltamethrin 2009 100/69,
       100/86, 2010 100/40 (rids 9250, 9251, 9229, 9239, 9249, 9232). Nash 21's own permethrin is Djegbe's Malanville
       2010 value as cited by Pennetier 2013 (22%); rid 9229 (2010, 29%) is either the other 2010 round or the same test
       read differently from Djegbe's figures.
     - New Bussa (pbo_adeogun2012), Adeogun 2012: deltamethrin 118/118 (9857) and 132/105 (9879) attached; permethrin
       102/102 (9858) already removed by the same-paper rule. Paper not obtained.
  3. Consequence of data_v7 (Mosha 2008 own rows dropped): build_nearby removed rids 518, 519 (Mosha 2008 Mabogini 2005
     permethrin 100/96, deltamethrin 100/100: the hut-survivor tests) and 10200 (Mosha 2008a chlorfenapyr paper,
     Mabogini 2006 deltamethrin 100/100) only because they matched the own rows. Rebuilt on data_v7 they would return
     and attach to Mabogini (Nash trial 12). 518/519 are the conditioned tests and must stay out; 10200's tested
     mosquitoes are unverified (paper paywalled).

COPIES STILL IN records.csv BUT OUTSIDE 25 km ±3 y (no change to the model in use; they enter other ranges)
  4663 Oumbouke 2019a M'be 2014 alpha-cypermethrin 104/33 (= dual_w1; IR cube point 114 km from M'be);
  4696 Koudou 2011 Yaokoffikro 2009 permethrin 80/35 (= Nash 8; Yaokoffikro is not a located site);
  10281/10282 Kweka 2017 Lower Moshi deltamethrin/permethrin 100/29 (= Nash 9's earlier values; IR cube year 2017 is
  the publication year, so 4 y off).

NOT DUPLICATES
  Count-only matches (53) are other places and years (PMI, VectorBase, WHO reports, mostly common values such as
  100/100). Author-year hits from other papers: Ngufor 2016 chlorfenapyr IRS (Cove 2015), Ngufor 2017b (Cove 2013),
  Kweka 2017a (Mwera), Oruni 2024 Wellcome colony paper (Busia), Mosha 2008a (above). Menze 2018's IR cube rows are its
  An. gambiae s.s. tests (own rows are An. funestus) and lie 106 km from the Mibellon site point.
