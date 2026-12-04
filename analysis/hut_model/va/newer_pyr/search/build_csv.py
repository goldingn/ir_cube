# Build the list of qualifying trials (one row per trial) from the checked verdicts
import csv
B = "BORDERLINE bioassay: "
rows = [
# first_author, pub_year, doi, country, site, trial_years, pyrethroid_only_products, pyrrole, in_A2, notes
("Hougard", 2003, "10.1079/BER2003261", "Cote d'Ivoire", "M'be", "not stated", "bifenthrin 50 mg/m2 CTN (unwashed)", False, "TRUE", "Nash A2 trial 68. WHO tube bifenthrin 0.25%, wild An. gambiae, 96% (n=103)"),
("Hougard", 2003, "10.1079/BER2003261", "Cote d'Ivoire", "Yaokoffikro", "not stated", "bifenthrin 50 mg/m2 CTN (unwashed)", False, "TRUE", "Nash A2 trial 69. WHO tube bifenthrin 0.25%, 79% (n=104)"),
("N'Guessan", 2007, "10.3201/eid1302.060631", "Benin", "Ladji", "2005 (Apr-Jun)", "lambdacyhalothrin 18 mg/m2 CTN (holed)", False, "FALSE", B+"WHO kit lambdacyhalothrin 0.05% exposure-time series, LT50 only (no mortality at standard exposure). Paper is in A2 (trial 26) but only its Malanville trial"),
("Djenontin", 2010, "10.4269/ajtmh.2010.10-0012", "Burkina Faso", "Vallee du Kou (VK7)", "2008 (Oct-Dec)", "PermaNet 2.0", False, "FALSE", B+"one line in site description: deltamethrin 0.05% 24% mortality (Dabire, unpublished data); no method, n or date"),
("N'Guessan", 2014, "10.1371/journal.pone.0087710", "Benin", "Akron (Porto Novo)", "2010 (Apr-Jun)", "alphacypermethrin 25 mg/m2 CTN (holed)", True, "FALSE", "WHO kit alphacypermethrin, larvae-reared An. gambiae near site, 20%"),
("Ngufor", 2014, "10.1371/journal.pone.0093603", "Benin", "Akron (Porto Novo)", "not stated", "Olyset Net (holed)", False, "TRUE", "Nash A2 trial 31. "+B+"WHO kit permethrin 0.75% exposure-time series, LT50 only (19.5 min)"),
("Camara", 2018, "10.1051/parasite/2018042", "Cote d'Ivoire", "M'be", "not stated", "Interceptor (unwashed, 20x washed)", True, "TRUE", "Nash A2 trial 7. "+B+"CDC bottle alpha-cypermethrin dose-response, LC50 only (no diagnostic-dose mortality)"),
("Oumbouke", 2019, "10.1371/journal.pone.0215074", "Cote d'Ivoire", "M'be", "2014 (Oct-Nov)", "MiraNet, MAGNet (unwashed, 20x washed)", False, "TRUE", "matches Nash A2 trial 49 (WHOPES MiraNet report, M'be; same arms); WHO tube alpha-cypermethrin 0.05% 32% (n=104)"),
("Oumbouke", 2019, "10.1186/s13071-019-3796-x", "Cote d'Ivoire", "M'be", "2014 (Jun-Jul)", "MAGNet (unwashed, 20x washed)", False, "TRUE", "matches Nash A2 trial 44 (WHOPES Veeralin report, M'be; same arms); WHO tube alpha-cypermethrin 0.05% 68% (n=108)"),
("Kweka", 2019, "10.1186/s12936-019-2973-x", "Tanzania", "Zeneti (Muheza)", "not stated", "MAGNet, DuraNet (unwashed, 20x washed); Interceptor (unwashed)", False, "FALSE", "WHO tube permethrin 0.75%: An. funestus 44%, An. gambiae s.l. 27%; identical values to Tungu 2021 Veeralin - possibly same period at the same station"),
("Bayili", 2019, "10.1371/journal.pone.0226191", "Burkina Faso", "Vallee du Kou", "2016 (Aug-Oct)", "DawaPlus 2.0 (unwashed, 20x washed)", False, "TRUE", "matches Nash A2 trial 42 (WHOPES DawaPlus report, VK); WHO tube permethrin 7%, deltamethrin 6%"),
("Hughes", 2020, "10.1186/s13071-019-3872-2", "Burkina Faso", "Tengrela", "2016 (Oct)", "PermaNet 2.0 (unwashed)", False, "FALSE", "wild-entry run (10 nights; PN2 vs untreated); WHO tube deltamethrin 0.05% 2.0% (n=149) + intensity; the paper's release runs excluded"),
("Hughes", 2020, "10.1186/s13071-019-3872-2", "Burkina Faso", "Tengrela", "2017 (Jul)", "PermaNet 2.0 (unwashed)", False, "FALSE", "second wild-entry run (12 nights); same bioassay"),
("Ngufor", 2020, "10.1038/s41598-020-69109-5", "Benin", "Cove", "2017-2018 (Nov-Feb)", "DuraNet (unwashed, 20x washed)", False, "FALSE", B+"WHO tubes during trial reported only as '>90% survival to all pyrethroids', no n or per-insecticide values"),
("Syme", 2021, "10.1371/journal.pone.0245804", "Benin", "Cove", "2018 (Jul-Oct)", "DuraNet (unwashed; alone and with IRS)", False, "FALSE", "WHO tube alpha-cypermethrin 11%, permethrin 20%; chlorfenapyr only as IRS"),
("Tungu", 2021, "10.1016/j.crpvbd.2021.100030", "Tanzania", "Zeneti (Muheza)", "not stated", "DuraNet (unwashed)", False, "FALSE", "Veeralin trial (not Nash A1's Moore 2016 Ifakara trial); WHO tube permethrin 0.75% An. funestus 44%, An. gambiae 27% (same values as Kweka 2019)"),
("Ngufor", 2022, "10.1186/s12936-022-04041-9", "Benin", "Cove", "2017 (Feb-Apr)", "Olyset Net (unwashed, 20x washed)", False, "FALSE", "WHO tube permethrin, deltamethrin, alpha-cypermethrin; probably Churcher 2024's unpublished 'Ngufor Cove Olyset Plus' trial (their Database A trial 37)"),
("Kibondo", 2022, "10.1186/s13071-022-05207-9", "Tanzania", "Lupiro (Ulanga)", "2021 (Feb-Mar)", "Interceptor (unwashed, 20x washed)", True, "FALSE", "Ifakara huts. "+B+"site figure 57% mortality at 1x discriminating concentration alpha-cypermethrin (Nov 2020); test type and n not stated"),
("Azizi", 2022, "10.1186/s12936-022-04208-4", "Tanzania", "Pasua (Lower Moshi)", "2019 (Jun-Aug)", "Interceptor, SafeNet, SafeNet NF (unwashed, 20x washed)", False, "FALSE", "cow-baited huts; CDC bottle alpha-cypermethrin 1x 35%, 5x 82%"),
("Syme", 2023, "10.1038/s41598-023-39140-3", "Benin", "Cove", "2020-2021 (Nov-Jan)", "PermaNet 2.0 (unwashed, 20x washed)", True, "FALSE", "WHO bottle deltamethrin DC 28% + 2-10x"),
("Syme", 2023, "10.1186/s12936-023-04648-6", "Benin", "Cove", "2021-2022 (Oct-Mar; trial 1)", "Interceptor (unwashed; single and double net)", True, "FALSE", "bottle alpha-cypermethrin 17%, WHO tube deltamethrin 10% + intensity; the paper's trial 2 has no pyrethroid-only arm"),
("Sovegnon", 2024, "10.1186/s13071-024-06372-9", "Benin", "Za-Kpota", "2021 (Jul-Aug; trial 1)", "Interceptor (new; 2-year field-aged)", True, "FALSE", "WHO tube alpha-cypermethrin, deltamethrin, permethrin, F0 Za-Kpota 2021"),
("Sovegnon", 2024, "10.1186/s13071-024-06372-9", "Benin", "Za-Kpota", "2021 (Sep-Nov; trial 2)", "PermaNet 2.0 (unwashed)", True, "FALSE", "separate rotation and control; same bioassays"),
("Odufuwa", 2024, "10.1186/s12936-024-05130-7", "Tanzania", "Lupiro (Ulanga)", "2020 (Sep-Oct)", "PermaNet 2.0 (unwashed, 20x washed)", False, "FALSE", "Ifakara huts; WHO tube permethrin 16%, deltamethrin 48%, alpha-cypermethrin 22% (Additional file 2)"),
("Agbevo", 2024, "10.1186/s12936-024-05199-0", "Benin", "Cove", "2021 (May-Sep; 12-month round)", "Interceptor (new; 12 months household use)", True, "FALSE", "WHO tube alpha-cypermethrin/deltamethrin 1x/5x/10x each year"),
("Agbevo", 2024, "10.1186/s12936-024-05199-0", "Benin", "Cove", "2022 (Apr-Jun; 24-month round)", "Interceptor (new; 24 months household use)", True, "FALSE", "separate hut trial per withdrawal round"),
("Agbevo", 2024, "10.1186/s12936-024-05199-0", "Benin", "Cove", "2023 (May-Jul; 36-month round)", "Interceptor (new; 36 months household use)", True, "FALSE", "same site and months as Syme 2025 (possible overlap)"),
("Martin", 2024, "10.1371/journal.pgph.0002586", "Tanzania", "Welamasonga (Misungwi)", "2020 (12-month round)", "Interceptor (new; 12 months field use)", True, "FALSE", "CDC bottle alpha-cypermethrin and permethrin, diagnostic + intensity, each year; preprint 2023"),
("Martin", 2024, "10.1371/journal.pgph.0002586", "Tanzania", "Welamasonga (Misungwi)", "2021 (24-month round)", "Interceptor (new; 24 months field use)", True, "FALSE", "series of 3 EHTs, one per year"),
("Martin", 2024, "10.1371/journal.pgph.0002586", "Tanzania", "Welamasonga (Misungwi)", "2022 (36-month round)", "Interceptor (new; 36 months field use)", True, "FALSE", "series of 3 EHTs, one per year"),
("Machange", 2024, "10.3389/fmala.2024.1507392", "Tanzania", "Lupiro (Ulanga)", "2022 (Mar-Apr)", "Royal Sentry 2.0 (unwashed, 20x washed)", False, "FALSE", "Frontiers in Malaria (not found by Europe PMC search); Ifakara huts; WHO tube on wild Lupiro An. arabiensis, <25% mortality to pyrethroids"),
("Tungu", 2024, "10.21203/rs.3.rs-4806124/v1", "Tanzania", "Zeneti (Muheza)", "2008", "DuraNet (unwashed, 20x washed)", False, "FALSE", "preprint (journal 10.1186/s13071-026-07294-4, 2026); comparator arm of a WHOPES trial; "+B+"pooled statement that 2006-2010 WHO tube tests gave 100% mortality"),
("Tungu", 2024, "10.21203/rs.3.rs-4806124/v1", "Tanzania", "Zeneti (Muheza)", "2010", "Olyset Net (unwashed, 20x washed)", False, "TRUE", "probably Nash A2 trial 55 (WHOPES Olyset Plus report: Olyset Net + permethrin CTN), unconfirmed; "+B+"pooled 2006-2010 statement, 100%"),
("Tungu", 2024, "10.21203/rs.3.rs-4806124/v1", "Tanzania", "Zeneti (Muheza)", "2013", "Olyset Net (unwashed)", False, "FALSE", "WHO tube deltamethrin 0.05% 73% (2013); the three 2013 rows may be arms of fewer trials"),
("Tungu", 2024, "10.21203/rs.3.rs-4806124/v1", "Tanzania", "Zeneti (Muheza)", "2013", "Interceptor (unwashed)", False, "unknown", "WHO tube deltamethrin 73% (2013); could be Nash A2 trial 41 (WHOPES IG2 report)"),
("Tungu", 2024, "10.21203/rs.3.rs-4806124/v1", "Tanzania", "Zeneti (Muheza)", "2013", "PermaNet 2.0 (unwashed, 20x washed)", False, "TRUE", "probably Nash A2 trial 54 (WHOPES Yahe report: PN2 + deltamethrin CTN), unconfirmed; WHO tube deltamethrin 73%"),
("Tungu", 2024, "10.21203/rs.3.rs-4806124/v1", "Tanzania", "Zeneti (Muheza)", "2014", "PermaNet 2.0 (unwashed, 20x washed)", False, "TRUE", "probably Nash A2 trial 52 (WHOPES Panda Net 2.0 report: PN2 + deltamethrin CTN), unconfirmed; WHO tube deltamethrin 71.1%"),
("Tungu", 2024, "10.21203/rs.3.rs-4806124/v1", "Tanzania", "Zeneti (Muheza)", "2015", "Olyset Net (unwashed)", False, "FALSE", "WHO tube deltamethrin 61%, permethrin 45%, alpha-cypermethrin 50% (2015)"),
("Tungu", 2024, "10.21203/rs.3.rs-4806124/v1", "Tanzania", "Zeneti (Muheza)", "2017", "Interceptor (unwashed, 20x washed)", False, "unknown", "WHO tube permethrin (Fig. 1 trend); not the IG2 trials of Nash A1 26/35 (2015-2016)"),
("Assenga", 2025, "10.3389/fmala.2025.1540884", "Cote d'Ivoire", "M'be", "c. 2023", "MAGNet (unwashed, 20x washed)", True, "FALSE", "PRONet Duo (bifenthrin + chlorfenapyr) and IG2 arms; WHO tube deltamethrin/alpha-cypermethrin 1x/5x/10x, Jun 2023 (Suppl. Table S1)"),
("Assenga", 2025, "10.3389/fmala.2025.1540884", "Tanzania", "Lupiro (Ulanga)", "c. 2023-2024", "MAGNet (unwashed, 20x washed)", True, "FALSE", "Ifakara huts; WHO tube alpha-cypermethrin 12%, Feb 2024 (Suppl. Table S2)"),
("Nounagnon", 2025, "10.1186/s13071-025-07038-w", "Benin", "Cove", "2022 (Feb-Apr)", "Royal Sentry 2.0 (unwashed, 20x washed)", False, "FALSE", "WHO tube alpha-cypermethrin 4%, permethrin 2.1%"),
("Syme", 2025, "10.1186/s13071-025-06743-w", "Benin", "Cove", "2023 (May-Jul)", "Interceptor (new unwashed, 20x washed, 3-year field-aged)", True, "FALSE", "WHO tube 1x/5x/10x; possibly overlaps Agbevo 2024 36-month round (same site/months, different counts: field-aged Interceptor n=706 vs 599)"),
("Matowo", 2025, "10.20944/preprints202509.2449.v1", "Tanzania", "Pasua (Lower Moshi)", "not stated", "Interceptor (unwashed, 20x washed)", False, "FALSE", "preprint (journal 10.3390/tropicalmed11010026, 2026); cow-baited huts; WHO tube alpha-cypermethrin 38%"),
("Agbevo", 2025, "10.21203/rs.3.rs-6848690/v1", "Benin", "Cove", "2018-2019 (Sep-Mar)", "DuraNet (unwashed, 20x washed)", False, "FALSE", "preprint (journal 10.1186/s12936-026-06039-z, 2026); WHO tube permethrin 0.75%, alpha-cypermethrin 0.05%, F1 at each site"),
("Agbevo", 2025, "10.21203/rs.3.rs-6848690/v1", "Cameroon", "Mibellon", "2018-2019 (Sep-Mar)", "DuraNet (unwashed, 20x washed)", False, "FALSE", "An. funestus; WHO tube permethrin, alpha-cypermethrin"),
("Agbevo", 2025, "10.21203/rs.3.rs-6848690/v1", "Cote d'Ivoire", "M'be", "2018-2019 (Sep-Mar)", "DuraNet (unwashed, 20x washed)", False, "FALSE", "WHO tube permethrin, alpha-cypermethrin"),
]
out = "newer_pyrethroid_only_ehts.csv"
with open(out, "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["first_author","pub_year","doi","country","site","trial_years","pyrethroid_only_products","has_pyrethroid_pyrrole_arm","bioassay_reported","in_nash_A2","notes"])
    for r in rows:
        w.writerow([r[0], r[1], r[2], r[3], r[4], r[5], r[6], "TRUE" if r[7] else "FALSE", "TRUE", r[8], r[9]])
n = len(rows); papers = len(set(r[2] for r in rows))
bl = [r for r in rows if "BORDERLINE" in r[9]]
print("trials", n, "papers", papers, "pyrrole trials", sum(r[7] for r in rows), "pyrrole papers", len(set(r[2] for r in rows if r[7])))
print("in A2 TRUE trials", sum(r[8]=="TRUE" for r in rows), "papers", len(set(r[2] for r in rows if r[8]=="TRUE")), "unknown", sum(r[8]=="unknown" for r in rows))
print("borderline trials", len(bl), "papers", len(set(r[2] for r in bl)))
s = [r for r in rows if "BORDERLINE" not in r[9]]
print("strict trials", len(s), "papers", len(set(r[2] for r in s)), "pyrrole", sum(r[7] for r in s), "A2 TRUE", sum(r[8]=="TRUE" for r in s))
print("published 2017+ trials", sum(r[1]>=2017 for r in rows), "pre-2017", sum(r[1]<2017 for r in rows))
