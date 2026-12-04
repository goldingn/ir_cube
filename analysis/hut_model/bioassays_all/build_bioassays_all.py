# Builds data_bioassays_all.csv and not_used.csv (1 Dec 2026). DATA ONLY: nothing is fitted.
# Every row below was located by hand in its source (paths in NOTES.txt). Dead counts derived from a printed % and a
# printed N use round half up (the convention of the existing rows, e.g. 57% x 99 = 56.43 -> 56).
# Where the source prints a % but not the number tested (or only a range, e.g. '4 replicates of 20-25'), N and D are NA,
# the % is kept in pct_printed and the row is flagged N_not_printed (Nick, 4 Dec 2026): the number tested is imputed
# later, in the model data (bioassay_audit/impute_n.R, with the IR cube's infer_sample_size()), not here.
# Run: python3 build_bioassays_all.py   (reads ../joint_v4/bioassays.csv and ../joint_v4/trials.csv, writes here)
import csv
import os
from collections import Counter, defaultdict
from decimal import Decimal, ROUND_HALF_UP

HERE = os.path.dirname(os.path.abspath(__file__))
V4 = os.path.join(HERE, "..", "joint_v4")


def dead(n, pct):
    """Dead count from a printed % mortality and N, rounded half up."""
    return int((Decimal(n) * Decimal(str(pct)) / Decimal(100)).quantize(Decimal("1"), rounding=ROUND_HALF_UP))


ROWS = []


def row(trial, ins, N, D, species, period, conc, test, paper_id, src, exact, existing=None, meets=True, flags="", notes="", pct=None):
    """existing = (insecticide, N, D) of the joint_v4/bioassays.csv row this test is, or None for a new row.
    pct = the printed % mortality (string, as printed) of a row whose N is not printed (N, D = None)."""
    assert (pct is not None) == ("N_not_printed" in flags) == (N is None and pct is not None), (trial, ins)
    ROWS.append(dict(trial=trial, insecticide=ins, N=N, D=D, pct_printed=pct, species=species, period=period, concentration=conc,
                     test=test, paper_id=paper_id, counts_source=src, counts_exact=exact, existing_key=existing,
                     meets_rules=meets, flags=flags, notes=notes))


NOT_USED = []


def nu(trial, paper_id, description, location, reason):
    NOT_USED.append(dict(trial=trial, paper_id=paper_id, description=description, location=location, reason=reason))


# ============================================================================ Churcher's 51 rows (Nash trials)
# ---- Nash trial 3: Asale 2014, Gilgel-Gibe (Asendabo), Aug-Nov 2011, An. arabiensis
SP = "An. arabiensis (F0 adults reared from larvae collected around Osso Bille village, Asendabo)"
PER = "not printed; study period Aug-Nov 2011"
row("Nash trial 3", "deltamethrin", 80, 15, SP, PER, "0.05%", "WHO tube", "asale2014",
    "Table 1, row 'Deltamethrin (0.05%)', columns 'An. arabiensis tested: No. tested / No. dead'", True,
    ("deltamethrin", 80, 15), notes="18.75%; control 0/40. Methods: 4 x 20 per insecticide, mortality at 24 h.")
row("Nash trial 3", "lambda-cyhalothrin", 80, 29, SP, PER, "0.05%", "WHO tube", "asale2014",
    "Table 1, row 'Lambdacylothrin (0.05%)', columns 'An. arabiensis tested: No. tested / No. dead'", True,
    flags="new_pyrethroid", notes="36.25%; control 0/40. The reviewer's example (missing from the current data).")

# ---- Nash trials 4, 5, 6: Corbel 2010 (deltamethrin only)
CORBEL_SRC = ("Table 1, column 'Mortality % **' (footnote ** = deltamethrin 0.05%), row '{}'; Results 'Vector population and "
              "pyrethroid resistance'; N = Methods 'Four batches of 25 unfed females' (100)")
for tr, site, pct, sp, per in [
        ("Nash trial 4", "Malanville (Benin)", 85, "An. gambiae s.l. (95% An. gambiae s.s. M form)", "just prior to the trial (trial Jul-Sep 2008)"),
        ("Nash trial 5", "Vallee du kou (Burkina Faso)", 23, "An. gambiae s.s. (S and M forms)", "just prior to the trial (trial Sep-Nov 2007)"),
        ("Nash trial 6", "Pitoa (Cameroon)", 70, "An. gambiae s.l. (95% An. arabiensis)", "just prior to the trial (trial Jul-Sep 2008)")]:
    row(tr, "deltamethrin", 100, dead(100, pct), sp, per, "0.05%", "WHO tube", "corbel2010", CORBEL_SRC.format(site), False,
        ("deltamethrin", 100, dead(100, pct)), flags="derived_D;N_from_methods",
        notes=f"{pct}% printed; dead = {pct}% x 100. Only deltamethrin was tested. Churcher 2016 source data 2 has the same 100/{dead(100, pct)}.")
nu("Nash trial 6", "corbel2010", "permethrin 0.75%, 84/100 (Nash 2021 Database A1 trial 6, the row with Net = NA, not the PermaNet 2.0 row)",
   "Nash 2021 Database A1 (mmc2.xlsx) sheet 'Data', Trial_code 6",
   "not in Corbel 2010, which prints only deltamethrin results; source unknown, so it cannot be checked")

# ---- Nash trial 7: Ketoh 2018, Kolokope 2013
SP = "An. gambiae s.l. (adults reared from larvae collected around the village)"
PER = "not printed; trial Jun-Dec 2013"
for ins, n, pct, lab in [("permethrin", 80, 7.5, "Permethrin 0.75%"), ("deltamethrin", 74, 14.8, "Deltamethrin 0.05%"),
                         ("lambda-cyhalothrin", 85, 1.2, "Lambdacyhalothrin 0.05%")]:
    row("Nash trial 7", ins, n, dead(n, pct), SP, PER, lab.split()[-1], "WHO tube", "ketoh2018",
        f"Table 1, row '{lab}', columns 'N' and 'Mortality 24hrs (%)'", False, (ins, n, dead(n, pct)), flags="derived_D",
        notes=f"{pct}% printed; dead = round({pct}% x {n}).")
nu("Nash trial 7", "ketoh2018", "PBO 5% + deltamethrin 0.05%: 87 tested, 100% (24 h)", "Table 1, row 'PBO 5% + Deltamethrin 0.05%'", "synergist pre-exposure")
nu("Nash trial 7", "ketoh2018", "PBO 5% + permethrin 0.75%: 83 tested, 92.8% (24 h)", "Table 1, row 'PBO 5% + Permethrin 0.75%'", "synergist pre-exposure")

# ---- Nash trial 8: Koudou 2011, Yaokoffikro, Apr-Jul 2009
SP = "An. gambiae s.s. (3-5 day old F0 females reared from larval collections)"
PER = "not printed; trial Apr-Jul 2009"
SRC = ("Results 'Mean KD and mortality rates against pyrethroid-resistant wild caught An. gambiae s.s': 'DDT, deltamethrin and "
       "permethrin (2.9%, 10.6% and 43.9% mortality, respectively)'")
for ins, pct, conc in [("permethrin", "43.9", "0.75%"), ("deltamethrin", "10.6", "0.05%")]:
    row("Nash trial 8", ins, None, None, SP, PER, conc, "WHO tube", "koudou2011", SRC, False, (ins, 50, dead(50, pct)),  # existing: joint_v4 row (Nash N = 50)
        flags="N_not_printed;N_range_stated", pct=pct,
        notes=f"{pct}% printed; N not printed (Methods: batches of 20-25, at least four replicates, i.e. >= 80), so N and D are NA. "
              "The Discussion attributes the 43.9% to deltamethrin; the Results sentence is unambiguous. Churcher 2016 source data 2 "
              "has deltamethrin 100/11 for this trial.")

# ---- Nash trial 9: Kweka 2017, Lower Moshi (Mabogini); no trial dates printed
SP = "An. gambiae s.l. (wild-caught adult females; PCR: An. arabiensis)"
PER = "not printed (no trial dates; Nash's 2013 is an estimate)"
row("Nash trial 9", "permethrin", None, None, SP, PER, "0.75%", "WHO tube", "kweka2017",
    "Results 'Permethrin-susceptibility test using wild and laboratory-reared mosquito populations': mortality 29.0% (survival 71.0%)",
    False, ("permethrin", 100, 29), flags="N_not_printed", pct="29.0",
    notes="29.0% printed; N not printed anywhere in the paper, so N and D are NA; existing N = 100 is Nash's (Bioassay_N_known = 1).")
row("Nash trial 9", "deltamethrin", None, None, SP, PER, "0.05%", "WHO tube", "kweka2017",
    "Results 'Deltamethrin-susceptibility test using wild and laboratory-reared mosquito populations': mortality 28.8% (survival 71.2%)",
    False, ("deltamethrin", 100, 29), flags="N_not_printed", pct="28.8",
    notes="28.8% printed; N not printed anywhere in the paper, so N and D are NA; existing N = 100 and dead 29 are Nash's (29% of 100).")

# ---- Nash trial 10: Malima 2013, Zeneti, May-Aug 2006 (two species, one test each)
SRC = "Results 'Insecticide susceptibility' (Phase II): 'An gambiae (100% mortality, N=351) and An funestus (100% mortality, N=401)'"
PER = "during the trial (May-Aug 2006)"
row("Nash trial 10", "alpha-cypermethrin", 351, 351, "An. gambiae (s.s.; wild adults)", PER, "0.05%", "WHO tube", "malima2013", SRC, True,
    ("alpha-cypermethrin", 351, 351), notes="100% of N printed, so D = N exactly.")
row("Nash trial 10", "alpha-cypermethrin", 401, 401, "An. funestus (wild adults)", PER, "0.05%", "WHO tube", "malima2013", SRC, True,
    ("alpha-cypermethrin", 401, 401), notes="100% of N printed, so D = N exactly.")

# ---- Nash trial 11: Malima 2008, Zeneti, 20 Jun - 3 Sep 2005 (two species x two pyrethroids)
PER = "not printed; trial 20 Jun - 3 Sep 2005"
for sp, ins, n, lab in [("An. gambiae (s.s.)", "permethrin", 164, "Permethrin 0.75%"), ("An. gambiae (s.s.)", "deltamethrin", 166, "Deltamethrin 0.05%"),
                        ("An. funestus", "permethrin", 229, "Permethrin 0.75%"), ("An. funestus", "deltamethrin", 104, "Deltamethrin 0.05%")]:
    row("Nash trial 11", ins, n, n, sp + " (adults collected from the experimental hut site)", PER, lab.split()[-1], "WHO tube", "malima2008",
        f"Table 1, block '{sp.split(' (')[0]}', row '{lab}', columns 'No. of mosquitoes tested (n)' and '24 h Mortality' (100)", True,
        (ins, n, n), notes="100% of N printed, so D = N exactly.")

# ---- Nash trial 12: Mosha 2008 (full text read 4 Dec 2026, PDF supplied by Nick)
SP = "An. arabiensis ('24-h survivors' from the verandah traps of the trial 1 huts with untreated and permethrin-treated nets)"
for ins, pct, conc in [("permethrin", 96, "0.75%"), ("deltamethrin", 100, "0.05%")]:
    row("Nash trial 12", ins, 100, pct, SP, "during trial 1 (huts Jun-Aug 2005); the Olyset trial (trial 2, this trial's arms) ran Sep-Oct 2005", conc,
        "WHO tube", "mosha2008",
        "Results, Trial 1 'WHO susceptibility tests' (p. 370): 'Of the wild An. arabiensis tested, 96.0% (N=100) died when exposed to 0.75%-permethrin "
        "papers and 100% (N=100) when exposed to 0.05%-deltamethrin'", True,
        (ins, 100, pct), flags="hut_survivors",
        notes="N printed (100 each). Methods (Study Design, p. 368): the tests were on ''24-h survivors' of An. arabiensis, collected from the verandah "
              "traps of huts in which untreated nets and permethrin-treated nets had been tested', i.e. survivors of hut exposure and 24 h holding.")

# ---- Nash trial 13: N'Guessan 2016, Cove
SP = "An. gambiae s.l. 'Cove strain' (local strain colonized from rice fields near the huts; 2-3 day old adults)"
PER = "not printed; hut trial Oct 2014 - Jan 2015 per the WHOPES 2017 report (Nash's 2012 is an estimate)"
SRC = "Results 'WHO susceptibility tests and intensity dose-response bioassay': 'Percentage mortality was 8% and 12% respectively' (permethrin, deltamethrin)"
for ins, pct in [("permethrin", "8"), ("deltamethrin", "12")]:
    row("Nash trial 13", ins, None, None, SP, PER, "diagnostic (not printed)", "WHO tube (cylinder)", "nguessan2016", SRC, False,
        (ins, 50, dead(50, pct)), flags="N_not_printed;colony_strain", pct=pct,
        notes=f"{pct}% printed; N not printed, so N and D are NA. Concentrations not printed ('diagnostic concentrations of pyrethroid insecticides'). "
              "The WHOPES 2017 report (Cove study 1) gives the same population as 92% and 88% resistant (i.e. 8% and 12% mortality).")
nu("Nash trial 13", "nguessan2016", "CDC bottle alpha-cypermethrin dose-response (LC50 0.083 ug/ml, resistance ratio 207)", "Table 1", "CDC bottle intensity assay")

# ---- Nash trial 14: Ngufor 2014a, Tiassale
row("Nash trial 14", "deltamethrin", 99, dead(99, 43), "An. gambiae (adults emerged from larvae collected at the hut site)",
    "not printed (no trial dates printed)", "0.05%", "WHO tube (cylinder)", "ngufor2014a",
    "Table 1, row 'An. gambiae Tiassales (wild resistant) / Deltamethrin 0.05%', columns 'Number tested' and '24-hr% mortality (95% CI)'",
    False, ("deltamethrin", 99, 43), flags="derived_D", notes="43% (33-56) printed; dead = round(43% x 99) = 43. Churcher 2016 source data 2 has 99/43.")

# ---- Nash trials 15 and 34: Ngufor 2017 = WHOPES 2017 'Cove study 2' (one trial entered twice)
SP = "An. gambiae s.l. (F1 adults from larvae collected at the hut station)"
PER = "June-August 2015 (Table S1 title); hut trial Jun-Sep 2015"
for tr, flagx in [("Nash trial 15", "duplicate_trial(Nash trial 34)"), ("Nash trial 34", "duplicate_trial(Nash trial 15);shared_test(Nash trial 15)")]:
    for ins, n, d, conc, ex15, ex34 in [("permethrin", 106, 8, "0.75%", ("permethrin", 100, 8), ("permethrin", 50, 4)),
                                        ("deltamethrin", 103, 10, "0.05%", ("deltamethrin", 100, 10), ("deltamethrin", 50, 5))]:
        row(tr, ins, n, d, SP, PER, conc, "WHO tube (cylinder)", "ngufor2017",
            f"Additional file 1 Table S1 (12936_2017_1987_MOESM1_ESM.docx), block 'An gambiae sl Cove', row '{ins.capitalize()} {conc}', "
            "columns 'N exposed' and 'N dead at 24h'", True, ex15 if tr == "Nash trial 15" else ex34, flags=flagx,
            notes=("Nash entered N = 100 (8/100, 10/100); the paper prints the counts." if tr == "Nash trial 15" else
                   "Nash trial 34 is this trial entered from the WHOPES 2017 report; that report prints no bioassay for 'Cove study 2'. "
                   "Nash's 8% and 10% (n imputed 50) are this Table S1's results, so the counts are used here. Same test as Nash trial 15."))

# ---- Nash trial 16: Ngufor 2016 Sci Transl Med (full text read 4 Dec 2026, PDF supplied by Nick)
row("Nash trial 16", "permethrin", 100, 10, "An. gambiae (adults from larvae collected at breeding sites close to the huts)",
    "not printed (no trial dates printed; Nash's 2010 is an estimate)", "0.75%", "WHO tube (resistance kit)", "ngufor2016stm",
    "Results (p. 3): 'After 1-hour exposure, mortality was 100% with the susceptible strain and 10% with the wild A. gambiae from Cove'; "
    "Methods 'Susceptibility tests' (p. 10): exposed 'for a range of times in four replicates of 25 mosquitoes', deaths scored 24 h later",
    True, ("permethrin", 100, 10), flags="N_from_methods",
    notes="10% printed; N stated as four replicates of 25 at each exposure time (100); dead = 10. Same values as Nash 2021 Database A1 trial 16.")

# ---- Nash trials 17 and 18: Ngufor 2014b, VK5, Aug-Nov 2011 (one test, two trials)
for tr, oth in [("Nash trial 17", "Nash trial 18"), ("Nash trial 18", "Nash trial 17")]:
    row(tr, "deltamethrin", 100, dead(100, 2), "An. gambiae s.s. (adults from larvae at the VK5 hut site; 98% M form)",
        "during the trials (Aug-Nov 2011)", "0.05%", "WHO tube (cylinder)", "ngufor2014b",
        "Table 1, row 'An gambiae s.s. (VK5)', columns 'No. tested' and '24 h % mortality (95% CI)'", False,
        ("deltamethrin", 100, 2), flags=f"derived_D;shared_test({oth})",
        notes="2% (0-7) printed; dead = 2. The Results text misprints the dose as 0.5%. One test serves both trials (known issue).")

# ---- Nash trial 21: Pennetier 2013, Malanville, 18 Sep - 10 Dec 2011
row("Nash trial 21", "permethrin", None, None, "An. gambiae s.l. (95% An. gambiae s.s. M form, 5% An. arabiensis)",
    "2010 (hut trial 18 Sep - 10 Dec 2011)", "0.75%", "WHO tube (test papers)", "pennetier2013",
    "Methods, study-site paragraph on Malanville: '22% mortality with 0.75% permethrin test papers in 2010 ... [30]' (ref 30 = Djegbe et al. 2011)",
    False, ("permethrin", 100, 22), flags="N_not_printed;cited_source;before_trial", pct="22",
    notes="22% printed; N not printed, so N and D are NA (existing N = 100 is Nash's). Ref 30 (Djegbe 2011 Malar J 10:261, PMC3179749, open; copy in lit/djegbe2011) shows "
          "the Malanville bioassays only in figures (batches of 25, no totals). The WHOPES 2012 report (section 2.3.2) prints the same 22% "
          "for this trial ('WHO cylinder assays'), also without N.")
nu("Nash trial 21", "pennetier2013", "Djegbe 2011 (ref 30): Malanville permethrin and deltamethrin tests, with and without PBO, Oct 2008 - Jun 2010",
   "Djegbe et al. 2011 Malar J 10:261 Figs 2-3", "cited source; values in figures only (not digitised); 2008-2010, before the trial")

# ---- Nash trials 22 (VK5) and 23 (Tengrela): Toe 2018, Oct 2014
SRC = "Results 'Pyrethroid resistance in Tengrela and VK5...' text (% and n), also Fig. 1{}"
PER = "October 2014 (Fig. 1 caption; larvae Oct-Nov 2014); hut trial 8 Sep - 22 Oct 2014"
SP = "An. gambiae s.l. (adults reared from larvae; PCR subset all An. coluzzii)"
for tr, ins, n, pct, conc, fig in [("Nash trial 22", "permethrin", 153, 5, "0.75%", "A"), ("Nash trial 22", "deltamethrin", 163, 2.5, "0.05%", "A"),
                                   ("Nash trial 23", "permethrin", 101, 14, "0.75%", "B"), ("Nash trial 23", "deltamethrin", 85, 34, "0.05%", "B")]:
    extra = ""
    if tr == "Nash trial 23" and ins == "deltamethrin":
        extra = " The Discussion gives 33% for this test; Churcher 2016 source data 2 has 85/28 (32.9%)."
    row(tr, ins, n, dead(n, pct), SP, PER, conc, "WHO tube", "toe2018", SRC.format(fig), False, (ins, n, dead(n, pct)), flags="derived_D",
        notes=f"{pct}% (n = {n}) printed; dead = round({pct}% x {n}).{extra} Methods: batches of approximately 25.")
for tr, site, d1, d2 in [("Nash trial 22", "VK5", "PBO + deltamethrin 45% (n = 158)", "PBO + permethrin 26% (n = 156)"),
                         ("Nash trial 23", "Tengrela", "PBO + deltamethrin 63% (n = 84)", "PBO + permethrin 42% (n = 104)")]:
    nu(tr, "toe2018", f"{site}: {d1}", "Results text; Fig. 1", "synergist pre-exposure (PBO 4%)")
    nu(tr, "toe2018", f"{site}: {d2}", "Results text; Fig. 1", "synergist pre-exposure (PBO 4%)")

# ---- Nash trial 24: Tungu 2010 (result located in the full-text check, 4 Dec 2026)
row("Nash trial 24", "deltamethrin", None, None, "An. gambiae (adults collected from the huts at the start of the trial)",
    "start of the hut trial (dates as the trial's)", "0.05%", "WHO tube", "tungu2010",
    "Results 'Resistance status' (p. 6): 'WHO resistance tests with deltamethrin 0.05% test papers on adults collected from huts at the start "
    "of the trial indicated that An. gambiae was susceptible (100% mortality)'", False, ("deltamethrin", 50, 50), flags="N_not_printed", pct="100",
    notes="100% printed; N not printed, so N and D are NA. Existing row 50/50 is Nash's imputation (Bioassay_N_known = 0); Churcher 2016 source "
          "data 2 lists 100/100. Which huts (treated or untreated nets) the tested adults came from is not stated.")

# ---- Nash trials 26 and 35: Tungu 2021 (IG2), Zeneti, An. funestus
SP = "An. funestus (F1 of adults collected from huts with untreated nets)"
SRC = ("Results 'Resistance status': '0.75% permethrin papers was 46.7% for An. gambiae and 56.7% for An. funestus in the first trial (2015) and "
       "43% and 52.6%, respectively in the second (2016)'")
row("Nash trial 26", "permethrin", None, None, SP, "first trial (2015; collected before and during the trial); hut trial Nov-Dec 2015",
    "0.75%", "WHO tube", "tungu2021", SRC, False, ("permethrin", 50, 29), flags="N_not_printed", pct="56.7",
    notes="56.7% printed (also in the WHOPES 2017 report, Muheza section 1); N not printed, so N and D are NA. The existing 29 is "
          "Nash's 57% x 50.")
row("Nash trial 35", "permethrin", None, None, SP, "second trial (2016; WHOPES 2017: collected during and just after the trial); hut trial May-Jul 2016",
    "0.75%", "WHO tube", "tungu2021", SRC, False, ("permethrin", 50, 26), flags="N_not_printed", pct="52.6",
    notes="52.6% printed (also in the WHOPES 2017 report, Muheza section 2, 'Tungu et al. 2017a'); N not printed, so N and D are NA.")
for tr in ["Nash trial 26", "Nash trial 35"]:
    nu(tr, "tungu2021", "permethrin, F1 from Zeneti 'in the year before the hut trials': An. funestus 62%, An. gambiae s.s. 56%", "Methods 'Study site and experimental huts'", "other period (year before the hut trials)")
nu("Nash trial 26", "tungu2021", "permethrin 0.75%, An. gambiae, first trial (2015): 46.7%", "Results 'Resistance status'", "other species group (hut arms are An. funestus)")
nu("Nash trial 26", "tungu2021", "alpha-cypermethrin 0.05%, An. gambiae, first trial: 52.7% (WHOPES 2017 dates it early 2016)", "Results 'Resistance status'", "other species group (hut arms are An. funestus)")
nu("Nash trial 26", "tungu2021", "intensity bottle bioassay, An. gambiae s.s.: over 30-fold resistance to permethrin", "Methods; Results 'Resistance status'", "intensity assay; other species group")
nu("Nash trial 35", "tungu2021", "permethrin 0.75%, An. gambiae, second trial (2016): 43%", "Results 'Resistance status'", "other species group (hut arms are An. funestus)")
nu("Nash trial 35", "tungu2021", "deltamethrin 0.05%: 73.8% and lambda-cyhalothrin 0.05%: 50.6%, second trial (2016)", "Results 'Resistance status'",
   "species not stated (the sentence follows the An. gambiae alpha-cypermethrin result and calls them 'similar'); hut arms are An. funestus. Rule question in NOTES")

# ---- Nash trial 27: Guillet 2001 (no bioassay)
nu("Nash trial 27", "guillet2001", "statement that the Yaokoffikro An. gambiae are 'highly resistant to pyrethroids due to kdr mutation' (citations)", "Methods (IRD Horizon open copy)", "no test result printed")

# ---- Nash trial 33: Bayili 2017 (Nash's bioassays not located)
for ins, conc, n, d in [("permethrin", "0.75%", 114, 2), ("deltamethrin", "0.05%", 113, 0)]:
    row("Nash trial 33", ins, None, None, "An. gambiae s.l. (Nash)", "none", conc, "WHO (Nash)", "bayili2017",
        "not located: Bayili 2017 prints only cone and tunnel tests; the WHOPES 2017 report's Vallee du Kou section prints no susceptibility result",
        False, (ins, n, d), meets=None, flags="not_in_source",
        notes=f"Existing {n}/{d} is from Nash 2021 Database A1 trial 33 (Bioassay_N_known = 1); original source not found.")

# ---- Nash trial 36: unpublished in Nash; it is the Mabogini trial in the WHOPES 2017 report ('Kirby et al., 2017')
row("Nash trial 36", "alpha-cypermethrin", None, None, "An. arabiensis", "not printed", "not printed", "WHO susceptibility test (type not stated)",
    "whopes2017", "WHOPES 2017 report, section 2.2 'Mabogini, United Republic of Tanzania' (printed page 11): 'The population was resistant to "
    "alpha-cypermethrin with 71% mortality in WHO susceptibility tests'", False, ("permethrin", 50, 36),
    flags="N_not_printed;insecticide_mismatch;test_type_not_stated", pct="71",
    notes="71% printed; N not printed, so N and D are NA. Trial identified: Mosq-Net-Efficacy Orig_ID 112 (Lower Moshi; untreated 105/0, Interceptor 74/45, Interceptor 20x 59/25, IG2 106/75 at 24 h) "
          "matches WHOPES 2017 Table 2.2 row 'Mabogini, Tanzania, An. arabiensis (464)': 0%, 61%, 42%, 71%. The existing row (Nash's file) "
          "has the same 71% (n imputed 50) labelled permethrin; the report says alpha-cypermethrin. NB the report says cows, not people, "
          "slept under the nets in this trial (see NOTES).")

# ---- Nash trial 37: unpublished; only the Mosq-Net-Efficacy file
for ins, conc, d in [("permethrin", "0.75%", 8), ("deltamethrin", "0.05%", 12)]:
    row("Nash trial 37", ins, 100, d, "An. gambiae s.l.", "not available (trial year 2018 per the file)", conc, "WHO", "unpub_pyr",
        "Mosq-Net-Efficacy data/mortality_data_from_Nash2021.csv, Trial_code 37 (Bioassay_N_known = 1)", True, (ins, 100, d), meets=None,
        flags="compilation_only",
        notes="No paper; the file is the only source, so agreement is with the file. The 8% and 12% equal N'Guessan 2016's Cove results.")

# ============================================================================ newer pyrethroid-only rows
# ---- oumbouke2019b_Mbe_2014
row("oumbouke2019b_Mbe_2014", "alpha-cypermethrin", 108, dead(108, 68), "An. gambiae s.s. (2-3 day old adults from larvae collected at the M'be station)",
    "not printed; hut trial Jun-Jul 2014", "0.05%", "WHO tube (cylinder)", "oumbouke2019b",
    "Results 'WHO susceptibility assays': 'exposed to the diagnostic dose of alpha-cypermethrin was 68% (n = 108)'", False,
    ("alpha-cypermethrin", 108, 73), flags="derived_D;conflict(oumbouke2019a)",
    notes="Methods: four replicates of 25. Oumbouke 2019a (same station, same dose, 2014) reports 32% (n = 104) - see dual_w1.")

# ---- bayili2019_VK_2016
SP = "An. gambiae s.l. (adults emerged from field-collected larvae)"
PER = "not printed; hut trial Aug-Oct 2016"
for ins, n, pct, conc, ex, fl in [("deltamethrin", 98, 6, "0.05%", ("deltamethrin", 98, 6), "derived_D;conflicting_record"),
                                  ("permethrin", 109, 7, "0.75%", None, "derived_D;conflicting_record;new_pyrethroid")]:
    row("bayili2019_VK_2016", ins, n, dead(n, pct), SP, PER, conc, "WHO tube", "bayili2019",
        f"Table 1, row '{ins.capitalize()} {conc}', columns 'An. gambiae s.l.: Number tested / % mortality'", False, ex, flags=fl,
        notes=f"{pct}% printed; dead = round({pct}% x {n}). S1/S4 data file (pone.0226191.s004.xlsx, sheet 'field strain', cylinder rows) "
              f"gives a different record: {'deltamethrin 92 tested, 0 dead' if ins == 'deltamethrin' else 'permethrin 93 tested, 0 dead'}.")
nu("bayili2019_VK_2016", "bayili2019", "WHO cylinder (tube) tests in the S4 data file: permethrin 0.75% 93 tested 0 dead; deltamethrin 0.05% 92 tested 0 dead",
   "S4 File (pone.0226191.s004.xlsx), sheet 'field strain', cylinder reps 1-4", "conflicting record of the Table 1 tests (different n and %); not used to avoid counting one test twice")
nu("bayili2019_VK_2016", "bayili2019", "CDC bottle permethrin 21.5 ug/bottle, 60 min: 51 tested, 27% (14 dead)", "Table 2; S4 File bottle rows", "CDC bottle")
nu("bayili2019_VK_2016", "bayili2019", "CDC bottle PBO 400 ug + permethrin 21.5 ug (same bottle): 51, 88%; PBO then permethrin: 50, 92%", "Table 2", "CDC bottle; synergist")

# ---- hughes2020: one 2018 test for both wild-entry trials
for tr, oth in [("hughes2020_Tengrela_2016wild", "hughes2020_Tengrela_2017wild"), ("hughes2020_Tengrela_2017wild", "hughes2020_Tengrela_2016wild")]:
    row(tr, "deltamethrin", 149, dead(149, 2.01), "An. gambiae s.l. (F0 adults reared from Tengrela larvae)",
        "larvae collected in 2018 (Additional file 1 Fig. S1 title); hut trials Oct 2016 and Jul 2017", "0.05%", "WHO tube", "hughes2020",
        "Results 'WHO intensity assays': 'mortality was 2.01% for Tengrela (95% CI: -0.24-4.37%, n = 149 mosquitoes)'; n also in Additional file 1 Fig. S1",
        False, ("deltamethrin", 149, 3), flags=f"derived_D;shared_test({oth});after_trial",
        notes="2.01% x 149 = 3.0. One test serves both trials and was done 1-2 years after them (known issue).")
nu("hughes2020_Tengrela_2016wild;hughes2020_Tengrela_2017wild", "hughes2020",
   "deltamethrin 0.25% (110, 54.55%), 0.50% (118, 76.27%), 0.75% (135, 74.07%), 1.00% (n 129 or 139, 56%)", "Additional file 1 Fig. S1; Results 'WHO intensity assays'",
   "intensity concentrations (5x-20x)")

# ---- kweka2019_MAGNet (Kweka 2019 and Tungu 2021 Veeralin: same test)
row("kweka2019_MAGNet", "permethrin", 64, dead(64, 44), "An. funestus (F1 of adults collected from the huts with untreated nets)",
    "not printed (trial dates not printed; year imputed 2017)", "0.75% (Table 2 title; the column header reads 0.05)", "WHO tube", "kweka2019",
    "Table 2, column 'Anopheles funestus (Zenet collected)', rows 'Total females tested' and '% Mortality (95% C.I.)'", False,
    ("permethrin", 64, 28), flags="derived_D",
    notes="44% (31.8-56.2) printed; dead = round(44% x 64) = 28. Tungu 2021 (Veeralin) prints the same % and CI with no n ('during and just "
          "after this trial'): treated as the same test, one row.")
nu("kweka2019_MAGNet", "kweka2019", "permethrin 0.75%, An. gambiae (Zenet collected): 68 tested, 27% (16.4-37.5)", "Table 2; also Tungu 2021 (Veeralin) Results", "other species group (hut arms are An. funestus)")
nu("kweka2019_MAGNet", "tungu2021veeralin", "permethrin 5x (80, 83.75%) and 10x (80, 78.75%); deltamethrin 5x (80, 80.75%) and 10x (80, 88.50%); species per text An. gambiae",
   "Tungu 2021 (Veeralin) Table 2", "intensity concentrations; probably other species group")

# ---- syme2021_cove_2018
SP = "An. gambiae s.l. (F1 progeny of field-collected mosquitoes, Cove)"
PER = "in parallel to the hut trial (Jul-Oct 2018)"
row("syme2021_cove_2018", "alpha-cypermethrin", 102, 11, SP, PER, "0.05%", "WHO tube (cylinder)", "syme2021",
    "Table 1, row 'Alpha-cypermethrin (0.05%) / Cove', columns 'N exposed' and 'N dead'", True, ("alpha-cypermethrin", 102, 11))
row("syme2021_cove_2018", "permethrin", 105, 21, SP, PER, "0.75%", "WHO tube (cylinder)", "syme2021",
    "Table 1, row 'Permethrin (0.75%) / Cove', columns 'N exposed' and 'N dead'", True, flags="new_pyrethroid")

# ---- ngufor2022_cove_2017
SP = "An. gambiae s.l. Cove (adults from larvae collected near the huts)"
PER = "during the trial (Feb-Apr 2017)"
for ins, n, d, conc, ex in [("permethrin", 104, 20, "0.75%", ("permethrin", 104, 20)), ("deltamethrin", 91, 38, "0.05%", None),
                            ("alpha-cypermethrin", 102, 0, "0.05%", None)]:
    row("ngufor2022_cove_2017", ins, n, d, SP, PER, conc, "WHO tube (cylinder)", "ngufor2022",
        f"Table 1, row '{ins.capitalize()} {conc}', columns 'N exposed' and 'N dead'", True, ex, flags="" if ex else "new_pyrethroid")
for d in ["PBO 4% then permethrin 0.75%: 99, 52 dead", "PBO 4% then deltamethrin 0.05%: 99, 69 dead", "PBO 4% then alpha-cypermethrin 0.05%: 102, 84 dead"]:
    nu("ngufor2022_cove_2017", "ngufor2022", d, "Table 1", "synergist pre-exposure")

# ---- nounagnon2025_cove_2022
SP = "An. gambiae s.l. Cove (F1 females reared from larvae collected around the huts)"
PER = "during the trial (Feb-Apr 2022)"
row("nounagnon2025_cove_2022", "alpha-cypermethrin", 99, 4, SP, PER, "0.05%", "WHO tube (cylinder)", "nounagnon2025",
    "Table 1, block 'Pyrethroid-resistant Anopheles gambiae s.l. Cove', row 'Alpha-cypermethrin 0.05%', columns 'Mosquitoes exposed (N)' and 'Dead mosquitoes (N)'",
    True, ("alpha-cypermethrin", 99, 4), notes="Control 3/97 (3.1%); uncorrected counts used.")
row("nounagnon2025_cove_2022", "permethrin", 94, 2, SP, PER, "0.75%", "WHO tube (cylinder)", "nounagnon2025",
    "Table 1, block 'Pyrethroid-resistant Anopheles gambiae s.l. Cove', row 'Permethrin 0.75%', columns 'Mosquitoes exposed (N)' and 'Dead mosquitoes (N)'",
    True, flags="new_pyrethroid", notes="Control 3/97 (3.1%); uncorrected counts used.")
nu("nounagnon2025_cove_2022", "nounagnon2025", "PBO + permethrin: 98, 2 dead; PBO + alpha-cypermethrin: 94, 32 dead", "Table 1", "synergist pre-exposure")

# ---- agbevo2025 (three stations, Sep 2018 - Mar 2019); % only, N about 100
PER = "during the hut trial period (three-site window Sep 2018 - Mar 2019)"
SRC = "Results 'WHO cylinder bioassay results': {}"
N_NOTE = "N not printed: Methods say approximately 100 per treatment in batches of 25, so N = 100."
row("agbevo2025_Cove", "alpha-cypermethrin", 100, 17, "An. gambiae s.l. (F1)", PER, "0.05%", "WHO tube (cylinder)", "agbevo2025",
    SRC.format("'ranging from 17% in Benin to 41% in Cameroon'"), False, ("alpha-cypermethrin", 100, 17), flags="derived_D;N_approx",
    notes="17% printed; Fig. 2 bar agrees. " + N_NOTE)
row("agbevo2025_Mibellon", "alpha-cypermethrin", 100, 41, "An. funestus (F1)", PER, "0.05%", "WHO tube (cylinder)", "agbevo2025",
    SRC.format("'ranging from 17% in Benin to 41% in Cameroon'"), False, ("alpha-cypermethrin", 100, 41), flags="derived_D;N_approx",
    notes="41% printed; Fig. 2 bar agrees. " + N_NOTE)
row("agbevo2025_Mibellon", "permethrin", 100, 30, "An. funestus (F1)", PER, "0.75%", "WHO tube (cylinder)", "agbevo2025",
    SRC.format("'For permethrin (0.75%), mortality ranged from approximately 15% in Cote d'Ivoire to 30% in Cameroon'"), False,
    flags="derived_D;N_approx;text_figure_conflict;new_pyrethroid",
    notes="30% printed as the top of an approximate range; the Fig. 2 Cameroon permethrin bar is about 21%, below the Benin bar (about 25%). " + N_NOTE)
row("agbevo2025_Mbe", "permethrin", 100, 15, "An. gambiae s.l. (F1)", PER, "0.75%", "WHO tube (cylinder)", "agbevo2025",
    SRC.format("'For permethrin (0.75%), mortality ranged from approximately 15% in Cote d'Ivoire to 30% in Cameroon'"), False,
    ("permethrin", 100, 15), flags="derived_D;N_approx;text_figure_conflict",
    notes="'approximately 15%' printed; the Fig. 2 Cote d'Ivoire permethrin bar is about 12%. " + N_NOTE)
nu("agbevo2025_Cove", "agbevo2025", "permethrin 0.75% (Fig. 2 bar about 25%; no value printed)", "Fig. 2", "value in a figure only (not digitised); rule question in NOTES")
nu("agbevo2025_Mbe", "agbevo2025", "alpha-cypermethrin 0.05% (Fig. 2 bar about 14%; no value printed; text range implies >= 17%)", "Fig. 2", "value in a figure only (not digitised); text/figure conflict")
nu("agbevo2025_Cove", "agbevo2025", "PBO 4% + alpha-cypermethrin 55%; PBO + permethrin ('no effect', bar about 24%)", "Results text; Fig. 2", "synergist pre-exposure")
nu("agbevo2025_Mibellon", "agbevo2025", "PBO 4% + alpha-cypermethrin 100%; PBO + permethrin 'over 60%'", "Results text; Fig. 2", "synergist pre-exposure")
nu("agbevo2025_Mbe", "agbevo2025", "PBO 4% + alpha-cypermethrin 73%; PBO + permethrin 'over 60%'", "Results text; Fig. 2", "synergist pre-exposure")

# ============================================================================ dual-AI trials
# ---- dual_w1: Camara 2018 (M'be); bioassay from Oumbouke 2019a (same station, 2014)
row("dual_w1", "alpha-cypermethrin", 104, dead(104, 32), "An. gambiae s.l. (2-3 day old adults from larvae collected at the M'be station)",
    "prior to Oumbouke 2019a's hut trial (Oct-Nov 2014); Camara 2018 prints no trial dates", "0.05%", "WHO tube", "oumbouke2019a",
    "Oumbouke 2019a Results 'Susceptibility tests': '0.05% alpha-cypermethrin-treated papers resulted in 32% mortality (n tested = 104)'",
    False, ("alpha-cypermethrin", 104, 33), flags="derived_D;other_paper_same_station;conflict_resolved(oumbouke2019b)",
    notes="Camara 2018 itself reports only CDC bottle dose-response tests. Methods: approximately 100 in batches of 25. Same station and year as "
          "Oumbouke 2019b's 68% (n 108), which is the bioassay of trial oumbouke2019b_Mbe_2014. This 32% mortality equals Oumbouke 2019b's 32% "
          "resistance frequency (100 - 68): checked and resolved by Nick (4 Dec 2026), kept as printed.")
nu("dual_w1", "camara2018", "CDC bottle alpha-cypermethrin dose-response (LC50 24.258 mg/L, resistance ratio 450)", "Table 1; Fig. 1", "CDC bottle intensity assay")
nu("dual_w1", "oumbouke2019b", "alpha-cypermethrin 0.05%, M'be 2014: 108 tested, 68%", "Oumbouke 2019b Results 'WHO susceptibility assays'",
   "same station and year but already the bioassay of trial oumbouke2019b_Mbe_2014 (would be used twice); conflicts with the 32% used here")

# ---- dual_w3: Syme 2023a (Cove, Nov 2020 - Jan 2021): only a WHO bottle test
row("dual_w3", "deltamethrin", 100, 28, "An. gambiae s.l. (F1 progeny of larvae collected near the hut station)", "during the trial (Nov 2020 - Jan 2021)",
    "12.5 ug/bottle", "WHO bottle", "syme2023a", "Results 'WHO bottle bioassay results': 'discriminating concentration of deltamethrin was 28%'; "
    "N: Methods and Fig. 1 caption 'Approximately 100 ... in four batches of 25'", False, ("deltamethrin", 50, 14), meets=False,
    flags="bottle_test;derived_D;N_approx", notes="Fails the WHO tube rule (WHO bottle); kept because it is an existing row. The paper states "
    "approximately 100 per dose, so N = 100 (existing used the 50 default).")
nu("dual_w3", "syme2023a", "WHO bottle deltamethrin 2x (76%), 5x (96%), 10x (96%)", "Results; Fig. 1", "intensity concentrations; bottle test")
nu("dual_w3", "syme2023a", "WHO bottle PBO 400 ug then deltamethrin 12.5 ug: 100%", "Results; Fig. 1", "synergist pre-exposure; bottle test")

# ---- dual_w10 (trial 1) and dual_w19 (trial 2): Sovegnon 2024, Za-Kpota 2021; one set of tests for both
SV = [("alpha-cypermethrin", "0.05%", "An. coluzzii", 122, 111, 90.9), ("alpha-cypermethrin", "0.05%", "An. gambiae s.s.", 48, 45, 93.8),
      ("deltamethrin", "0.05%", "An. coluzzii", 116, 73, 62.9), ("deltamethrin", "0.05%", "An. gambiae s.s.", 44, 25, 56.8),
      ("permethrin", "0.75%", "An. coluzzii", 114, 20, 17.5), ("permethrin", "0.75%", "An. gambiae s.s.", 46, 13, 28.3)]
for tr, oth, exk in [("dual_w10", "dual_w19", ("alpha-cypermethrin", 48, 45)), ("dual_w19", "dual_w10", ("deltamethrin", 44, 25))]:
    for ins, conc, sp, n, d, pct in SV:
        ex = exk if (ins, n, d) == exk else None
        row(tr, ins, n, d, sp + " (F0 adults reared from Za-Kpota larvae; species by PCR)",
            "collected July and September 2021 (Table 2 title); dataset test dates 12 Jun and 6 Aug 2021; trial 1 Jul-Aug, trial 2 Sep-Nov 2021",
            conc, "WHO tube", "sovegnon2024",
            f"Table 2, row '{ins.capitalize()} ({conc})', sibling species '{sp}' (Total n, Mortality %); dead from Figshare dataset 10.6084/m9.figshare.26014042.v2, "
            f"sheet 'Supporting data _Efficacy of In', 24h_dead summed by Treatment_Name x Species", True, ex,
            flags=f"shared_test({oth});species_split" + ("" if ex else ";new_row"),
            notes=f"Table 2 prints n {n}, {pct}%; dataset {d}/{n}. Table 2 pools the July and September collections, so the same tests serve both trials.")
for tr in ["dual_w10", "dual_w19"]:
    nu(tr, "sovegnon2024", "PBO 4% + deltamethrin 0.05%: An. coluzzii 120/120, An. gambiae s.s. 40/40", "Table 2; Figshare dataset", "synergist pre-exposure")

# ---- dual_w20: Agbevo 2024 (new arms pooled May 2021 - Jul 2023), Fagbohoun 2026 6 m round (2021), Syme 2023b trial 1 (Oct 2021 - Mar 2022)
row("dual_w20", "alpha-cypermethrin", 97, 16, "An. gambiae s.l. (F1 progeny of larvae collected at the hut site)", "during Syme 2023b trial 1 (Oct 2021 - Mar 2022)",
    "12.5 ug/bottle", "WHO bottle", "syme2023b",
    "Syme 2023b Additional file 1 Table S2, column 'Alpha-cypermethrin 12.5 ug (1x)', rows 'N' and 'N dead 24 h'", True,
    ("alpha-cypermethrin", 97, 16), meets=False, flags="bottle_test",
    notes="Fails the WHO tube rule (bottle); kept because it is an existing row. The Methods call these 'WHO susceptibility bioassays' in bottles (joint_v2 labelled it CDC bottle). Trial 1 had no tube tests.")
row("dual_w20", "deltamethrin", 96, 10, "An. gambiae s.l. (F1 progeny of larvae collected at the hut site)", "during Syme 2023b trial 2 (May-Oct 2022)",
    "0.05%", "WHO tube", "syme2023b", "Syme 2023b Additional file 1 Table S3 (trial 2), 'Tube tests', column 'Deltamethrin 0.05% (1x)', rows 'N' and 'N dead 24 h'",
    True, flags="other_round;new_pyrethroid",
    notes="10.4% uncorrected (silicone-oil control 3/97 = 3.1%; corrected 7.5% also printed). Syme 2023b trial 2 is not a sub-trial of any joint_v4 trial; "
          "assigned here because Syme 2023b is a dual_w20 source and 2022 lies inside dual_w20's period (Agbevo 2024 new arms pooled 2021-2023). "
          "It could equally inform dual_w21 (Fagbohoun 24 m round, year assumed 2022). Rule question in NOTES.")
nu("dual_w20", "syme2023b", "trial 1 bottles: alpha-cypermethrin 2x 99/66, 5x 99/70, 10x 97/70; PBO + alpha-cypermethrin 89/89", "Additional file 1 Table S2", "intensity concentrations; synergist; bottle tests")
nu("dual_w20", "syme2023b", "trial 2 tubes: deltamethrin 5x (0.25%) 85/45, 10x (0.5%) 100/86; PBO 4% + deltamethrin 93/55", "Additional file 1 Table S3", "intensity concentrations; synergist")
nu("dual_w20", "agbevo2024", "WHO tube alpha-cypermethrin 0.05% and deltamethrin 0.05% in 2021, 2022, 2023 (text: ranges 3-24% and 3-28%); 5x, 10x; PBO pre-exposure",
   "Fig. 7; Results 'Monitoring susceptibility of the Cove vector population results'", "values in a figure only (not digitised); intensity; synergist")
nu("dual_w20;dual_w21", "fagbohoun2026", "WHO/CDC bottle alpha-cypermethrin and WHO tube permethrin with laboratory strains KISUMU, VKPER, AKRON",
   "Methods 'WHO susceptibility bioassays'; Fig. 2", "laboratory colonies, not the hut trial's wild population")

# ---- dual_w21: Fagbohoun 2026 24 m round (2022) and Syme 2025 (May-Jul 2023)
SP = "An. gambiae s.l. (adults from larvae collected near the huts, Cove)"
for ins, n, d, ex in [("alpha-cypermethrin", 89, 3, ("alpha-cypermethrin", 89, 3)), ("deltamethrin", 96, 3, None)]:
    row("dual_w21", ins, n, d, SP, "during the Syme 2025 trial (May-Jul 2023)", "0.05% (1x)", "WHO tube", "syme2025",
        f"Syme 2025 Additional file 1 'Tables S4', row '{ins.capitalize()} 0.05% (1x)', columns 'N exposed' and 'N dead'", True, ex,
        flags="" if ex else "new_pyrethroid", notes="Silicone oil + acetone control 2/97 (2.1%); uncorrected used. Agbevo 2024's 2023 tests are the same population (Fig. 7 only).")
nu("dual_w21", "syme2025", "alpha-cypermethrin 5x 90/24, 10x 93/47; deltamethrin 5x 99/34, 10x 93/62; PBO + alpha-cypermethrin 97/17; PBO + deltamethrin 93/38",
   "Additional file 1 Tables S4", "intensity concentrations; synergist")

# ---- dual_w22 / dual_w23: Kibondo 2022, Lupiro (Ifakara huts)
row("dual_w22", "alpha-cypermethrin", None, None, "An. arabiensis (wild; > 99.9% of the An. gambiae complex)",
    "November 2020 (main trial Feb-Mar 2021; design experiments Jul-Aug 2021)", "1x WHO discriminating concentration", "WHO test (type not stated)",
    "kibondo2022", "Methods 'Study area': 'resistance to alphacypermethrin was recorded (57% mortality at 1 x WHO discriminating concentration)'",
    False, ("alpha-cypermethrin", 50, 29), flags="N_not_printed;before_trial;test_type_not_stated", pct="57",
    notes="57% printed; N not printed, so N and D are NA. One test for the three hut experiments merged in dual_w22.")
nu("dual_w23", "kibondo2022", "alpha-cypermethrin 1x, An. arabiensis, Nov 2020: 57%", "Methods 'Study area'", "other species group (dual_w23 is the An. funestus arm)")

# ---- dual_w24 / dual_w25: Lissenden 2025
nu("dual_w25", "lissenden2025", "Mwagagala (Misungwi): 'The vectors were resistant to deltamethrin (0.05%)'", "Methods, site description 'NIMR Mwanza - Mwagagala'",
   "qualitative statement only (no %, n, date or species)")

# ---- dual_w26 / dual_w27: Martin 2024a, Welamasonga (CDC bottle only)
SRC = ("Methods (study site): 'Baseline resistance monitoring using CDC bottle assay reported a 69% mortality (24 hours post exposure) in An. gambiae s.l. "
       "exposed to the diagnostic dose of alpha-cypermethrin and 12% mortality for those exposed to permethrin. While a 25% mortality was reported for An. funestus s.l. "
       "after exposure to permethrin.'")
row("dual_w26", "alpha-cypermethrin", None, None, "An. gambiae s.l.", "baseline (date not printed; hut rounds 2020-2022)", "diagnostic dose (not printed)",
    "CDC bottle", "martin2024a", SRC, False, ("alpha-cypermethrin", 50, 35), meets=False, flags="bottle_test;N_not_printed", pct="69",
    notes="69% printed; N not printed, so N and D are NA. Fails the WHO tube rule (CDC bottle); kept because it is an existing row.")
row("dual_w27", "permethrin", None, None, "An. funestus s.l.", "baseline (date not printed; hut rounds 2020-2022)", "diagnostic dose (not printed)",
    "CDC bottle", "martin2024a", SRC, False, ("permethrin", 50, 13), meets=False, flags="bottle_test;N_not_printed", pct="25",
    notes="25% printed; N not printed, so N and D are NA. Fails the WHO tube rule (CDC bottle); kept because it is an existing row.")
nu("dual_w26", "martin2024a", "CDC bottle permethrin, An. gambiae s.l., baseline: 12%", "Methods (study site)", "CDC bottle (would qualify if the existing CDC-bottle rows are kept)")
nu("dual_w26", "martin2024a", "CDC bottle permethrin, An. funestus s.l., baseline: 25%", "Methods (study site)", "other species group; CDC bottle")
nu("dual_w27", "martin2024a", "CDC bottle alpha-cypermethrin 69% and permethrin 12%, An. gambiae s.l., baseline", "Methods (study site)", "other species group; CDC bottle")
nu("dual_w26;dual_w27", "martin2024a", "yearly WHO/CDC bottle intensity tests (1x, 2x, 5x, 10x; LD50 by year and species) and PBO pre-exposure tests",
   "Methods 'Resistance monitoring'; Results 'Insecticide resistance in malaria vectors'", "intensity assays; synergist; bottle tests; no per-test counts")

# ---- dual_w28 / dual_w29: Oruni 2026, Mayuge (no own bioassay)
nu("dual_w28", "oruni2026", "Oruni 2024 (ref 36; Sci Rep 14:32027, PMC11685729): Mayuge An. funestus WHO tube permethrin, alpha-cypermethrin, deltamethrin 1x/5x/10x at time points 2021-2023 (none in Nov 2023)",
   "Oruni 2024 Fig. 4 (text gives only averages)", "cited background, not tied to the hut trial; values in a figure only")
nu("dual_w28;dual_w29", "oruni2026", "'Both malaria vector species are very resistant ... even at higher concentrations (5x and 10x)' (refs 36, 37)", "Methods 'Study area'", "qualitative statement; cited earlier studies")

# ---- dual_w30 / dual_w31: Sanou 2026 (figure only)
nu("dual_w30;dual_w31", "sanou2026", "WHO tube alpha-cypermethrin 0.05% and deltamethrin 0.05%, per site and year 2019-2022 (text: alpha-cypermethrin 'not exceeding 10% on either site')",
   "Figure 2; Results 'Insecticide resistance profile'", "values in a figure only (not digitised)")

# ---- dual_w32: Tchouakui 2023 (Elende); bioassays from Djoko Tagne 2025 (Elende, 2022)
SRC = ("Djoko Tagne 2025 Results: 'WHO tube bioassays conducted using female mosquitoes from Elende revealed mortality rates of 34.4% +/- 2.8, 70.21% +/- 2.5 "
       "and 59.55% +/- 1.7 after 1-h exposure to 0.05% alphacypermethrin, 0.05% deltamethrin, and 0.75% permethrin, respectively'")
for ins, pct, conc, ex in [("alpha-cypermethrin", "34.4", "0.05%", ("alpha-cypermethrin", 50, 17)), ("deltamethrin", "70.21", "0.05%", None),
                           ("permethrin", "59.55", "0.75%", None)]:
    row("dual_w32", ins, None, None, "An. funestus (F1 females, Elende)", "collected 2022 (month not printed); hut trial Dec 2021 - Jan 2022 (Methods) or Dec 2020 - Jan 2021 (Table S1)",
        conc, "WHO tube", "djokotagne2025", SRC, False, ex, flags="N_not_printed;N_range_stated;cited_source" + ("" if ex else ";new_pyrethroid"),
        pct=pct, notes=f"{pct}% printed; N not printed (Methods: 4 replicates of 20-25), so N and D are NA.")

# ---- dual_w33: Zahouli 2023 (no bioassay of the wild population)

# ============================================================================ PBO trials
# ---- pbo_adeogun2012_NewBussa: Adeogun 2012 (full text read 4 Dec 2026, PDF supplied by Nick)
row("pbo_adeogun2012_NewBussa", "permethrin", 140, dead(140, "75.7"), "An. gambiae s.s. (PCR; adults from larvae collected around the hut site)",
    "before the hut trial (dates not printed)", "0.75%", "WHO tube", "adeogun2012",
    "Table 1 (p. 35), row 'Anopheles gambiae s.s.', column 'Permethrin (0.75%)': '140 (75.7)' (No. exposed (24 h % mortality)); "
    "same 140/106 in Churcher et al. 2016 eLife Figure 2-source data 2 row 12", False, meets=True, flags="derived_D;before_trial;species_split;new_row",
    notes="75.7% of 140 printed; dead = round(75.7% x 140) = 106. Table 1 also prints deltamethrin 0.05% 132 (79.5) for An. gambiae s.s. and "
          "An. arabiensis permethrin 102 (100), deltamethrin 118 (100); the PBO + pyrethroid tests used F1 of survivors (synergist).")

# ---- pbo_alou2026_Mbe: M'be, Nov 2020 - Apr 2021
SRC = "Supplementary Table S1 (alou2026_supp.pdf), row '{}', column 'An. gambiae s.l. (M'Be, Cote d'Ivoire)' (% only)"
N_NOTE = "N not printed per test; Supplementary File 1 'Insecticide susceptibility test': 'Four replicates of 25 unfed An. gambiae s.l. females (3-5 days old) were tested', so N = 100."
for ins, pct, lab, ex in [("permethrin", 6, "Permethrin 0.75%", ("permethrin", 50, 3)), ("alpha-cypermethrin", 7, "Alphacypermethrin 0.05%", None),
                          ("deltamethrin", 9, "Deltamethrin 0.05 %", None)]:
    row("pbo_alou2026_Mbe", ins, 100, dead(100, pct), "An. gambiae s.l. (98% An. coluzzii; adults reared from larvae)", "not printed; hut trial Nov 2020 - Apr 2021",
        lab.split()[-1] if "0.05 %" not in lab else "0.05%", "WHO tube", "alou2026", SRC.format(lab), False, ex,
        flags="derived_D;N_from_methods" + ("" if ex else ";new_pyrethroid"),
        notes=f"{pct}% printed. " + N_NOTE + (" The existing row used the 50 default (3 dead)." if ex else ""))
nu("pbo_alou2026_Mbe", "alou2026", "PBO 4% + alpha-cypermethrin 34%, + deltamethrin 22%, + permethrin 25% (M'Be)", "Supplementary Table S1", "synergist pre-exposure")
nu("pbo_alou2026_Mbe", "alou2026", "'Previous characterisation showed 51% mortality to permethrin, 68% to alpha-cypermethrin, and 76% to deltamethrin' (refs 23, 24)",
   "Methods 'Study areas'", "other period (earlier studies)")

# ---- pbo_mahande2018_magugu_2015
nu("pbo_mahande2018_magugu_2015", "mahande2018", "pyrethroid mortality 98-99% in tests conducted in 2011 (Kabula et al. 2012, not open)", "Methods, study area", "other period (2011; hut trial Jul-Dec 2015); cited source not open")

# ---- pbo_menze2020_mibellon_2016: bioassays from Menze 2018 (Mibellon F1, collected Jan 2017)
SRC = ("Menze 2018 Results 'Insecticide susceptibility bioassays in An. funestus s.s.': 'For permethrin (Type I), mortality was 48.88 +/- 5.76% for females ... "
       "For deltamethrin (Type II), mortality was 38.34 +/- 5.79% for females'")
for ins, pct, conc in [("permethrin", "48.88", "0.75%"), ("deltamethrin", "38.34", "0.05%")]:
    row("pbo_menze2020_mibellon_2016", ins, None, None, "An. funestus s.s. (F1 females from indoor-resting females collected at Mibellon)",
        "parents collected January 2017 (hut trial Jul-Oct 2016)", conc, "WHO tube", "menze2018", SRC, False, (ins, 50, dead(50, pct)),  # existing: joint_v4 row (Nash N = 50)
        flags="N_not_printed;cited_source;after_trial", pct=pct,
        notes=f"{pct}% (females) printed; N per test not printed (2700 F1 tested over seven insecticides and both sexes), so N and D are NA.")
nu("pbo_menze2020_mibellon_2016", "menze2018", "etofenprox 0.05%, An. funestus females: 82.9%", "Menze 2018 Results", "other pyrethroid (etofenprox)")
nu("pbo_menze2020_mibellon_2016", "menze2018", "An. funestus males: permethrin 90.72%, deltamethrin 53.96%, etofenprox 97.83%", "Menze 2018 Results", "males (hut outcome counts females)")
nu("pbo_menze2020_mibellon_2016", "menze2018", "An. gambiae s.s. females: permethrin 0%, deltamethrin 0%, etofenprox 9.92%", "Menze 2018 Results; Fig. 2", "other species group (hut arms are An. funestus)")
nu("pbo_menze2020_mibellon_2016", "menze2018", "PBO + permethrin 98.81%, PBO + deltamethrin 96.54% (An. funestus females)", "Menze 2018 Results; Fig. 1b", "synergist pre-exposure")
nu("pbo_menze2020_mibellon_2016", "menze2020", "permethrin 0.75% and deltamethrin 0.05% with 30 min and 90 min exposures (4 x 25 each) to make extreme phenotypes for genotyping",
   "Menze 2020 Methods 2.3", "non-standard exposure time; no mortality results printed")

# ---- pbo_whopes2012olysetplus_Muheza_2012
nu("pbo_whopes2012olysetplus_Muheza_2012", "whopes2012", "'In the United Republic of Tanzania, An. gambiae s.s. was the main vector in the area and showed susceptibility to pyrethroids'",
   "WHOPES 2012 report section 2.3.2", "qualitative statement only (no %, n or insecticide)")

# ---- pbo_yewhalaw2022_asendabo_2020
nu("pbo_yewhalaw2022_asendabo_2020", "yewhalaw2022", "'Earlier work showed that An. arabiensis population from the study area was resistant to DDT, pyrethroids and malathion' (ref 10)",
   "Methods, study area", "qualitative statement; other period")


# ============================================================================ assemble and check
def read_existing():
    with open(os.path.join(V4, "bioassays.csv")) as f:
        return list(csv.DictReader(f))


# ============================================================================ added 4 Dec 2026 (Nick's decisions on the full-text check)
# Appended after the sorted rows (LATE), so the row numbers the model data cite ("bioassays_all row k") stay as they were.
LATE_FROM = len(ROWS)
SP_SS = "An. gambiae s.s. (PCR; adults from larvae collected around the hut site)"
SP_AR = "An. arabiensis (PCR; adults from larvae collected around the hut site)"
T1 = "Table 1 (p. 35), row '{}', column '{}': '{}' (No. exposed (24 h % mortality))"
row("pbo_adeogun2012_NewBussa", "deltamethrin", 132, dead(132, "79.5"), SP_SS, "before the hut trial (dates not printed)", "0.05%", "WHO tube",
    "adeogun2012", T1.format("Anopheles gambiae s.s.", "Deltamethrin (0.05%", "132(79.5)"), False, flags="derived_D;before_trial;species_split",
    notes="79.5% of 132 printed; dead = round(79.5% x 132) = 105. Hut counts pool An. gambiae s.s. and An. arabiensis (62.2/37.8%): pooled "
          "with the An. arabiensis test in the model data (Nick 4 Dec, as rule 6).")
row("pbo_adeogun2012_NewBussa", "permethrin", 102, 102, SP_AR, "before the hut trial (dates not printed)", "0.75%", "WHO tube",
    "adeogun2012", T1.format("Anopheles arabiensis", "Permethrin (0.75%)", "102 (100)"), True, flags="before_trial;species_split",
    notes="100% of 102 printed, so D = N. Pooled with the An. gambiae s.s. test in the model data (Nick 4 Dec, as rule 6).")
row("pbo_adeogun2012_NewBussa", "deltamethrin", 118, 118, SP_AR, "before the hut trial (dates not printed)", "0.05%", "WHO tube",
    "adeogun2012", T1.format("Anopheles arabiensis", "Deltamethrin (0.05%", "118(100)"), True, flags="before_trial;species_split",
    notes="100% of 118 printed, so D = N. Pooled with the An. gambiae s.s. test in the model data (Nick 4 Dec, as rule 6).")
SP = "An. arabiensis (Lupiro; 'collected at the larval stage and reared until adults emerged')"
for ins, conc, pct in [("permethrin", "0.75%", "4"), ("deltamethrin", "0.05%", "37"), ("alpha-cypermethrin", "0.05%", "21")]:
    row("pbo_alou2026_Lupiro", ins, 100, dead(100, pct), SP, "February 2021 per Methods (about two months after the Nov-Dec 2020 hut trial)",
        conc, "WHO tube", "alou2026",
        f"Supplementary Table S1 (alou2026_supp.pdf), row '{ins.capitalize()} {conc}', column 'An. arabiensis (Lupiro, Tanzania)': {pct}%; "
        "N from Supplementary File 1: 'Four replicates of 25 unfed An. gambiae s.l. females'", False,
        flags="N_from_methods;derived_D;after_trial;text_table_conflict",
        notes=f"{pct}% printed in Table S1; N = 4 x 25 = 100. The Methods text ('Study areas', p. 13) gives other values for Lupiro in "
              "February 2021: permethrin 16%, deltamethrin 48%, alpha-cypermethrin 22%; Table S1 is used as for the M'Be tests (listed for Nick).")
LATE = ROWS[LATE_FROM:]
del ROWS[LATE_FROM:]
existing = read_existing()
ex_count = Counter((r["trial"], r["insecticide"], int(r["N"]), int(r["D"])) for r in existing)
used = Counter()
trials = [r["trial"] for r in csv.DictReader(open(os.path.join(V4, "trials.csv")))]
TRIALS_ADDED = ["pbo_alou2026_Lupiro"]  # bioassay_audit/fulltext_decisions/new_trials.csv (4 Dec 2026), not in joint_v4

out = []
for r in ROWS + LATE:
    assert r["trial"] in trials + TRIALS_ADDED, r["trial"]
    ek = r.pop("existing_key")
    if ek is None:
        r["existing"] = "FALSE"
        r["agrees_with_existing"] = "NA"
        tags = [t for t in r["flags"].split(";") if t and t not in ("new_pyrethroid", "new_row")]
        had = {x["insecticide"] for x in existing if x["trial"] == r["trial"]}
        tags.append("new_row" if r["insecticide"] in had else "new_pyrethroid")
        r["flags"] = ";".join(tags)
    else:
        key = (r["trial"],) + ek
        assert ex_count[key] > used[key], f"no unmatched existing row {key}"
        used[key] += 1
        r["existing"] = "TRUE"
        if "N_not_printed" in r["flags"]:
            agree = "NA"  # N not printed: the counts cannot be compared (the printed % is in pct_printed)
        elif r["N"] is None:
            agree = "FALSE"
        else:
            agree = "TRUE" if (r["insecticide"], r["N"], r["D"]) == ek else "FALSE"
        r["agrees_with_existing"] = agree
        if agree != "TRUE":
            r["notes"] = (f"EXISTING: {ek[0]} N {ek[1]}, D {ek[2]}. " + r["notes"]).strip()
    r["N"] = "NA" if r["N"] is None else r["N"]
    r["D"] = "NA" if r["D"] is None else r["D"]
    r["pct_printed"] = "NA" if r["pct_printed"] is None else r["pct_printed"]
    r["counts_exact"] = "TRUE" if r["counts_exact"] else "FALSE"
    r["meets_rules"] = {True: "TRUE", False: "FALSE", None: "NA"}[r["meets_rules"]]
    out.append(r)

missing = [k for k in ex_count if used[k] != ex_count[k]]
assert not missing, f"existing rows not re-located: {missing}"

COLS = ["trial", "insecticide", "N", "D", "pct_printed", "species", "period", "concentration", "test", "paper_id", "counts_source", "counts_exact",
        "existing", "agrees_with_existing", "meets_rules", "flags", "notes"]
order = {t: i for i, t in enumerate(trials)}
out.sort(key=lambda r: (order.get(r["trial"], len(order)), ["permethrin", "deltamethrin", "alpha-cypermethrin", "lambda-cyhalothrin"].index(r["insecticide"])))
n_sorted = len(out) - len(LATE)
late_ids = {id(r) for r in LATE}
out = [r for r in out if id(r) not in late_ids] + [r for r in out if id(r) in late_ids]
with open(os.path.join(HERE, "data_bioassays_all.csv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=COLS)
    w.writeheader()
    w.writerows(out)
with open(os.path.join(HERE, "not_used.csv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=["trial", "paper_id", "description", "location", "reason"])
    w.writeheader()
    w.writerows(NOT_USED)

# ---- summary for NOTES.txt
print("rows", len(out), "existing rows re-located", sum(used.values()), "of", len(existing))
print("agrees:", Counter(r["agrees_with_existing"] for r in out if r["existing"] == "TRUE"))
print("meets_rules:", Counter(r["meets_rules"] for r in out))
ins_list = ["permethrin", "deltamethrin", "alpha-cypermethrin", "lambda-cyhalothrin"]
print("existing rows per pyrethroid:", {i: sum(1 for r in existing if r["insecticide"] == i) for i in ins_list})
print("all rows per pyrethroid:", {i: sum(1 for r in out if r["insecticide"] == i) for i in ins_list})
ok = [r for r in out if r["meets_rules"] == "TRUE"]
print("meets_rules TRUE rows per pyrethroid:", {i: sum(1 for r in ok if r["insecticide"] == i) for i in ins_list})
print("new rows (existing FALSE) per pyrethroid:", {i: sum(1 for r in out if r["insecticide"] == i and r["existing"] == "FALSE") for i in ins_list})
by_trial = defaultdict(set)
for r in out:
    if r["N"] != "NA" or r["pct_printed"] != "NA":
        by_trial[r["trial"]].add(r["insecticide"])
ex_trial = defaultdict(set)
for r in existing:
    ex_trial[r["trial"]].add(r["insecticide"])
ex_trials = set(ex_trial)
gain = {t: sorted(by_trial[t] - ex_trial.get(t, set())) for t in by_trial if by_trial[t] - ex_trial.get(t, set())}
print("trials gaining a pyrethroid:", len(gain))
for t, v in gain.items():
    print("   ", t, v)
newly = [t for t in by_trial if t not in ex_trials]
print("trials newly covered (no existing row):", newly)
tri_ok = {r["trial"] for r in ok}
print("trials with >= 1 meets_rules TRUE row:", len(tri_ok))
UNPUB = {f"dual_w{k}" for k in [2, 4, 5, 6, 7, 8, 9, 11, 12, 13, 14, 15, 16, 17, 18]}
print("trials with no row meeting the rules (excluding the 15 unpublished):", [t for t in trials if t not in tri_ok and t not in UNPUB])
print("trials with no row at all (excluding the 15 unpublished):", [t for t in trials if t not in {r['trial'] for r in out} and t not in UNPUB])
print("not_used rows", len(NOT_USED))
