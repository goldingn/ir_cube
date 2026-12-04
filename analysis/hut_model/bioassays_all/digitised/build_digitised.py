# Builds digitised.csv (1 Dec 2026): pyrethroid WHO tube bioassays that the sources show only in figures.
# DATA ONLY: nothing is fitted. Readings come from the scripts in work/ (run_all.sh reruns them); see NOTES.txt.
# D = round(pct_used x N / 100), half up (the convention of data_bioassays_all.csv: 28.5 -> 29).
# N not printed or stated (Sanou 2026, Oruni 2024): N and D are NA with the % read in pct_used, flag N_not_printed (Nick,
# 4 Dec 2026; before, N = 50 by default). The number tested is imputed in the model data (bioassay_audit/impute_n.R).
# Run: python3 build_digitised.py
import csv
import os
from decimal import Decimal, ROUND_HALF_UP

HERE = os.path.dirname(os.path.abspath(__file__))
COLS = ["trial", "serves", "insecticide", "N", "D", "read_pct", "read_uncertainty_pp", "pct_used", "species", "period",
        "concentration", "test", "paper_id", "figure", "method", "counts_exact", "errorbar_counts", "flags", "notes"]


def dead(n, pct):
    return int((Decimal(n) * Decimal(str(pct)) / Decimal(100)).quantize(Decimal("1"), rounding=ROUND_HALF_UP))


ROWS = []


def row(trial, serves, ins, N, read, unc, species, period, conc, test, paper, figure, method, eb, flags, notes, used=None):
    used = read if used is None else used
    assert (N is None) == ("N_not_printed" in flags), (trial, ins)
    ROWS.append(dict(trial=trial, serves=serves, insecticide=ins, N="NA" if N is None else N, D="NA" if N is None else dead(N, used),
                     read_pct="%.2f" % read,
                     read_uncertainty_pp=unc, pct_used="%.2f" % used, species=species, period=period, concentration=conc, test=test,
                     paper_id=paper, figure=figure, method=method, counts_exact="FALSE", errorbar_counts=eb, flags=flags, notes=notes))


# ============================================================ Agbevo 2025, Fig. 2 (page 6), vector
PER = "during the hut trial period (three-site window Sep 2018 - Mar 2019)"
N_AG25 = "N: Methods 'approximately 100 female mosquitoes were tested in batches of 25' (100)."
row("agbevo2025_Cove", "agbevo2025_Cove", "permethrin", 100, 24.74, 0.02, "An. gambiae s.l. (F1)", PER, "0.75%", "WHO tube (cylinder)",
    "agbevo2025", "Fig. 2 (page 6), row 'Permethrin 0.75%', Benin bar (pink)", "vector", "24/97",
    "derived_D;N_approx;errorbar_N;new_pyrethroid",
    "Bar end 24.744% (fill path, outline path and error-bar centre agree; 300 dpi raster re-read 24.72). Not printed: the text gives "
    "permethrin only as 'approximately 15% in Cote d'Ivoire to 30% in Cameroon'. " + N_AG25 + " Error bar 16.14-33.34 (+-8.60) is a Wald "
    "interval with half-width rounded to 0.1; with the bar value it fits only 24/97.")
row("agbevo2025_Mbe", "agbevo2025_Mbe", "alpha-cypermethrin", 100, 13.90, 0.02, "An. gambiae s.l. (F1)", PER, "0.05%", "WHO tube (cylinder)",
    "agbevo2025", "Fig. 2 (page 6), row 'Alpha-cypermethrin 0.05%', Cote d'Ivoire bar (orange)", "vector", "16/115",
    "derived_D;N_approx;errorbar_N;text_figure_conflict;new_pyrethroid",
    "Bar end 13.902% (raster re-read 13.91). Not printed; the text range 'ranging from 17% in Benin to 41% in Cameroon' implies >= 17% "
    "for M'be, which the bar contradicts, but no M'be value is printed, so the bar is used. " + N_AG25 +
    " Error bar 7.60-20.20 (+-6.30) fits only 16/115 (Wald, half-width rounded to 0.1).")

# ============================================================ Agbevo 2024, Fig. 7 (page 12 image, 300 ppi), raster
SP = "An. gambiae s.l. (adults reared from larvae collected near the huts, Cove)"
N_AG24 = "N: Methods 'at least ~100 mosquitoes were exposed to each treatment ... in four replicates of ~25' (100)."
TXT = ("Results 'Monitoring susceptibility of the Cove vector population results': 'alpha-cypermethrin: 3-24%, deltamethrin: 3-28%' at all "
       "time points. The 2021 bars are the maxima (alpha 28.46, delta 23.88 read) - the text maxima swapped. Text rule applied: ")
row("dual_w20", "dual_w20", "alpha-cypermethrin", 100, 28.46, 0.15, SP,
    "2021: Agbevo 2024 12-month round (hut trial May-Sep 2021); dual_w20 pools Agbevo 2024 new arms May 2021 - Jul 2023",
    "0.05%", "WHO tube", "agbevo2024", "Fig. 7 (page 12), 'Alpha 1x', 12 months bar (pink)", "raster", "25/88 or 26/91",
    "derived_D;N_approx;errorbar_N;text_figure_conflict;text_value_used;new_row",
    "Bar top 28.46% (error-bar midpoint 28.40). " + TXT + "alpha 2021 = 24% (D from 24%). With the figure value D would be 28. " + N_AG24 +
    " Error bar 19.02-37.78 fits 25/88 or 26/91 (Wald).", used=24)
row("dual_w20", "dual_w20", "deltamethrin", 100, 23.88, 0.15, SP,
    "2021: Agbevo 2024 12-month round (hut trial May-Sep 2021); dual_w20 pools Agbevo 2024 new arms May 2021 - Jul 2023",
    "0.05%", "WHO tube", "agbevo2024", "Fig. 7 (page 12), 'Delta 1x', 12 months bar (pink)", "raster", "22/92",
    "derived_D;N_approx;errorbar_N;text_figure_conflict;text_value_used;new_row",
    "Bar top 23.88% (error-bar midpoint 23.94). " + TXT + "delta 2021 = 28% (D from 28%). With the figure value D would be 24. " + N_AG24 +
    " Error bar 15.25-32.64 fits only 22/92 (Wald).", used=28)
row("dual_w20", "dual_w20;dual_w21", "alpha-cypermethrin", 100, 3.98, 0.15, SP,
    "2022: Agbevo 2024 24-month round (hut trial Apr-Jun 2022); also inside dual_w21 (Fagbohoun 2026 24 m round, year assumed 2022)",
    "0.05%", "WHO tube", "agbevo2024", "Fig. 7 (page 12), 'Alpha 1x', 24 months bar (blue)", "raster", "4/97 to 4/101",
    "derived_D;N_approx;errorbar_N;new_row",
    "Bar top 3.98% (error-bar midpoint 3.98). Not printed (text range only). The same round's deltamethrin 1x bar (10.38%) is Syme 2023b "
    "Table S3's 96/10, already a dual_w20 row; Syme 2023b has no alpha-cypermethrin tube test, so this one is new. " + N_AG24 +
    " Error bar 0.05-7.91 fits 4 dead of 97-101 (Wald).")

# ============================================================ Sanou 2026 (preprint), Figure 2, raster (two copies read)
SP_T = ("An. gambiae s.l. (unfed F0 females, 2-5 days old, reared from larvae collected at the hut site; > 75% An. coluzzii in Tengrela)")
SP_F = ("An. gambiae s.l. (unfed F0 females, 2-5 days old, reared from larvae collected at the hut site; An. gambiae s.s., An. coluzzii "
        "and An. arabiensis mixed in Tiefora)")
PER_S = "{} (larvae collected during the hut trial rounds); trials late Aug - early Nov 2019, 2020 and 2021, pooled by site"
# (site, trial, species, year, insecticide, preprint read, published read, mean, ci_lo, ci_hi, rough Clopper-Pearson counts)
SAN = [
    ("Tengrela", "dual_w30", SP_T, 2019, "alpha-cypermethrin", 1.089, 1.088, 1.09, None, 3.54, "~3/245"),
    ("Tengrela", "dual_w30", SP_T, 2020, "alpha-cypermethrin", 2.906, 2.851, 2.88, 1.49, 4.80, "~13/460"),
    ("Tengrela", "dual_w30", SP_T, 2021, "alpha-cypermethrin", 2.682, 2.714, 2.70, 1.43, 4.60, "~13/479"),
    ("Tengrela", "dual_w30", SP_T, 2019, "deltamethrin", 1.801, 1.856, 1.83, None, 4.08, "~4/245"),
    ("Tengrela", "dual_w30", SP_T, 2020, "deltamethrin", 2.583, 2.650, 2.62, 1.35, 4.51, "~12/460"),
    ("Tengrela", "dual_w30", SP_T, 2021, "deltamethrin", 4.340, 4.370, 4.35, 2.38, 7.59, "~13/289"),
    ("Tiefora", "dual_w31", SP_F, 2019, "alpha-cypermethrin", 3.586, 3.581, 3.58, None, 10.90, "~3/80"),
    ("Tiefora", "dual_w31", SP_F, 2020, "alpha-cypermethrin", 9.236, 9.292, 9.26, 5.69, 15.01, "~16/170"),
    ("Tiefora", "dual_w31", SP_F, 2021, "alpha-cypermethrin", 8.615, 8.601, 8.61, 5.04, 13.94, "~16/182"),
    ("Tiefora", "dual_w31", SP_F, 2019, "deltamethrin", 9.971, 9.917, 9.94, 4.36, 19.77, "~7/70"),
    ("Tiefora", "dual_w31", SP_F, 2020, "deltamethrin", 13.696, 13.646, 13.67, 8.40, 20.15, "~20/148"),
    ("Tiefora", "dual_w31", SP_F, 2021, "deltamethrin", 21.423, 21.431, 21.43, 14.95, 29.08, "~30/140"),
]
for site, tr, sp, yr, ins, r1, r2, m, lo, hi, eb in SAN:
    colour = "green" if ins == "alpha-cypermethrin" else "teal"
    ci = ("lower end at 0" if lo is None else "%.2f" % lo) + "-%.2f" % hi
    row(tr, tr, ins, None, m, 0.25, sp, PER_S.format(yr), "0.05%", "WHO tube (cylinder)", "sanou2026",
        "Figure 2, %s facet, %d, %s bar (%s)" % (site, yr, "Alpha-cypermethrin" if ins == "alpha-cypermethrin" else "Deltamethrin", colour),
        "raster", eb + " (CP; method unconfirmed)", "N_not_printed;errorbar_N_rough;new_trial",
        "Bar top: preprint JPEG %.2f, published Sci Rep PNG %.2f; mean %.2f. N not printed, so N and D are NA. Error bar %s; a Clopper-Pearson "
        "interval of that width needs about the counts given, but the CI method does not reproduce the two printed chlorfenapyr CIs "
        "exactly (NOTES)." % (r1, r2, m, ci))

# ============================================================ Oruni 2024 (cited by Oruni 2026), Fig. 4 top row, raster
SP_O = "An. funestus s.l. (F1 progeny of indoor-resting females from four Mayuge villages, including Kigandalo, the hut village)"
MEANS = ("Oruni 2024 Methods: bioassays 'at all the time points except for November 2023', but Fig. 4 plots Nov-23 points and the Results "
         "averages (permethrin 1x 10.8%, alpha-cypermethrin 6.6%, deltamethrin 8.2%) equal the five-point means of the read values "
         "(10.84, 6.60, 8.21), not the four-point means without Nov-23 (13.55, 7.27, 9.82). Resolved by Nick (4 Dec 2026): Fig. 4 "
         "clearly has November 2023 data, so the Nov-23 tests are kept; the Methods sentence is a known inconsistency of the paper.")
CITE = "Oruni 2026 has no bioassay of its own; it cites Oruni 2024 (ref 36) for the site's resistance. N not printed, so N and D are NA."
# (time, insecticide, conc, marker read, polyline read, used read, error bar text)
ORU = [
    ("Nov 2023", "permethrin", "0.75%", 0.12, 0.03, 0.00, "no error bar (SEM 0)"),
    ("Nov 2023", "alpha-cypermethrin", "0.05%", 3.92, 3.93, 3.92, "error bar 1.23-6.64 (SEM-based)"),
    ("Nov 2023", "deltamethrin", "0.05%", 1.74, 1.74, 1.74, "error bar -0.25-3.73 (SEM-based)"),
    ("May 2023", "permethrin", "0.75%", 22.36, 22.33, 22.34, "error bar 8.23-36.42 (SEM-based)"),
    ("May 2023", "alpha-cypermethrin", "0.05%", 0.04, 0.03, 0.00, "no error bar (SEM 0)"),
    ("May 2023", "deltamethrin", "0.05%", 0.12, 0.03, 0.00, "no error bar (SEM 0)"),
]
for t, ins, conc, r1, r2, m, ebt in ORU:
    nov = t == "Nov 2023"
    per = ("Nov 2023 collection (F1 tested afterwards); hut trial 26 Aug - 18 Nov 2023 (Oruni 2026)" if nov else
           "May 2023 collection; before the hut trial (26 Aug - 18 Nov 2023, Oruni 2026)")
    zero = " On the 0 gridline: 0%." if m == 0 else ""
    row("dual_w28", "dual_w28", ins, None, m, 0.25, SP_O, per, conc, "WHO tube", "oruni2024",
        "Fig. 4, top row, %s panel, 1x (red) point at %s" % (ins.capitalize(), t[:3] + "-" + t[-2:]), "raster", "",
        "N_not_printed;cited_source;" + ("text_figure_conflict_resolved" if nov else "before_trial") + ";new_trial",
        "Point: marker centre %.2f, polyline vertex %.2f; %s.%s " % (r1, r2, ebt, zero) + CITE + (" " + MEANS if nov else ""))

with open(os.path.join(HERE, "digitised.csv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=COLS)
    w.writeheader()
    for r in ROWS:
        w.writerow(r)
print("digitised.csv:", len(ROWS), "rows")
for r in ROWS:
    print("  %-16s %-18s N %3s D %3s  read %6s  used %s" % (r["trial"], r["insecticide"], r["N"], r["D"], r["read_pct"], r["pct_used"]))
