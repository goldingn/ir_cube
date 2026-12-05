# Build the review page's data (src/data.json) and the observation key (src/observations.csv) from the rows first
# taken from joint_v3 (arms.csv, bioassays.csv, trials.csv) and the extraction files they were built from, plus the 2 Dec
# time-point overlay (time_points/, joint_v4/data_v6/changes.csv); since 4 Dec the values shown are the model data's
# (bioassay_audit/data_v7 since the second 4 Dec rebuild; before, joint_v4/data_v6: arms, bioassays, trials), with
# excluded rows kept and marked. A bioassay whose source prints no number tested shows N and dead as not printed, with the
# printed %, and the number the model imputes.
# Read-only on all data outside review_artifact/. Run: python3 build/build_data.py
import csv, json, os, re, glob, sys, datetime

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
D = os.environ.get("HUT_DIR", "analysis/hut_model")
CK = os.path.expanduser(os.environ.get("HUT_OUT", "~/ir_cube_checks/2026-11-30_epi_impact"))
sys.path.insert(0, HERE)
from papers_spec import PAPERS
import papers_spec
EXTRA = getattr(papers_spec, "EXTRA", {})
AGED_TABLE = getattr(papers_spec, "AGED_TABLE", {})

def rd(path):
    with open(path, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))

def num(x):
    if x in (None, "", "NA"):
        return None
    v = float(x)
    return int(v) if v == int(v) else v

def na(x):
    return None if x in (None, "", "NA") else x

arms = rd(f"{D}/joint_v3/arms.csv")
bios = rd(f"{D}/joint_v3/bioassays.csv")
trials = {r["trial"]: r for r in rd(f"{D}/joint_v3/trials.csv")}
V7 = f"{D}/bioassay_audit/data_v7"  # the model data shown (data_v6 - conditioned samples + imputed N)
trials.update({r["trial"]: r for r in rd(f"{V7}/trials.csv")})  # model data (Nash trial 13 year 2014)
pyr = [r for r in rd(f"{D}/joint_v2/data_pyr.csv") if r["source"] != "source"]
dt = rd(f"{D}/joint_v2/data_dual_trials.csv")
da = rd(f"{D}/joint_v2/data_dual_arms.csv")
comp = {r["comparison_id"]: r for r in rd(f"{D}/va/dual_ai_eht_comparisons.csv")}
pt = rd(f"{D}/pbo/data_pbo_trials.csv")
pa = rd(f"{D}/pbo/data_pbo_arms.csv")
ch_both = {r["row"]: r for r in rd(f"{D}/churcher2024_dual_ai_data_both_arms.csv")}
nash = [r for r in rd(f"{CK}/churcher_check/data/mosqnetefficacy_bioassay_eht_with_churcher2024_fit_flag.csv")
        if r["in_churcher2024_fit"] == "TRUE"]
meta = json.load(open(f"{HERE}/epmc_meta.json"))
supp = json.load(open(f"{HERE}/supp_links.json"))
pdf_pages = json.load(open(f"{HERE}/pdf_pages.json"))

# extraction rows (for printed % and notes)
ext_arms = []
for f in glob.glob(f"{D}/joint_v2/extract/*_arms.csv") + glob.glob(f"{D}/pbo/extract/*_arms.csv"):
    ext_arms += rd(f)
ext_arms += rd(f"{D}/va/dual_ai_eht_arms.csv")

def find_ext(key, trial_id, n, label=""):
    hits = [r for r in ext_arms if r["key"] == key and trial_id in (r["trial_id"] or "").split(";")
            and num(r["n_total"]) == n]
    if len(hits) > 1 and label:
        word = label.split()[0].lower()
        h2 = [r for r in hits if word in (r["net_label"] + r["net_product"]).lower()]
        hits = h2 or hits
    return hits[0] if hits else None

# --------------------------------------------------------------------------- hand text for Churcher's 51 rows
NASH_PAPER = {3: "asale2014", 4: "corbel2010", 5: "corbel2010", 6: "corbel2010", 7: "ketoh2018", 8: "koudou2011",
              9: "kweka2017", 10: "malima2013", 11: "malima2008", 12: "mosha2008", 13: "nguessan2016", 14: "ngufor2014a",
              15: "ngufor2017", 16: "ngufor2016stm", 17: "ngufor2014b", 18: "ngufor2014b", 21: "pennetier2013", 22: "toe2018",
              23: "toe2018", 24: "tungu2010", 26: "tungu2021", 27: "guillet2001", 33: "bayili2017", 34: "whopes2017",
              35: "tungu2021", 36: "unpub_pyr", 37: "unpub_pyr"}
NASH_HUT = {
    3: ("Results text (n 426); Table 2, 'Hut with LLIN', mortality 247 (58.0%)", "Printed directly."),
    4: ("Additional file 3: 'Total entered' and 'Overall mortality %' (Malanville)", "Dead derived by Nash: % x n."),
    5: ("Additional file 3: 'Total entered' and 'Overall mortality %' (Vallee du Kou)", "Dead derived by Nash: % x n."),
    6: ("Additional file 3: 'Total entered' and 'Overall mortality %' (Pitoa)", "Dead derived by Nash: % x n."),
    7: ("Table 5: 'Total females caught', 'Overall mortality' (count)", "Printed directly."),
    8: ("Additional file 1: total females caught, total females dead", "Printed directly."),
    9: ("Table 1: total caught; total dead (K) = immediate + delayed", "Printed directly; the printed % uses immediate deaths only."),
    10: ("Table 1 (caught) and Table 3 (dead), column 'Interceptor 0 W'", "Printed directly."),
    11: ("Table 2 (An. gambiae) / Table 3 (An. funestus), 'New Olyset': caught and % mortality", "Dead derived: % x n (62.7% x 177; 73.9% x 222)."),
    12: ("Mosha 2008 Table 2, p. 372: 196 caught, crude mortality 11.8%", "Dead derived: 11.8% x 196 = 23 (the same in Nash's database)."),
    13: ("Table 2 (n 631); 72 h dead from S1 Table dataset (138)", "24 h dead (125) is Nash's; not located in the paper."),
    14: ("Table 3, column 'LLIN': 'Total females caught' 108, 'Total dead' 68", "Printed directly."),
    15: ("Table 1 (n 175); Table 3 'N dead' after 24 h (20) and 72 h (45)", "Printed directly."),
    16: ("Ngufor 2016 Table 3, p. 6: total caught; no. of dead after 24 hours", "Printed directly."),
    17: ("Table 4 (first combined trial), column 'LLIN': 42 caught, 25 dead", "Printed directly."),
    18: ("Table 5 (second combined trial), column 'LLIN': 72 caught, 32 dead", "Printed directly."),
    21: ("Table 4: 'Total collected', 'Total dead'", "Printed directly."),
    22: ("Table S2 (Wiley Supporting Information; not obtained); n also in Gleave 2021 Table 7", "Nash's counts; dead not checked against the paper."),
    23: ("Table S2 (Wiley Supporting Information; not obtained); n also in Gleave 2021 Table 7", "Nash's counts; dead not checked against the paper."),
    24: ("Table 1: 'Total females caught', 'Total females dead'", "Printed directly."),
    26: ("Table 1 (n 94); Table 2 dead 24 h 14, 72 h 34", "24 h printed directly. 72 h: the model uses 35 (Churcher's public file); Table 2 prints 34."),
    27: ("Guillet 2001 Table 1, p. 108, column PermaNet: 69 total, 60 dead (85.5%)", "Printed directly."),
    33: ("Table 1 (n 519); mortality only in Fig. 2", "Dead 112 is Nash's (not printed in the paper)."),
    34: ("WHOPES report Table 2.2 (Cove study 2, Interceptor unwashed 11% at 24 h); n from Ngufor 2017", "Dead derived by Nash: 11% x 175 = 19."),
    35: ("Table 1 (n 80); Table 2 dead 24 h 10, 72 h 13", "Printed directly."),
    36: ("Unpublished (Rowland et al.)", "24 h from Churcher's Nash-format row; 72 h from the 2022 public pyrrole file (Orig_ID 112)."),
    37: ("Unpublished (Ngufor et al.)", "Churcher's data."),
}
NASH_BIO = {
    3: ("Table 1 (80 tested, 15 dead, 18.75%)", "Printed directly."),
    4: ("Table 1, % only (85%)", "n 100 is the nominal 4 x 25 (Methods); dead = % of 100."),
    5: ("Table 1, % only (23%)", "n 100 is the nominal 4 x 25 (Methods); dead = % of 100."),
    6: ("Table 1, % only (70%)", "n 100 is the nominal 4 x 25 (Methods); dead = % of 100."),
    7: ("Table 1 (N tested and %)", "Dead derived: % x N."),
    8: ("Results text, % only", "n not printed: Nash imputed n = 50; dead = % x 50."),
    9: ("Results text, % only", "n not printed; Nash entered n = 100."),
    10: ("Results, susceptibility paragraph (N = 351 / 401, 100%)", "Printed directly."),
    11: ("Table 1 (n tested, 24 h mortality 100%)", "Printed directly."),
    12: ("Mosha 2008 Results, Trial 1, p. 370: 96.0% (N=100) permethrin, 100% (N=100) deltamethrin", "Printed directly."),
    13: ("Results, 'WHO susceptibility tests' (8% permethrin, 12% deltamethrin)", "n not printed: Nash imputed n = 50."),
    14: ("Table 1 (99 tested, 43%)", "Dead derived: 43% x 99."),
    15: ("Additional file 1 Table S1 (permethrin 8/106, deltamethrin 10/103)", "Nash entered n = 100 (the paper has 106 and 103)."),
    16: ("Ngufor 2016 Results p. 3 (10% after 1 h); Methods p. 10 (four replicates of 25)", "N from the Methods (4 x 25); % printed."),
    17: ("Table 1 (VK5: 100 tested, 2%)", "Printed directly; the same test is used for trials 17 and 18."),
    18: ("Table 1 (VK5: 100 tested, 2%)", "Printed directly; the same test is used for trials 17 and 18."),
    21: ("Study-area text (22% permethrin, 2010)", "n not printed; Nash entered n = 100."),
    22: ("Results text and Fig. 1 (n and %)", "Dead derived: % x n."),
    23: ("Results text and Fig. 1 (n and %)", "Dead derived: % x n."),
    24: ("No test reported: statement that local An. gambiae are susceptible", "Nash imputed 50/50."),
    26: ("Results, 'Resistance status' (permethrin 56.7%, An. funestus)", "n not printed: Nash imputed n = 50."),
    33: ("Not printed in Bayili 2017 (Nash Database A1 trial 33)", "Source not located."),
    34: ("Not printed in the report; % equal Ngufor 2017 Table S1", "n not printed: Nash imputed n = 50."),
    35: ("Results, 'Resistance status' (permethrin 52.6%, An. funestus, trial 2)", "n not printed: Nash imputed n = 50."),
    36: ("Unpublished", "n imputed 50."),
    37: ("Unpublished", "Churcher's data."),
}

def nash_row(trial_no, n=None, d=None):
    rows = [r for r in nash if int(r["Trial_code"]) == trial_no]
    if n is not None:
        rows = [r for r in rows if int(r["N_total"]) == n and int(r["N_dead"]) == d] or rows
    return rows

INS_ABBR = {"permethrin": "per", "deltamethrin": "del", "alpha-cypermethrin": "alp", "lambda-cyhalothrin": "lam"}

def bio_id(trial, ins, n, d):
    return "BA-" + re.sub(r"[^A-Za-z0-9_\-.]", "_", trial) + f"-{INS_ABBR[ins]}-{n}-{d}"

def datasets_of(sources):
    out = set()
    for s in sources.split(" | "):
        if s.startswith("Churcher 51"): out.add("churcher51")
        elif s.startswith("new:"): out.add("newpyr")
        elif s.startswith("dual-AI"): out.add("dual")
        elif s.startswith("PBO"): out.add("pbo")
    return sorted(out)

def pct(d, n):
    return None if d is None or not n else round(100 * d / n, 1)

# --------------------------------------------------------------------------- observations: hut arms
arm_by_id = {a["arm_id"]: a for a in arms}
obs = {}
pyr_by_trial = {}
for r in pyr:
    pyr_by_trial.setdefault(r["trial"], []).append(r)

def species_of_arm(a):
    for s in a["sources"].split(" | "):
        if s.startswith("Churcher 51") or s.startswith("new:"):
            for r in pyr_by_trial.get(a["trial"], []):
                if int(r["N_h"]) == int(a["n"]):
                    return r["species"]
        if s.startswith("dual-AI arm"):
            k = s.split()[-1]
            x = next(r for r in da if r["k"] == k)
            j = next(r for r in dt if r["j"] == x["j"])
            c = comp.get(x["comparison_id"])
            return (c["species"] if c else None) or j["species_group"]
        if s.startswith("dual-AI"):
            tid = s.split(": ", 1)[1]
            j = [r for r in dt if (r["trial_id"] == tid or f"row {r['churcher_row']}" == tid) and int(r["n1"]) == int(a["n"])]
            if j:
                c = comp.get(j[0]["comparison_id"])
                return (c["species"] if c else None) or (None if j[0]["species_group"] == "unknown" else j[0]["species_group"])
        if s.startswith("PBO trial"):
            tid = s.split(": ", 1)[1]
            j = [r for r in pt if r["trial_id"] == tid and int(r["n1"]) == int(a["n"])]
            if j: return j[0]["species"]
        if s.startswith("PBO arm"):
            k = s.split()[-1]
            x = next(r for r in pa if r["k"] == k)
            return x["species"]
    return None

def short_species(s):
    if not s: return None
    s = re.sub(r"\s*\(.*$", "", s)
    s = re.sub(r"\s*females.*$", "", s)
    return s.strip()

for a in arms:
    aid = a["arm_id"]; n = int(a["n"]); d24 = num(a["d24"]); d72 = num(a["d72"])
    tr = trials[a["trial"]]
    o = dict(id=aid, kind="arm", type=a["type"], product=a["product"], pyrethroid=a["pyrethroid"], n=n, d24=d24, d72=d72,
             p24=pct(d24, n), p72=pct(d72, n), comparator=na(a["comparator"]), trial=a["trial"], site=tr["site"],
             year=num(tr["year"]), year_imputed=tr["year_imputed"] == "TRUE", records=int(a["records"]),
             sources=a["sources"], datasets=datasets_of(a["sources"]), species=short_species(species_of_arm(a)),
             where="", how="", printed="", note="", flags=[])
    first = a["sources"].split(" | ")[0]
    if first.startswith("Churcher 51"):
        t = int(first.split()[-1])
        o["where"], o["how"] = NASH_HUT[t]
        nr = nash_row(t, n, d24 if d24 is not None else d72)
        if nr:
            o["printed"] = f"Nash Database A1: N_total {nr[0]['N_total']}, N_dead {nr[0]['N_dead']} ({nr[0]['Perc_dead']}%), {nr[0]['Hut']} hut, {nr[0]['Nights_collected']} nights"
            o["nash"] = t
        if t in (4, 5, 6, 11, 34): o["flags"].append("derived count")
        if t in (36, 37): o["flags"].append("unpublished")
        if t in (13, 33): o["flags"].append("count not in paper")
        if t == 26: o["flags"].append("72 h differs from table")
        if t in (15, 34): o["flags"].append("duplicate trial (Nash 15 = 34)")
        if t in (22, 23): o["flags"].append("supplement table not checked")
        if t == 9: o["flags"].append("very small arm")
    elif first.startswith("new:"):
        tid = first.split(": ", 1)[1]
        r = [x for x in pyr_by_trial[tid] if int(x["N_h"]) == n][0]
        e = find_ext(r["key"], tid, n, a["product"]) or {}
        o["where"] = r["hut_source"]
        exact = e.get("counts_exact")
        o["how"] = "Printed directly." if exact == "TRUE" else "Derived (see note)."
        if e:
            bits = []
            if na(e.get("mort_24h_pct")): bits.append(f"{e['mort_24h_pct']}% at 24 h")
            if na(e.get("mort_72h_pct")): bits.append(f"{e['mort_72h_pct']}% at 72 h")
            o["printed"] = "Extraction: " + "; ".join(bits) if bits else ""
            o["note"] = e.get("notes", "")
        if exact == "FALSE": o["flags"].append("derived count")
    elif first.startswith("dual-AI arm"):
        k = first.split()[-1]
        x = next(r for r in da if r["k"] == k)
        if x["source"] == "Churcher 26" and x["counts"] == "Churcher digitised":
            cb = ch_both[x["churcher_row"]]
            o["where"] = f"Churcher 2024 dual-AI row {x['churcher_row']}: Fig. 1A circle (n and dead digitised)"
            o["how"] = f"Digitised; Churcher y = {float(cb['y']):.3f}."
            o["flags"] += ["unpublished", "digitised"]
        elif x["source"] == "Churcher 26" and x["key"] in ("", "NA"):
            o["where"] = "Churcher 2024 dual-AI row 5: 2022 public file 'pyrethroid-pyrrole nets April 2022_public.csv', Orig_ID 112 (not visible)"
            o["how"] = "Unpublished counts at 72 h."
            o["flags"].append("unpublished")
        else:
            c = comp[x["comparison_id"]]
            e = find_ext(x["key"], x["trial_id"], int(x["n2"]), x["dual_product"] or "") or {}
            o["where"] = c["dual_counts_source"]
            exact = e.get("counts_exact", c["counts_exact"])
            o["how"] = "Printed directly." if exact == "TRUE" else "Derived or approximate (see note)."
            if e:
                bits = []
                if na(e.get("mort_24h_pct")): bits.append(f"{e['mort_24h_pct']}% at 24 h")
                if na(e.get("mort_72h_pct")): bits.append(f"{e['mort_72h_pct']}% at 72 h")
                o["printed"] = ("Extraction: " + "; ".join(bits)) if bits else ""
                o["note"] = e.get("notes", "")
            else:
                o["note"] = c["notes"]
            if exact == "FALSE": o["flags"].append("derived count")
            if x["churcher_row"] not in ("", "NA"): o["churcher_row"] = x["churcher_row"]
        if "(assumed)" in a["product"]: o["flags"].append("product assumed")
    elif first.startswith("dual-AI"):
        tid = first.split(": ", 1)[1]
        j = [r for r in dt if (r["trial_id"] == tid or f"row {r['churcher_row']}" == tid) and int(r["n1"]) == n][0]
        if j["counts"] == "Churcher digitised":
            cb = ch_both[j["churcher_row"]]
            o["where"] = (f"Churcher 2024 dual-AI row {j['churcher_row']}: survival recovered from the saved fit "
                          f"(x = {float(cb['x']):.4f}); n {cb['n_pyr_source']}")
            o["how"] = f"Recovered: dead = x n; n from Fig. S3B bar ({cb['n_pyr_source']})."
            o["flags"] += ["unpublished", "recovered from fit"]
        else:
            c = comp[j["comparison_id"]]
            e = find_ext(j["key"], j["trial_id"], n, a["product"]) or {}
            o["where"] = c["pyr_counts_source"]
            exact = e.get("counts_exact", c["counts_exact"])
            o["how"] = "Printed directly." if exact == "TRUE" else "Derived or approximate (see note)."
            if e:
                bits = []
                if na(e.get("mort_24h_pct")): bits.append(f"{e['mort_24h_pct']}% at 24 h")
                if na(e.get("mort_72h_pct")): bits.append(f"{e['mort_72h_pct']}% at 72 h")
                o["printed"] = ("Extraction: " + "; ".join(bits)) if bits else ""
                o["note"] = e.get("notes", "")
            else:
                o["note"] = c["notes"]
            if exact == "FALSE": o["flags"].append("derived count")
            if j["churcher_row"] not in ("", "NA"): o["churcher_row"] = j["churcher_row"]
        if "(assumed)" in a["product"]: o["flags"].append("product assumed")
        if d72 is None and d24 is not None: o["flags"].append("24 h only (dual-AI arm 72 h)")
    elif first.startswith("PBO trial"):
        tid = first.split(": ", 1)[1]
        j = [r for r in pt if r["trial_id"] == tid and int(r["n1"]) == n][0]
        e = find_ext(j["key"], tid, n, a["product"]) or {}
        o["where"] = j["pyr_counts_source"]
        exact = j["pyr_counts_exact"]
        o["how"] = "Printed directly." if exact == "TRUE" else "Derived (see note)."
        if j["counts"].startswith("Churcher PBO sheet"): o["how"] = "Counts from Churcher 2024's PBO sheet (paper prints n or % only)."
        if j["counts"].startswith("Nash A2"): o["how"] = "Counts from Nash 2021 Database A2; checked against the paper in the full-text check (4 Dec, see below)."
        if e:
            bits = []
            if na(e.get("mort_24h_pct")): bits.append(f"{e['mort_24h_pct']}% at 24 h")
            if na(e.get("mort_72h_pct")): bits.append(f"{e['mort_72h_pct']}% at 72 h")
            o["printed"] = ("Extraction: " + "; ".join(bits)) if bits else ""
            o["note"] = e.get("notes", "")
        if exact == "FALSE": o["flags"].append("derived count")
        if j["counts"].startswith("Churcher PBO sheet") or j["counts"].startswith("Nash A2"): o["flags"].append("compiled counts only")
    elif first.startswith("PBO arm"):
        k = first.split()[-1]
        x = next(r for r in pa if r["k"] == k)
        e = find_ext(x["key"], x["trial_id"], n, x["pbo_product"]) or {}
        o["where"] = x["pbo_counts_source"]
        exact = x["pbo_counts_exact"]
        o["how"] = "Printed directly." if exact == "TRUE" else "Derived (see note)."
        if "COUNTS FROM: Churcher" in x["pbo_counts_source"]: o["how"] = "Counts from Churcher 2024's PBO sheet (paper prints n or % only)."
        if x["key"] == "adeogun2012": o["how"] = "Counts from Nash 2021 Database A2; checked against the paper in the full-text check (4 Dec, see below)."
        bits = []
        if e:
            if na(e.get("mort_24h_pct")): bits.append(f"{e['mort_24h_pct']}% at 24 h")
            if na(e.get("mort_72h_pct")): bits.append(f"{e['mort_72h_pct']}% at 72 h")
        o["printed"] = ("Extraction: " + "; ".join(bits)) if bits else ""
        o["note"] = x["pbo_notes"]
        if x["churcher_match"] not in ("", "NA"): o["churcher_row"] = f"PBO sheet {x['churcher_row']} ({x['churcher_match']})"
        if exact == "FALSE": o["flags"].append("derived count")
        if x["pyrethroid_differs"] == "TRUE": o["flags"].append("pyrethroid differs from comparator")
        if "COUNTS FROM: Churcher" in x["pbo_counts_source"] or x["key"] == "adeogun2012": o["flags"].append("compiled counts only")
    # extra notes from other records of the same arm
    others = a["sources"].split(" | ")[1:]
    if others:
        o["also_in"] = others
    if int(a["records"]) > 1: o["flags"].append(f"same arm in {a['records']} datasets")
    if o["year_imputed"]: o["flags"].append("year imputed")
    if n < 20: o["flags"].append("very small arm") if "very small arm" not in o["flags"] else None
    obs[aid] = o

# --------------------------------------------------------------------------- observations: bioassays
dt_b = {r["trial_id"]: r for r in dt if r["trial_id"] not in ("", "NA")}
pt_b = {r["trial_id"]: r for r in pt}
bio_ids = {}
for b in bios:
    N, Dd = int(b["N"]), int(b["D"])
    bid = bio_id(b["trial"], b["insecticide"], N, Dd)
    tr = trials[b["trial"]]
    o = dict(id=bid, kind="bioassay", trial=b["trial"], insecticide=b["insecticide"], N=N, D=Dd, pct=pct(Dd, N),
             site=tr["site"], year=num(tr["year"]), year_imputed=tr["year_imputed"] == "TRUE", sources=b["source"],
             datasets=datasets_of(b["source"].replace("dual-AI:", "dual-AI").replace("PBO:", "PBO")),
             where="", how="", printed="", note="", flags=[], species=None, test=None)
    src = b["source"]
    if src.startswith("Churcher 51"):
        t = int(src.split()[-1])
        o["where"], o["how"] = NASH_BIO[t]
        rows = [r for r in nash_row(t) if r["Bioassay_N_tested"] and int(r["Bioassay_N_tested"]) == N and int(r["Bioassay_N_dead"]) == Dd]
        if rows:
            r = rows[0]
            o["printed"] = (f"Nash Database A1: {r['Bioassay_type'] or 'type not given'} {r['Bioassay_insecticide']} {r['conc']}%, "
                            f"N_known {r['Bioassay_N_known']}, mortality {r['Bioassay_mort']}%")
            o["species"] = r["Species"]; o["test"] = "WHO tube" if r["Bioassay_type"] == "WHO" else (r["Bioassay_type"] or None)
            if r["Bioassay_N_known"] == "0": o["flags"].append("n imputed (50)")
        if t in (36, 37): o["flags"].append("unpublished")
        if t == 33: o["flags"].append("source not located")
        if t in (17, 18): o["flags"].append("same test in two trials")
        if t == 24: o["flags"].append("statement, not a test")
        if t == 15: o["flags"].append("n differs from paper")
        if t in (15, 34): o["flags"].append("duplicate trial (Nash 15 = 34)")
        if t in (7, 14, 22, 23): o["flags"].append("derived count")
    elif src.startswith("new:"):
        tid = src.split(": ", 1)[1]
        r = pyr_by_trial[tid][0]
        o["where"] = r["bioassay_source"]
        o["how"] = "Printed directly." if r["bioassay_n_default"] == "FALSE" else "n not printed: n set as stated."
        o["printed"] = r["bioassay"]
        o["note"] = r["flags"] if r["flags"] not in ("", "NA") else ""
        m = re.match(r"(WHO tube|WHO bottle|CDC bottle)", r["bioassay"]); o["test"] = m.group(1) if m else None
        o["species"] = r["species"]
        if r["bioassay_n_default"] == "TRUE": o["flags"].append("n assumed (about 100)")
        if "derived" in (r["flags"] or ""): o["flags"].append("derived count")
        if tid.startswith("hughes2020"): o["flags"].append("same test in two trials")
    else:
        tid = src.split(": ", 1)[1]
        j = dt_b.get(tid) if src.startswith("dual-AI") else pt_b.get(tid)
        o["where"] = (j["b_source_detail"] or "").replace("paper ", "", 1)
        if j.get("b_source") == "other published source" or "other source" in (j["b_source_detail"] or ""):
            o["flags"].append("from another paper")
        o["how"] = j["b_note"] if j["b_note"] not in ("", "NA") else "Printed directly."
        o["printed"] = f"{j['b_test'] if j['b_test'] not in ('', 'NA') else 'test not named'}, {j['b_insecticide']}, {j['b_species']}: " + \
                       (f"{j['b_n']} tested, " if j["b_n"] not in ("", "NA") else "n not printed, ") + f"{j['b_pct']}% ({j['b_year']})"
        o["species"] = j["b_species"]; o["test"] = na(j["b_test"])
        if j["b_n_default"] == "TRUE": o["flags"].append("n default 50")
    if o["year_imputed"]: o["flags"].append("year imputed")
    obs[bid] = o
    bio_ids[(b["trial"], b["insecticide"], N, Dd)] = bid

# --------------------------------------------------------------------------- re-extraction of all four pyrethroids (1 Dec 2026)
# bioassays_all/data_bioassays_all.csv: each existing row keeps its id and the model's values, with the re-check in its
# note and flags; rows new to the data (the trial's other pyrethroids) are added as candidates, placed after their
# trial's bioassays in the source's table (below, with the papers)
ALL = rd(f"{D}/bioassays_all/data_bioassays_all.csv")
def agent_flags(x):
    return [f.replace("_", " ") for f in (x or "").split(";") if f.strip() and f not in ("new_pyrethroid", "new_row")]
new_bio = []
matched = set()
# extraction rows added by Nick's decisions of 4 Dec (bioassay_audit/fulltext_decisions/new_bioassays.csv): shown in their
# paper's own added table (ADDED_GROUPS below), flagged "added 4 Dec"
ROWS_4DEC = {int(k) for r in rd(f"{D}/bioassay_audit/fulltext_decisions/new_bioassays.csv")
             for k, t in zip(r["extraction_rows"].split("+"), r["test_id"].split("+")) if t != r["replaces"]}
# a new or digitised row whose N is not printed keeps the id it was given on 1 Dec (when N was entered as 50): the model
# data's test_id of the row built from it, or for a test the model data drop, data_v5's decision key
SRC_ROW = r"(?:bioassays_all|digitised) row \d+"
ext_id = {}
for r in rd(f"{V7}/decisions.csv"):
    if r["table"] == "bioassays" and r["key"].startswith("BA-") and "+" not in r["key"]:
        for k in re.findall(SRC_ROW, r["note"]):
            ext_id[k] = r["key"]
for b in rd(f"{V7}/bioassays.csv"):
    parts = b["test_id"].split("+")
    for i, k in enumerate(re.findall(SRC_ROW, b["source"])):
        ext_id[k] = parts[i] if len(parts) > 1 else b["test_id"]
def not_printed_text(r):
    return (f"The source prints {r['pct_printed']}% mortality but not the number tested, so the extraction records N and "
            "dead as not printed (Nick, 4 Dec). ")
for k_row, r in enumerate(ALL, start=1):
    if r["existing"] == "TRUE":
        m = re.search(r"EXISTING: ([a-z-]+) N (\d+), D (\d+)", r["notes"])
        key = (r["trial"], m.group(1), int(m.group(2)), int(m.group(3))) if m else \
              (r["trial"], r["insecticide"], int(float(r["N"])), int(float(r["D"])))
        bid = bio_ids.get(key)
        if bid is None or bid in matched:
            raise SystemExit(f"re-extraction row not matched once: {key}")
        matched.add(bid)
        o = obs[bid]
        if "N_not_printed" in r["flags"]:  # shown as not printed, with the printed % (the model's value: below)
            o["N"], o["D"], o["pct"] = None, None, num(r["pct_printed"])
            o["flags"] = [f for f in o["flags"] if f not in ("n imputed (50)", "n default 50", "derived count")] + ["N not printed"]
            o["how"] = "Not printed: the source gives the % mortality only."
            o["note"] = (f"Re-check (1 Dec; 4 Dec): {not_printed_text(r)}" + r["notes"] + (" " + o["note"] if o["note"] else "")).strip()
        elif r["agrees_with_existing"] == "FALSE":
            got = f"{r['insecticide']} {r['N']}/{r['D']}".replace(".0/", "/") if r["N"] not in ("", "NA") else "no usable count"
            o["flags"].append("re-check: source differs")
            o["note"] = (f"Re-check (1 Dec): source gives {got}. " + r["notes"] + (" " + o["note"] if o["note"] else "")).strip()
        elif r["agrees_with_existing"] in ("", "NA"):
            o["flags"].append("re-check: not checkable")
            o["note"] = ("Re-check (1 Dec): " + r["notes"] + (" " + o["note"] if o["note"] else "")).strip()
        if r["meets_rules"] == "FALSE": o["flags"].append(f"fails WHO tube rule ({r['test']})")
        continue
    unprinted = "N_not_printed" in r["flags"]
    if (r["N"] in ("", "NA") or r["D"] in ("", "NA")) and not unprinted:
        continue
    N, Dd = (None, None) if unprinted else (int(float(r["N"])), int(float(r["D"])))
    tr = trials[r["trial"]]
    bid = ext_id[f"bioassays_all row {k_row}"] if unprinted else bio_id(r["trial"], r["insecticide"], N, Dd)
    if bid in obs:
        raise SystemExit(f"new bioassay id clashes: {bid}")
    late = k_row in ROWS_4DEC
    fl = (["added 4 Dec"] if late else ["new 1 Dec: other pyrethroid"]) + agent_flags(r["flags"])
    if r["meets_rules"] != "TRUE": fl.append("rules not confirmed" if r["meets_rules"] in ("", "NA") else f"fails rule ({r['test']})")
    obs[bid] = dict(id=bid, kind="bioassay", trial=r["trial"], insecticide=r["insecticide"], N=N, D=Dd,
                    pct=num(r["pct_printed"]) if unprinted else pct(Dd, N),
                    site=tr["site"], year=num(tr["year"]), year_imputed=tr["year_imputed"] == "TRUE",
                    sources=f"{'full-text check 4 Dec' if late else 're-extraction 1 Dec'}: {r['paper_id']}",
                    datasets=sorted({d for o2 in obs.values() if o2["trial"] == r["trial"] for d in o2["datasets"]}),
                    where=r["counts_source"],
                    how="Not printed: the source gives the % mortality only." if unprinted else
                        "Printed directly." if r["counts_exact"] == "TRUE" else "Derived or n assumed (see note).",
                    printed=f"{r['test']}, {r['concentration']}, {r['species']}, {r['period']}",
                    note=(not_printed_text(r) if unprinted else "") + r["notes"], flags=fl + (["N not printed"] if unprinted else []),
                    species=r["species"], test=r["test"], added="2026-12-04" if late else "2026-12-01")
    if late:
        obs[bid]["datasets"] = sorted(set(obs[bid]["datasets"]) | {"fulltext"})
        obs[bid]["changed_at"], obs[bid]["changed_label"] = None, None  # set by decided() in the model-data block
    new_bio.append((r["paper_id"], bid))
# digitised figure-only bioassays (bioassays_all/digitised/, 1 Dec 2026): ids carry the row number ("-dig<k>")
# because one trial can have several tests with the same counts; each shows its marked figure crop
DIG = rd(f"{D}/bioassays_all/digitised/digitised.csv")
DIG_PAPER = {}  # until 4 Dec Oruni 2024's tests were listed under Oruni 2026; now under their own paper
def dig_crop(r):
    if r["paper_id"] == "sanou2026":
        return "sanou2026_Fig2-" + ("Tengrela" if "Tengrela" in r["figure"] else "Tiefora") + ".png"
    if r["paper_id"] == "oruni2024":
        return f"oruni2024_Fig4-{r['insecticide']}.png"
    return {"agbevo2025": "agbevo2025_Fig2.png", "agbevo2024": "agbevo2024_Fig7.png"}[r["paper_id"]]
for k, r in enumerate(DIG, start=1):
    unprinted = "N_not_printed" in r["flags"]  # since 4 Dec: N, D shown as not printed with the % read (model: imputed)
    N, Dd = (None, None) if unprinted else (int(float(r["N"])), int(float(r["D"])))
    tr = trials[r["trial"]]
    bid = ext_id[f"digitised row {k}"] if unprinted else bio_id(r["trial"], r["insecticide"], N, Dd) + f"-dig{k}"
    serves = [t for t in r["serves"].split(";") if t != r["trial"]]
    fl = ["digitised 1 Dec"] + agent_flags(r["flags"]) + ([f"also serves {', '.join(serves)}"] if serves else [])
    obs[bid] = dict(id=bid, kind="bioassay", trial=r["trial"], insecticide=r["insecticide"], N=N, D=Dd,
                    pct=num(r["pct_used"]) if unprinted else pct(Dd, N),
                    site=tr["site"], year=num(tr["year"]), year_imputed=tr["year_imputed"] == "TRUE",
                    sources=f"digitised 1 Dec: {r['paper_id']}",
                    datasets=sorted({d for o2 in obs.values() if o2["trial"] == r["trial"] for d in o2["datasets"]}),
                    where=r["figure"],
                    how=f"Digitised ({r['method']} figure): read {r['read_pct']}% (reading uncertainty {r['read_uncertainty_pp']} "
                        f"points); used {r['pct_used']}%; " + ("N not printed (since 4 Dec: N and dead not printed; the model imputes N)"
                        if unprinted else "dead = round(% x N), N by the rule") + f" (error bars imply {r['errorbar_counts'] or 'nothing'}).",
                    printed=f"{r['test']}, {r['concentration']}, {r['species']}, {r['period']}", note=r["notes"], flags=fl,
                    species=r["species"], test=r["test"], added="2026-12-01", img=f"digitised/{dig_crop(r)}")
    new_bio.append((DIG_PAPER.get(r["paper_id"], r["paper_id"]), bid))
missing_existing = [b for b in bio_ids.values() if b not in matched]
if missing_existing:
    raise SystemExit(f"existing bioassays without a re-extraction row: {missing_existing}")
print("re-extraction:", len(matched), "existing rows matched;", len(new_bio), "new rows")

# --------------------------------------------------------------------------- observations: untreated and field-aged arms
# (untreated/data_untreated_arms.csv and data_aged_arms.csv, added 1 Dec 2026; ids U... and G...)
UNT = rd(f"{D}/untreated/data_untreated_arms.csv")
AGED = rd(f"{D}/untreated/data_aged_arms.csv")
def flag_list(x):
    return [f.strip() for f in (x or "").split(";") if f.strip()]
def how_text(exact, flags, where):
    if not exact: return "Derived or compiled (see note)."
    if any("compil" in f or f == "unpublished" for f in flags): return "From a compilation or unpublished file (see Where); not checkable in a paper."
    if any("dataset" in f for f in flags) or re.search(r"dataset|S1 Data|summed|sum of|re-?summed", where, re.I): return "Summed from the authors' dataset (see Where)."
    return "Printed directly." 
for u in UNT:
    n = int(u["n"]); d24 = num(u["d24"]); d72 = num(u["d72"]); tr = trials[u["trial"]]
    serves = u["treated_arms"].split()
    ds = sorted({d for a in serves for d in obs[a]["datasets"]} | {"untreated"})
    sp = next((obs[a]["species"] for a in serves if obs[a]["species"] not in (None, "", "NA", "unknown")), None) or u["species"] or None
    exact = u["counts_exact"] == "TRUE"
    fl = flag_list(u["flags"])
    if not exact and not any("derived" in f for f in fl): fl.append("derived count")
    if u["agrees_with_compiled"] == "FALSE": fl.append("differs from compiled value")
    if n < 20: fl.append("very small arm")
    if (d72 if d72 is not None else d24) is not None and (d72 if d72 is not None else d24) / n > 0.10 and \
            not any("> 10%" in f or "high control" in f for f in fl): fl.append("control mortality > 10%")
    obs[u["arm_id"]] = dict(id=u["arm_id"], kind="arm", type="untreated", product="Untreated net", pyrethroid="none", n=n,
                            d24=d24, d72=d72, p24=pct(d24, n), p72=pct(d72, n), comparator=None, trial=u["trial"], site=tr["site"],
                            year=num(tr["year"]), year_imputed=tr["year_imputed"] == "TRUE", records=1, sources=u["source"],
                            datasets=ds, species=short_species(sp), where=u["counts_source"],
                            how=how_text(exact, fl, u["counts_source"]),
                            printed="Compiled or earlier extraction: " + u["compiled_candidate"], note=u["notes"], flags=fl,
                            serves=serves, hut=u["hut_design"] if u["hut_design"] != "NA" else None, added="2026-12-01",
                            unt_paper=u["paper_id"])
for g in AGED:
    n = int(g["n"]); d24 = num(g["d24"]); d72 = num(g["d72"]); tr = trials[g["trial"]]
    ref = g["ref_new_arm"]
    fl = flag_list(g["flags"])
    if g["counts_exact"] == "FALSE" and not any("derived" in f for f in fl): fl.append("derived count")
    if g["agrees_with_extraction"] == "FALSE": fl.append("differs from earlier extraction")
    if n < 50: fl.append("small arm (n < 50)")
    obs[g["arm_id"]] = dict(id=g["arm_id"], kind="arm", type=g["type"], product=g["product"], pyrethroid=g["pyrethroid"], n=n,
                            d24=d24, d72=d72, p24=pct(d24, n), p72=pct(d72, n), comparator=None, trial=g["trial"], site=tr["site"],
                            year=num(tr["year"]), year_imputed=tr["year_imputed"] == "TRUE", records=1, sources=g["source"],
                            datasets=sorted(set(obs[ref]["datasets"]) | {"aged"}), species=short_species(g["species"]),
                            where=g["counts_source"], how=how_text(g["counts_exact"] == "TRUE", fl, g["counts_source"]),
                            printed="", note=g["notes"], flags=fl, months=int(g["months"]), ref_new=ref,
                            untreated=None if g["untreated_arm"] == "NA" else g["untreated_arm"],
                            tested_when=g["tested_when"] or None, holes=g["holes"] or None, added="2026-12-01",
                            aged_paper=g["paper_id"], model_comparator=g["comparator"])

# --------------------------------------------------------------------------- 24 h / 72 h time points (2 Dec 2026)
# time_points/*.csv: the 24 h and 72 h re-extraction, one row per arm (arm_id = the page's id where the arm is here);
# joint_v4/data_v6/changes.csv: the model-data changes Nick decided on 2 Dec (field d24/d72, or "row" = dropped).
# Each touched row keeps its id; it gets `tp` (status and source), `changes` (page value -> new value) or `dropped`,
# a "new 2 Dec" flag, and the dataset tag "tp" (filter chip). The page warns when a row Nick marked before
# TP_DATE has changed ("changed after your review"), without touching his mark.
TP_DATE = "2026-12-02"
TP_FILES = [f"{D}/time_points/time_points_primary.csv", f"{D}/time_points/time_points_churcher.csv"]
CHANGES = f"{V7}/changes.csv"  # = data_v6's (2 Dec) plus the 4 Dec imputations (field N/D: the model-data block below)
TP_IMG = {"dual_w1": ("digitised/camara2018_Fig3.jpg", "Camara 2018 Fig. 3 (the 24 h and 72 h bars read for these counts)")}
STATUS_TEXT = {"reported": "printed in the paper or summed from its published dataset",
               "reported (24 h only)": "the source reports 24 h only",
               "derived from dataset": "derived from the authors' per-mosquito dataset",
               "figure read": "read from a figure (approximate)",
               "not reported": "not reported (checked: see Where checked)"}
tp_rows = {}
for f in TP_FILES:
    for r in rd(f):
        if r["arm_id"]: tp_rows[r["arm_id"]] = r
chg = {}
for r in rd(CHANGES):
    if r["field"] == "N/D" or r["source"].startswith("Nick 4 Dec ("): continue  # 4 Dec decisions: model-data block below
    chg.setdefault(r["arm_id"], []).append(r)
for aid in sorted(set(tp_rows) | set(chg)):
    if aid not in obs:
        raise SystemExit(f"time-point row for an id not on the page: {aid}")
    o = obs[aid]; r = tp_rows.get(aid)
    if r:
        o["tp"] = dict(status=r["d24_status"], status_text=STATUS_TEXT.get(r["d24_status"], r["d24_status"]),
                       n=num(r["n"]), d0=num(r.get("d_immediate")), d24=num(r["d24"]), d72=num(r["d72"]),
                       source=r["source"], notes=r["notes"], paper=r.get("paper") or r.get("source_paper") or None)
        if r["trial"] in TP_IMG: o["img"], o["img_label"] = TP_IMG[r["trial"]]
    for c in chg.get(aid, []):
        if c["field"] == "row":
            o["dropped"] = c["source"]
            continue
        f = c["field"]; new = num(c["new"]); old_page = o[f]
        o.setdefault("changes", []).append(dict(field=f, old=old_page, old_model=num(c["old"]), new=new, source=c["source"]))
        o[f] = new
        o["p24" if f == "d24" else "p72"] = pct(new, o["n"])
    if o.get("changes") or o.get("tp"):
        o["changed_at"] = TP_DATE
        if o.get("changes"): o["flags"].append("new 2 Dec")
        elif r and r["d24_status"] == "not reported": o["flags"].append("2 Dec: 24 h not reported")
        o["datasets"] = sorted(set(o["datasets"]) | {"tp"})
print("time points:", sum("tp" in o for o in obs.values()), "rows with status;", sum("changes" in o for o in obs.values()),
      "rows with changed values;", sum("dropped" in o for o in obs.values()), "dropped")

# --------------------------------------------------------------------------- model data: bioassay_audit/data_v7 (4 Dec 2026)
# The values shown are the model data's (data_v7 = data_v6 without the conditioned-sample bioassays, with the number
# tested imputed where the source prints none). A row not in data_v7 stays listed with `dropped` (the reason, from
# changes.csv, decisions.csv or the bioassay audit); a value the model data changed gets a `changes` entry (shown value ->
# model value, with the decision's note); a test the model pools with its sibling-species test gets `pooled`. A bioassay
# whose N is imputed (flag N_imputed) shows N and dead as not printed with the printed %, `imputed` (the model's N and
# dead) and `changes` entries. Ids unchanged. Dataset tags "excluded", "changed" and "nimp" (N not printed).
# Rows changed by the second 4 Dec rebuild carry `changed_at` (UTC, for the "changed after your review" check against
# the marks' times) and `changed_label` (the time shown, AWST).
REBUILT = datetime.datetime.now(datetime.timezone.utc).replace(microsecond=0)
REBUILT_AT = REBUILT.strftime("%Y-%m-%dT%H:%M:%SZ")
REBUILT_LABEL = (REBUILT + datetime.timedelta(hours=8)).strftime("%-d %b %Y %H:%M AWST")
# rows changed by the 4 Dec data_v7 rebuilds (conditioned-sample drops, N not printed) keep the time of that rebuild, so a
# later rebuild does not flag marks made since then; REBUILT_AT is for rows this build changes (full-text check below)
V7_AT, V7_LABEL = "2026-12-04T06:46:43Z", "4 Dec 2026 14:46 AWST"
FT_AT, FT_LABEL = "2026-12-04T07:56:53Z", "4 Dec 2026 15:56 AWST"  # the full-text check build (rows in FULLTEXT below)
D4_AT, D4_LABEL = "2026-12-04T08:47:32Z", "4 Dec 2026 16:47 AWST"  # the build with Nick's 4 Dec decisions and cited sources
# Nick's decisions on the full-text check (4 Dec, afternoon; bioassay_audit/fulltext_decisions/): values set, rows added.
# Every row they touch gets changed_at = that build (D4_AT), the flag "Nick's decision 4 Dec" and the dataset "fulltext".
FD = f"{D}/bioassay_audit/fulltext_decisions"
def fd_src(r):
    return f"{r['decision']}: '{r['quote']}' ({r['location']})"
FD_SET = {(r["key"], r["field"]): r for r in rd(f"{FD}/set.csv")}
FD_BIO = {r["test_id"]: r for r in rd(f"{FD}/new_bioassays.csv")}
def decided(o):
    o["changed_at"], o["changed_label"] = D4_AT, D4_LABEL
    if "Nick's decision 4 Dec" not in o["flags"]: o["flags"].append("Nick's decision 4 Dec")
    o["datasets"] = sorted(set(o["datasets"]) | {"fulltext"})
V6 = V7  # the variable names below date from the data_v6 rebuild
v6_arms = {r["arm_id"]: r for r in rd(f"{V6}/arms.csv")}
v6_bios = rd(f"{V6}/bioassays.csv")
v6_dec = rd(f"{V6}/decisions.csv")
v6_prev = {r["test_id"]: r for r in rd(f"{D}/joint_v4/data_v6/bioassays.csv")}
imputed = {r["arm_id"]: r for r in rd(CHANGES) if r["field"] == "N/D"}
audit = {r["test_id"]: r for r in rd(f"{D}/bioassay_audit/audit.csv")}
src_pct = {f"bioassays_all row {k}": (r["pct_printed"], "prints") for k, r in enumerate(ALL, start=1) if r["pct_printed"] not in ("", "NA")}
src_pct.update({f"digitised row {k}": (r["pct_used"], "figure") for k, r in enumerate(DIG, start=1) if "N_not_printed" in r["flags"]})
def v6_note(key, starts):
    r = next((x for x in v6_dec if x["key"] == key and x["change"].startswith(starts)), None)
    if r is None:
        raise SystemExit(f"no data_v6 decision for {key} ({starts})")
    return f"data_v5 rule {r['rule']}, {r['change']}: {r['note']}"
def v6_change(o, f, new, source):
    o.setdefault("changes", []).append(dict(field=f, old=o[f], old_model=o[f], new=new, source=source))
    o[f] = new
for r in rd(f"{FD}/new_arms.csv"):  # arms added by Nick's decisions (not in joint_v3)
    a = v6_arms[r["arm_id"]]; tr = trials[r["trial"]]; n = int(a["n"]); d24 = num(a["d24"]); d72 = num(a["d72"])
    peers = [o2 for o2 in obs.values() if o2["trial"] == r["trial"] and o2["kind"] == "arm"]
    obs[r["arm_id"]] = dict(id=r["arm_id"], kind="arm", type=a["type"], product="Untreated net" if a["type"] == "untreated" else a["product"],
                            pyrethroid="none" if a["type"] == "untreated" else a["pyrethroid"], n=n, d24=d24, d72=d72,
                            p24=pct(d24, n), p72=pct(d72, n), comparator=None, trial=r["trial"], site=tr["site"], year=num(tr["year"]),
                            year_imputed=tr["year_imputed"] == "TRUE", records=1, sources=a["sources"],
                            datasets=sorted({"fulltext", "pbo" if r["trial"].startswith("pbo_") else "dual"} |
                                            ({"untreated"} if a["type"] == "untreated" else set())),
                            species=next((o2["species"] for o2 in peers if o2["species"]), None) or
                                    ("An. arabiensis" if r["trial"] == "pbo_alou2026_Lupiro" else None),
                            where=r["location"], how="Derived (see note)." if "derived" in r["flags"] else "Printed directly.",
                            printed=r["quote"], note=r["decision"] + ".", flags=["added 4 Dec"] + [f for f in r["flags"].split(";") if f],
                            added="2026-12-04", fulltext=f"Added by Nick's decision (4 Dec): {r['decision']}. Source: '{r['quote']}' ({r['location']}).")
    if a["type"] == "untreated":
        obs[r["arm_id"]]["serves"] = [x["arm_id"] for x in rd(f"{FD}/new_arms.csv") if x["trial"] == r["trial"] and x["type"] != "untreated"]
    decided(obs[r["arm_id"]])
for (key, f), r in FD_SET.items():  # trial-level values (year, year imputed): a change entry on every row of the trial
    if r["table"] != "trials": continue
    for o in obs.values():
        if o["trial"] != key: continue
        old, new = (num(r["old"]), num(r["new"])) if f == "year" else (r["old"] == "TRUE", r["new"] == "TRUE")
        assert o[f] == new, (o["id"], f, o[f])
        o.setdefault("changes", []).append(dict(field=f, old=old, old_model=old, new=new, source=fd_src(r)))
        decided(o)
for aid, o in obs.items():
    if o["kind"] != "arm": continue
    a = v6_arms.get(aid)
    if a is None:
        o.setdefault("dropped", v6_note(aid, "dropped"))
        continue
    for f in ("n", "d24", "d72"):
        if (aid, f) in FD_SET:
            assert num(FD_SET[aid, f]["new"]) == num(a[f]), (aid, f)
            v6_change(o, f, num(a[f]), fd_src(FD_SET[aid, f])); decided(o)
        elif num(a[f]) != o[f]:
            v6_change(o, f, num(a[f]), v6_note(aid, f))
    o["p24"], o["p72"] = pct(o["d24"], o["n"]), pct(o["d72"], o["n"])
in_v6 = set()
for b in v6_bios:
    parts = b["test_id"].split("+")
    in_v6.update(parts)
    if len(parts) > 1:
        for p in parts:
            obs[p]["pooled"] = (f"In the model this test is pooled with {', '.join(x for x in parts if x != p)} as one row, "
                                f"{b['insecticide']} {b['N']}/{b['D']}. " + (fd_src(FD_BIO[b["test_id"]]) if b["test_id"] in FD_BIO
                                                                             else v6_note(b["test_id"], "An.")))
            if b["test_id"] in FD_BIO: decided(obs[p])
            obs[p]["flags"].append("pooled in the model")
        continue
    o = obs[parts[0]]
    if "N_imputed" in b["flags"]:
        k = re.search(SRC_ROW, b["source"]).group(0)
        pv, kind = src_pct[k]; pc = num(pv); prev = v6_prev[b["test_id"]]
        said = (f"the source prints {pv}% mortality" if kind == "prints" else f"the figure reads {pv}% mortality")
        why = (f"{said} but not the number tested (Nick, 4 Dec): the model data impute "
               f"N = infer_sample_size({pv}) = {b['N']} (the IR cube data preparation's rule, R/functions.R: the number "
               f"closest to 100 in 50-200 that gives a whole number dead, else 100) and dead = round(N x % / 100) = {b['D']}; "
               f"data_v6 had {prev['N']}/{prev['D']} (" + ("data_v5 rule 4, N = lower bound x replicates of a stated range"
               if "v5_N_range_lower_bound" in prev["flags"] else "Nash's imputed value, kept by data_v5 rule 2 while no "
               "result had been located; the result was found in the full-text check of 4 Dec" if "v5_current_value_kept" in prev["flags"]
               else "the extraction's N = 50 default" if kind == "prints" else
               "the digitising rule's N = 50 default") + ", now removed)")
        for f, new in (("N", int(b["N"])), ("D", int(b["D"]))):
            o.setdefault("changes", []).append(dict(field=f, old=int(prev[f]), old_model=int(prev[f]),
                                                    new=f"not printed (model: {new}, imputed)", source=why))
        o["imputed"] = dict(N=int(b["N"]), D=int(b["D"]), pct=pc,
                            text=f"Not printed in the source. The model imputes {b['N']} tested and {b['D']} dead from the "
                                 f"{'printed' if kind == 'prints' else 'digitised'} {pv}%: N = infer_sample_size({pv}) (the IR cube's rule: the number closest to 100 "
                                 "in 50-200 that gives a whole number dead, else 100), dead = round(N x % / 100).")
        assert o["N"] is None and o["pct"] == pc, b["test_id"]
        o["flags"] += ["N imputed in the model"]
        o["datasets"] = sorted(set(o["datasets"]) | {"nimp"})
        continue
    for f in ("N", "D"):
        if int(b[f]) != o[f]:
            v6_change(o, f, int(b[f]), v6_note(parts[0], "N"))
    o["pct"] = pct(o["D"], o["N"])
assert sum("imputed" in o for o in obs.values()) == len(imputed)
for bid, o in obs.items():
    if o["kind"] == "bioassay" and bid not in in_v6:
        if bid in audit and audit[bid]["verdict"] == "remove_conditioned":
            a = audit[bid]
            o["dropped"] = (f"bioassay audit (3 Dec; data_v7): the tested mosquitoes were selected by another exposure. {a['reason']} "
                            f"{a['quote_location']}: '{a['mosquito_source_quote']}'")
            o["changed_at"], o["changed_label"] = V7_AT, V7_LABEL
            continue
        o["dropped"] = v6_note(bid, ("dropped", "entered once", "not added"))
for o in obs.values():  # the rows whose N the extraction now records as not printed (in the model or not)
    if o["kind"] == "bioassay" and "N not printed" in o["flags"]:
        assert o["N"] is None
        o["changed_at"], o["changed_label"] = V7_AT, V7_LABEL
        o["datasets"] = sorted(set(o["datasets"]) | {"nimp"})
for o in obs.values():
    if o.get("dropped"):
        o["flags"].append("excluded from the model")
        o["datasets"] = sorted(set(o["datasets"]) | {"excluded"})
    if o.get("changes"):
        o["flags"].append("model value changed")
        o["datasets"] = sorted(set(o["datasets"]) | {"changed"})
    if o["trial"] == "Nash trial 13": o["flags"].append("year corrected 2012 → 2014 (data_v5 rule 13c)")
assert sum(o["kind"] == "arm" and not o.get("dropped") for o in obs.values()) == len(v6_arms)
assert len({p for p in in_v6}) == sum(o["kind"] == "bioassay" and not o.get("dropped") for o in obs.values())
for b in v6_bios:  # tests added by Nick's decisions: the decision as a box
    if b["test_id"] not in FD_BIO: continue
    r = FD_BIO[b["test_id"]]
    for part in b["test_id"].split("+"):
        o = obs[part]
        if o.get("added") != "2026-12-04": continue
        o["fulltext"] = (f"Added by Nick's decision (4 Dec): {r['decision']}. Source: '{r['quote']}' ({r['location']}). "
                         f"Model row: {b['insecticide']} {b['N']}/{b['D']}.")
        decided(o)
assert all(o.get("changed_at") for o in obs.values() if o.get("added") == "2026-12-04")
# --------------------------------------------------------------------------- full-text check (4 Dec 2026, afternoon)
# Every paper re-read in full (Nick's nine PDFs for the papers read before only from abstracts or compilations:
# ~/Dropbox/github/ir_cube/data/raw/papers/). Rows whose page content this changed get `fulltext` (shown as a box) and
# changed_at = this build; values follow the agreed rules only (data_v7/changes.csv, bioassay_audit/audit.csv).
FULLTEXT = {
    "BA-Nash_trial_24-del-50-50": "Tungu 2010 prints this test's result after all (Results 'Resistance status', p. 6: 'WHO resistance "
        "tests with deltamethrin 0.05% test papers on adults collected from huts at the start of the trial indicated that An. gambiae "
        "was susceptible (100% mortality)'), but not the number tested. By the agreed rule N and D become not printed and the model "
        "imputes them: 100/100 (was Nash's 50/50). Which huts (treated or untreated nets) the adults came from is not stated: the "
        "bioassay audit keeps it as unverified.",
    "BA-Nash_trial_12-per-100-96": "Mosha 2008 full text (PDF from Nick): Methods p. 368 confirm the abstract: the tests were on "
        "'24-h survivors' of An. arabiensis from the verandah traps of the trial 1 huts with untreated and permethrin-treated nets. "
        "Still excluded (conditioned sample). N = 100 is printed (Results p. 370: 96.0% (N=100)).",
    "BA-Nash_trial_12-del-100-100": "Mosha 2008 full text (PDF from Nick): Methods p. 368 confirm the abstract: the tests were on "
        "'24-h survivors' of An. arabiensis from the verandah traps of the trial 1 huts with untreated and permethrin-treated nets. "
        "Still excluded (conditioned sample). N = 100 is printed (Results p. 370: 100% (N=100)).",
    "BA-Nash_trial_16-per-100-10": "Ngufor 2016 full text (PDF from Nick): 10% after 1 h exposure (Results p. 3), four replicates of 25 "
        "(Methods p. 10), so 100/10 as before, now from the paper. Tested adults were reared from larvae collected near the huts: "
        "bioassay audit verdict unverified -> keep.",
    "BA-pbo_adeogun2012_NewBussa-per-140-106": "Adeogun 2012 full text (PDF from Nick): Table 1 prints 140 (75.7%) for An. gambiae "
        "s.s., so 140/106 as before, now from the paper (not only Churcher 2016's compilation). Tested adults were reared from larvae "
        "collected around the hut site before the trial: audit verdict unverified -> keep. Table 1 also prints deltamethrin 0.05% "
        "132 (79.5%) for An. gambiae s.s. and An. arabiensis tests (102, 118 at 100%). Added later on 4 Dec by Nick's decision: the "
        "An. arabiensis permethrin test pooled with this one (242/208), as data_v5 rule 6.",
}
FULLTEXT_4DEC_LATER = {"BA-pbo_adeogun2012_NewBussa-per-140-106"}  # its text changed with Nick's decisions: changed_at = this build
for bid, text in FULLTEXT.items():
    o = obs[bid]
    o["fulltext"] = text + (" " + o["fulltext"] if o.get("fulltext") else "")
    if bid not in FULLTEXT_4DEC_LATER and o.get("changed_at") != D4_AT: o["changed_at"], o["changed_label"] = FT_AT, FT_LABEL
    o["flags"].append("full-text check 4 Dec")
    o["datasets"] = sorted(set(o["datasets"]) | {"fulltext"})
for (key, f), r in FD_SET.items():  # flags set by Nick's decisions (values unchanged): the decision as a box
    if r["table"] != "bioassays": continue
    o = obs[key]
    o["fulltext"] = ((o["fulltext"] + " ") if o.get("fulltext") else "") + \
        f"Nick's decision (4 Dec): {r['decision']}. Source: '{r['quote']}' ({r['location']})."
    decided(o)
for o in obs.values():  # rows touched by Nick's decisions: this build's time (after the earlier blocks' pinned times)
    if "Nick's decision 4 Dec" in o["flags"]: o["changed_at"], o["changed_label"] = D4_AT, D4_LABEL
print("model data (data_v7):", sum("dropped" in o for o in obs.values()), "excluded;", sum("changes" in o for o in obs.values()),
      "with changed values;", sum("pooled" in o for o in obs.values()), "pooled;", sum("imputed" in o for o in obs.values()),
      "N imputed; changed at", REBUILT_AT)

# --------------------------------------------------------------------------- hut outcomes (5 Dec 2026)
# feeding/data/arms_outcomes.csv (in this repository, HUT_DIR/feeding; NOTES.md there): entering (females collected, hut-nights),
# blood-fed and exited counts for every data_v7 arm, with how each was obtained (flag) and the quotes. Shown as a second
# row of counts on the arm (`out`) and a note with the source and quotes; display only (model data unchanged). Dataset
# tag "hutout" (filter chip) on arms with any outcome reported. A mark made before OUT_AT gets a reminder on the row that
# the outcomes were added after it (the mark is kept).
OUT_AT, OUT_LABEL = "2026-12-05T06:24:00Z", "5 Dec 2026 14:24 AWST"
OUT_FILE = f"{D}/feeding/data/arms_outcomes.csv"
SHORT = {p["id"]: p.get("short", p["id"]) for p in PAPERS}
SHORT["churcher2024_unpublished"] = "Churcher 2024 (unpublished rows)"
OUT_N = 0
for r in rd(OUT_FILE):
    o = obs[r["arm_id"]]  # every data_v7 arm is on the page (asserted above)
    assert o["kind"] == "arm" and not o.get("dropped"), r["arm_id"]
    v = {k: na(x) for k, x in r.items()}
    out = dict(source=SHORT.get(r["paper_id"], r["paper_id"]), location=v["location"], species=v["species"],
               n_collected=num(r["n_collected"]), n_match=v["n_v7_match"],
               hut_nights=num(r["hut_nights"]), nights_flag=r["nights_flag"],
               entry_pct=num(r["entry_pct_printed"]), deterrence_pct=num(r["deterrence_pct_printed"]),
               fed_alive=num(r["fed_alive"]), fed_dead=num(r["fed_dead"]), fed=num(r["fed_total"]),
               fed_den=num(r["fed_denominator"]), fed_pct=num(r["fed_pct_printed"]), fed_flag=r["fed_flag"],
               fed_includes_dead=v["fed_includes_dead"], bfi_pct=num(r["bfi_pct_printed"]), pp_pct=num(r["pp_pct_printed"]),
               exited=num(r["exited"]), exit_den=num(r["exit_denominator"]), exit_pct=num(r["exit_pct_printed"]),
               exit_flag=r["exit_flag"], exit_definition=v["exit_definition"],
               d24_printed=num(r["d24_printed"]), d72_printed=num(r["d72_printed"]), mort_consistency=v["mort_consistency"],
               quote_fed=v["quote_fed"], quote_entry=v["quote_entry"], quote_exit=v["quote_exit"], notes=v["notes"])
    out["any"] = any(out[k] is not None for k in ("n_collected", "hut_nights", "fed", "exited", "entry_pct", "deterrence_pct"))
    o["out"] = out
    if out["any"]:
        OUT_N += 1
        o["datasets"] = sorted(set(o["datasets"]) | {"hutout"})
    if (v["n_v7_match"] or "").startswith("no"): o["flags"].append("outcomes: n collected differs from model n")
    if (v["mort_consistency"] or "").startswith("diff"): o["flags"].append("outcomes: mortality in that table differs")
assert sum("out" in o for o in obs.values()) == len(v6_arms)
print("hut outcomes:", sum("out" in o for o in obs.values()), "arms;", OUT_N, "with an outcome reported")

# --------------------------------------------------------------------------- papers
def resolve(item):
    if isinstance(item, tuple) and item[0] == "BIO":
        key = item[1:]
        if key not in bio_ids:
            raise SystemExit(f"bioassay not found: {key}")
        return bio_ids[key]
    if item not in obs:
        raise SystemExit(f"arm not found: {item}")
    return item

# tables added by Nick's decisions of 4 Dec, after each paper's existing tables (existing group ids and contents unchanged)
ADDED_GROUPS = {
    "nguessan2010": [("Olyset Net, unwashed (Table 1; added 4 Dec)", ["B45"])],
    "allossogbe2017": [("LifeNet, unwashed (Table 4; added 4 Dec)", ["B46"])],
    "syme2023b": [("Trial 2 single nets, May-Oct 2022 (Table 3, 72 h; added 4 Dec)", ["U77", "Q63", "A52", "A53"])],
    "alou2026": [("Lupiro hut trial, Tanzania, Nov-Dec 2020 (Supplementary Tables S4b and S1; added 4 Dec)",
                  ["B47", "Q59", "Q60", "Q61", "Q62", "BA-pbo_alou2026_Lupiro-per-100-4", "BA-pbo_alou2026_Lupiro-del-100-37",
                   "BA-pbo_alou2026_Lupiro-alp-100-21"])],
    "adeogun2012": [("Bioassays, Table 1 (added 4 Dec)", ["BA-pbo_adeogun2012_NewBussa-per-102-102",
                     "BA-pbo_adeogun2012_NewBussa-del-132-105", "BA-pbo_adeogun2012_NewBussa-del-118-118"])],
}
LIC = {"cc by": "CC BY", "cc by-nc-nd": "CC BY-NC-ND", "cc0": "CC0", "cc by-nc": "CC BY-NC"}
out_papers = []
primary = {}
for p in PAPERS:
    m = (meta.get(p["id"]) or {}).get("rec") or {}
    ji = m.get("journalInfo") or {}
    cite = p.get("cite") or {}
    journal = cite.get("journal")
    if not journal and m:
        jn = (ji.get("journal") or {}).get("medlineAbbreviation") or (ji.get("journal") or {}).get("title") or \
             (m.get("bookOrReportDetails") or {}).get("publisher") or ""
        vol = ji.get("volume"); pg = m.get("pageInfo")
        journal = jn + (f" {vol}" if vol else "") + (f":{pg}" if pg else "")
    doi = m.get("doi") or (meta.get(p["id"]) or {}).get("doi")
    pmcid = m.get("pmcid")
    links = []
    if doi: links.append(("DOI", f"https://doi.org/{doi}"))
    if pmcid:
        links.append(("Europe PMC", f"https://europepmc.org/article/PMC/{pmcid}"))
        links.append(("PMC", f"https://pmc.ncbi.nlm.nih.gov/articles/{pmcid}/"))
    elif m.get("pmid"):
        links.append(("Europe PMC abstract", f"https://europepmc.org/article/MED/{m['pmid']}"))
    if p["id"] == "sanou2026": links.append(("Europe PMC preprint", "https://europepmc.org/article/PPR/PPR1172284"))
    links += list(p.get("links", []))
    supps = []
    for s in supp.get(p["id"], []):
        label = s["label"] or s["title"] or s["file"]
        if s["label"] and s["title"] and s["title"] != s["label"]: label = f"{s['label']}: {s['title']}"
        url = s["url"] if s.get("status") in ("200", "206") else s["pmc_url"]
        if p["id"] in ("nash2021", "churcher2024"):
            pii = {"nash2021": "S2667114X21000418", "churcher2024": "S2214109X24003292"}[p["id"]]
            url = f"https://ars.els-cdn.com/content/image/1-s2.0-{pii}-{s['file']}"
        supps.append({"label": label[:140], "file": s["file"], "url": url})
    if p.get("supp_pdf"):
        supps.insert(0, {"label": "Supplement (hosted here)", "file": p["supp_pdf"], "url": None, "hosted": f"pdf/{p['supp_pdf']}"})
    for k, f in reversed(list(enumerate(p.get("supp_pdfs", []), start=1))):  # supplements hosted since 4 Dec (data/raw/papers)
        lab = "Supplement (hosted here)" if len(p["supp_pdfs"]) == 1 else f"Supplement {k} (hosted here)"
        supps.insert(0, {"label": lab, "file": f, "url": None, "hosted": f"pdf/{f}"})
    groups = []
    spec_groups = list(p.get("groups", []))
    # field-aged arms: their own groups, appended after the paper's existing groups (existing group ids unchanged)
    aged_here = [g for g in AGED if g["paper_id"] == p["id"]]
    if aged_here:
        sps = sorted({short_species(g["species"]) for g in aged_here}, key=lambda x: ("funestus" in x, x))
        aged_here.sort(key=lambda g: (int(g["months"]), g["sub_trial"], ["pyrethroid", "dual", "pbo"].index(g["type"])))
        for sp in sps:
            rows = [g["arm_id"] for g in aged_here if short_species(g["species"]) == sp]
            spec_groups.append((f"Field-aged nets{', ' + sp if len(sps) > 1 else ''} ({AGED_TABLE[p['id']]})", rows))
    spec_groups += ADDED_GROUPS.get(p["id"], [])
    for gi, (title, items) in enumerate(spec_groups):
        ids = [resolve(i) for i in items]
        # untreated arms: in the group holding the treated arms they serve, right after the last of them
        for u in UNT:
            if u["paper_id"] != p["id"] or u["arm_id"] in ids: continue
            hit = [k for k, i in enumerate(ids) if i in u["treated_arms"].split()]
            if hit: ids.insert(hit[-1] + 1, u["arm_id"])
        gid = f"{p['id']}-g{gi + 1}"
        groups.append({"id": gid, "title": title, "obs": ids})
    # re-extracted bioassays of the trial's other pyrethroids: after the trial's bioassays (else its arms) in this source
    for pid, bid in new_bio:
        if pid != p["id"] or any(bid in g["obs"] for g in groups): continue
        tr = obs[bid]["trial"]
        def last_of(g, kind=None):
            hit = [k for k, i in enumerate(g["obs"]) if obs[i]["trial"] == tr and (kind is None or obs[i]["kind"] == kind)]
            return hit[-1] if hit else None
        base = groups[:len(groups) - len(ADDED_GROUPS.get(p["id"], []))]  # not into a table added on 4 Dec
        target = next((g for g in base if last_of(g, "bioassay") is not None), None) or \
                 next((g for g in base if last_of(g) is not None), None)
        if target is None:
            raise SystemExit(f"no table for new bioassay {bid} in {pid}")
        at = last_of(target, "bioassay")
        target["obs"].insert((at if at is not None else last_of(target)) + 1, bid)
    for g in groups:
        for i in g["obs"]:
            primary.setdefault(i, []).append((p["id"], g["id"]))
    also = []
    for ai, (title, items) in enumerate(p.get("also", [])):
        ids = [resolve(i) for i in items]
        for u in UNT:  # the untreated arm of a cross-listed trial is shown with it
            hit = [k for k, i in enumerate(ids) if i in u["treated_arms"].split()]
            if hit and u["arm_id"] not in ids: ids.insert(hit[-1] + 1, u["arm_id"])
        also.append({"id": f"{p['id']}-x{ai + 1}", "title": title, "obs": ids})
    ds = set()
    for g in groups:
        for i in g["obs"]:
            ds.update(obs[i]["datasets"])
    if p.get("kind") == "compiled": ds = {"compiled"}
    lic = LIC.get((m.get("license") or "").lower())
    if p["id"] in ("toe2018", "sanou2026", "alou2026"): lic = "CC BY"
    if p["id"] == "whopes2017": lic = "CC BY-NC-SA 3.0 IGO"
    pdf = p.get("pdf")
    tables = {k: v for k, v in pdf_pages.get(pdf[:-4], {}).items() if k != "pages" and "S" not in k.split()[-1]} if pdf else {}
    out_papers.append(dict(
        id=p["id"], kind=p.get("kind", "paper"), short=p["short"],
        authors=cite.get("authors") or m.get("authorString", ""), title=cite.get("title") or (m.get("title") or "").rstrip("."),
        journal=journal or "", year=cite.get("year", m.get("pubYear")), doi=doi, pmcid=pmcid, licence=lic,
        pdf=f"pdf/{pdf}" if pdf else None, pdf_pages=(pdf_pages.get(pdf[:-4], {}).get("pages") if pdf else None),
        tables=tables, no_pdf=p.get("no_pdf"), pdf_note=p.get("pdf_note"), links=[{"label": l, "url": u} for l, u in links], supps=supps,
        where=p.get("where", []) + EXTRA.get(p["id"], {}).get("where", []),
        gotchas=p.get("gotchas", []) + EXTRA.get(p["id"], {}).get("gotchas", []), groups=groups, also=also, datasets=sorted(ds)))

# --------------------------------------------------------------------------- rows from a paper other than the trial's (4 Dec)
# Each is listed under its own source paper (cross-listed under the trial's paper) with a box: the full citation, whether the
# trial's paper cites it, and the citing sentence with its location. Ids unchanged (Nick's marks stay on the same rows).
CITED = {
    "oruni2024": dict(trial="oruni2026", rows=papers_spec.ORUNI2024_DIG, cites=True,
        sentence="In Mayuge district where the trial was conducted, we previously showed that An. funestus is the dominant vector and both "
                 "vectors exhibit extreme pyrethroid resistance, up to ten times the diagnostic dose36,37, threatening LLIN efficacy5,36–38.",
        location="Oruni 2026, Introduction, p. 2 (ref 36 = Oruni 2024)", note=""),
    "djegbe2011": dict(trial="pennetier2013", rows=["BA-Nash_trial_21-per-100-22"], cites=True,
        sentence="Increased resistance of malaria vectors to pyrethroids (22% mortality with 0.75% permethrin test papers in 2010) was recently "
                 "reported in Malanville due to increased oxidase activity and high prevalence of the 1014F Kdr mutation (freqKdr = 0.5 in 2010) [30].",
        location="Pennetier 2013, Methods (study sites: Malanville), p. 3 (ref 30 = Djègbè 2011)",
        note="The 22% is printed in Pennetier 2013; Djègbè 2011 shows the Malanville tests only in figures."),
    "oumbouke2019a": dict(trial="camara2018", rows=["BA-dual_w1-alp-104-33"], cites=False, sentence="", location="",
        note="Camara 2018 prints no WHO tube test and does not cite Oumbouke 2019a (published later); same M'bé station and year (2014)."),
    "syme2023b": dict(trial="agbevo2024", rows=["BA-dual_w20-alp-97-16", "BA-dual_w20-del-96-10"], cites=True,
        sentence="Previous studies characterizing the resistance profile of the vector population using WHO susceptibility bioassays have "
                 "demonstrated a high frequency (> 90% bioassay survival) and intensity (200-fold) of pyrethroid resistance but continued "
                 "susceptibility to other insecticides including CFP and PPF [23–25].",
        location="Agbevo 2024, Methods 'Study site and experimental huts', p. 3 (ref 24 = Syme 2023b)",
        note="Syme 2023b's own trial 2 (May-Oct 2022) is also in dual_w20 (arms U77, Q63, A52, A53, added 4 Dec); the test is "
             "assigned to dual_w20 by data_v5 rule 5b."),
    "syme2025": dict(trial="fagbohoun2026", rows=["BA-dual_w21-alp-89-3", "BA-dual_w21-del-96-3"], cites=False, sentence="", location="",
        note="Fagbohoun 2026 does not cite Syme 2025; Syme 2025's own trial (May-Jul 2023, same Covè station) is part of dual_w21 (D46, A48, Q47)."),
    "djokotagne2025": dict(trial="tchouakui2023", rows=["BA-dual_w32-alp-50-17", "BA-dual_w32-per-50-30", "BA-dual_w32-del-50-35"],
        cites=False, sentence="", location="",
        note="Tchouakui 2023 does not cite it (published later); the tests are on An. funestus from Elende, the hut village (2022)."),
    "menze2018": dict(trial="menze2020", rows=["BA-pbo_menze2020_mibellon_2016-per-50-24", "BA-pbo_menze2020_mibellon_2016-del-50-19"],
        cites=True,
        sentence="The low level of mortality observed is likely due to the level of pyrethroid resistance in An. funestus in Mibellon with "
                 "permethrin mortality around 48.88 ± 5.76% and deltamethrin mortality around 38.34 ± 5.79% [18].",
        location="Menze 2020, Discussion, pp. 15-16 (ref 18 = Menze 2018)", note=""),
}
pap = {p["id"]: p for p in out_papers}
def citation(p):
    doi = p.get("doi") or next((l["url"].split("doi.org/")[1] for l in p["links"] if l["label"] == "DOI"), None)
    return f"{p['authors']}. {p['year']}. {p['title']}. {p['journal']}." + (f" doi:{doi}" if doi else "")
for src, c in CITED.items():
    sp, tp = pap[src], pap[c["trial"]]
    for i in c["rows"]:
        o = obs[i]
        assert primary.get(i, [(None,)])[0][0] == src, (i, primary.get(i))
        o["cited"] = dict(source=src, source_short=sp["short"], citation=citation(sp), trial_paper=c["trial"],
                          trial_short=tp["short"], cites=c["cites"], sentence=c["sentence"], location=c["location"], note=c["note"])
        o["flags"].append("from a cited paper (not the trial's paper)" if c["cites"] else "from another paper (not the trial's paper; not cited by it)")
        o["datasets"] = sorted(set(o["datasets"]) | {"cited"})
        o["changed_at"], o["changed_label"] = D4_AT, D4_LABEL
for p in out_papers:  # the paper lists' dataset tags, again (the new tag)
    if p["kind"] == "compiled": continue
    p["datasets"] = sorted({d for g in p["groups"] for i in g["obs"] for d in obs[i]["datasets"]})
print("cited-source rows:", sum("cited" in o for o in obs.values()))

# --------------------------------------------------------------------------- papers hosted since 4 Dec (PDFs from Nick)
# Ten papers that were not open are now hosted and were checked in full (bioassay_audit/fulltext_check_2026-12-04.csv).
# Their rows' "not open / not checkable / compilation only" text is replaced by what the paper prints, and each row gets
# `ftcheck` (field, status, what the paper prints, location); trial-level results go to the paper's 'where'. Text only:
# row values and changed_at are untouched, so no mark is flagged as changed.
HOSTED_4DEC = ["mosha2008", "ngufor2016stm", "guillet2001", "camara2018", "djokotagne2025", "adeogun2012", "allossogbe2017",
               "nguessan2010", "whopes2012", "tungu2021veeralin"]
def ovr(i, where=None, how=None, subs=(), note=None, drop=(), add=()):
    o = obs[i]
    if where: o["where"] = where
    if how: o["how"] = how
    for old, new in subs:
        assert old in o["note"], (i, old[:40])
        o["note"] = o["note"].replace(old, new)
    if note is not None: o["note"] = note
    for f in drop:
        assert f in o["flags"], (i, f)
        o["flags"].remove(f)
    o["flags"] += list(add)
FT4 = "Full-text check (4 Dec, PDF from Nick)"
ovr("U12", where="Mosha 2008 Table 2, p. 372, untreated sheet: 195 caught, 0.0% (also Nash 2021 Database A1 trial 12)", how="Printed directly.",
    subs=[("Paywalled (Ann Trop Med Parasitol; not in Europe PMC); the abstract confirms a second trial with Olyset Net (11.8% mortality) but not its control.",
           f"{FT4}: Table 2 prints this control, 195 caught, 0.0%.")], drop=["compilation only (paper paywalled)"])
ovr("U16", where="Ngufor 2016 Table 3, p. 6: 2874 caught, 159 dead after 24 hours (also Nash 2021 Database A1 trial 16)", how="Printed directly.",
    subs=[("Not in Europe PMC; one attempt at the publisher PDF (science.org) returned 403. The very large n (42 nights per Nash) may pool several "
           "rounds, as may the treated arm (3804); check against the paper's hut table if access is available.",
           f"{FT4}: Table 3 prints 2874 caught and 159 dead after 24 hours (the treated arm 3804 and 1228 likewise).")],
    drop=["compilation only (paper not open)"])
ovr("B1", where="Adeogun 2012 Table 2, p. 37 ('Total females', 'Total females dead'); also Nash 2021 Database A2 trial code 61 (is_washed 0) "
    "and Churcher 2024 PBO sheet row 41", how="Printed directly.",
    subs=[("Added by the assembling agent from open compilations: the original paper (Adeogun AO, Olojede JB, Oduola AO, Awolola TS 2012, "
           "Nigerian J Clin Biomed Res 6:37-50) could not be obtained in any open copy.",
           f"Added from open compilations; {FT4}: Table 2 (p. 37) prints the same counts."),
          ("host, dates, holding time (24 h column per Nash's N_24h_mort) and holes not checkable", "the paper prints no trial dates or holding time")],
    drop=["compiled counts only"])
ovr("Q1", where="Adeogun 2012 Table 2, p. 37; also Nash 2021 Database A2 trial code 61 (is_washed 0) and Churcher 2024 PBO sheet row 41",
    how="Printed directly.", drop=["compiled counts only"])
ovr("U42", where="Adeogun 2012 Table 2, p. 37: 470 caught, 20 dead (also Nash 2021 Database A2 trial code 61)", how="Printed directly.",
    subs=[("Paper not open (Nigerian J Clin Biomed Res 2012); 470/20 (4.3%, Nash's 24 h column) cannot be checked against the source.",
           f"{FT4}: Table 2 (p. 37) prints 470 caught, 20 dead (4.3%); the paper states no holding time.")], drop=["compilation only"])
for i, arm, n, d in (("B25", "PermaNet 2.0, 0 washes", 114, 50), ("Q33", "PermaNet 3.0, 0 washes", 128, 67)):
    ovr(i, where=f"N'Guessan 2010 Table 1, p. 761, {arm}: {n} collected, {d} dead (n also in Gleave 2021 Table 7)", how="Printed directly.",
        subs=[("PAYWALLED PAPER NOT READ (no open copy: LSHTM Research Online eprint 2507 has no full text; not in Europe PMC). Sources: open "
               "PubMed/Europe PMC abstract (PMID 20956008; mortality %)", "First extracted from the abstract (PMID 20956008; mortality %)"),
              ("HOLDING TIME NOT STATED in these sources (Nash 2021 Database A2 lists the deaths as 24 h).",
               f"{FT4}: Table 1 prints {n} collected and {d} dead; live mosquitoes were held 24 h (section 2.5, p. 760).")],
        drop=[f for f in ["derived count"] if f in obs[i]["flags"]])
ovr("U47", where="N'Guessan 2010 Table 1, p. 761, untreated: 185 collected, 16% mortality (Nash 2021 Database A2 trial code 23: 30 dead)",
    how="Dead derived: 16% x 185 = 30 (as Nash).",
    note=f"{FT4}: Table 1 prints 185 collected and 16% mortality (30 dead derived, as Nash); live mosquitoes were held 24 h (section 2.5, p. 760).",
    drop=["compilation only"])
ovr("U50", drop=["compiled-only dead counts"], add=["dead read from Fig. 3"])
ovr("Q1", subs=[("pbo_panels: PermaNet 3.0 product design (roof), not checkable in the source.",
                 "PermaNet 3.0 design (PBO in the roof) confirmed in the paper (Abstract: 'a deltamethrin with PBO incorporated polyethelene roof').")])
ovr("U24", subs=[("Paywalled at the publisher; the open IRD repository copy already on disk was read.",
                  "Paywalled at the publisher; read in the open IRD repository copy (hosted here since 4 Dec).")])
ft_where = {}
for r in rd(f"{D}/bioassay_audit/fulltext_check_2026-12-04.csv"):
    if r["paper_id"] not in HOSTED_4DEC: continue
    item = dict(field=r["field"], status=r["status"], paper=r["paper"], location=r["location"], quote=r["quote"])
    ids = []
    for k in re.split(r"[;+]", r["item"]):
        k = k.strip()
        ids += [i for i in obs if i.startswith(k[:-1])] if k.endswith("*") else ([k] if k in obs else [])
    for i in ids:
        obs[i].setdefault("ftcheck", []).append(item)
    if not ids:
        ft_where.setdefault(r["paper_id"], []).append(f"Full-text check (4 Dec): {r['item']}, {r['field']}: {r['status']}: {r['paper']} ({r['location']}).")
for p in out_papers:
    p["where"] = p["where"] + ft_where.get(p["id"], [])
stale = [(i, f) for i, o in obs.items() if o["kind"] in ("arm", "bioassay") and any(p in HOSTED_4DEC for p, _ in primary.get(i, []))
         for f in o["flags"] if re.search(r"not open|paywall|not checkable|compilation only|compiled counts only", f)]
print("hosted 4 Dec: rows with a full-text check result:", sum("ftcheck" in o for o in obs.values()), "; stale flags left:", stale)

# every observation listed in exactly one primary group
missing = [i for i in obs if i not in primary]
multi = {i: v for i, v in primary.items() if len(v) > 1}
print("observations:", len(obs), "arms:", sum(o["kind"] == "arm" for o in obs.values()),
      "bioassays:", sum(o["kind"] == "bioassay" for o in obs.values()))
print("papers:", len(out_papers), "with own observations:", sum(1 for p in out_papers if p["groups"]),
      "hosted PDF:", sum(1 for p in out_papers if p["pdf"]))
if missing: print("NOT LISTED:", missing)
if multi: print("LISTED TWICE:", multi)
for i, v in primary.items():
    obs[i]["paper"] = v[0][0]; obs[i]["group"] = v[0][1]

# --------------------------------------------------------------------------- resistance markers (5 Dec 2026)
# bioassay_audit/data_v7/markers.csv (built by bioassay_audit/build_markers.py; columns in data_v7/README.txt): allele
# frequencies of resistance markers reported in the papers, context only (no fit uses them). Each row becomes an
# observation of kind "marker" with its stable id (marker_id, GM-<paper>-<k>), in up to two new groups appended after the
# paper's existing ones ("Resistance markers (5 Dec): random samples" / "... selected ..."), so existing group ids are
# unchanged. Dataset tag "markers" (filter chip).
MK_FILE = f"{D}/bioassay_audit/data_v7/markers.csv"
RANDOM_SEL = ("random_adult", "random_larvae")
PBY = {p["id"]: p for p in out_papers}
mk_groups = {}
for r in rd(MK_FILE):
    i = r["marker_id"]
    assert i not in obs and i.startswith("GM-"), i
    v = {k: na(x) for k, x in r.items()}
    obs[i] = dict(id=i, kind="marker", marker=r["marker"], allele=r["allele"], marker_class=r["marker_class"],
                  freq=num(r["freq"]), freq_printed=v["freq_printed"], freq_how=r["freq_how"], n_genotyped=num(r["n_genotyped"]),
                  genotypes=v["genotypes"], sample_selection=r["sample_selection"], sample_type=v["sample_type"],
                  exposure=v["exposure"], arm_id=v["arm_id"], outcome_group=v["outcome_group"],
                  exp_n=num(r["exposure_n_total"]), exp_dead=num(r["exposure_n_dead"]), exp_pct=num(r["exposure_pct_dead_printed"]),
                  exp_src=v["exposure_totals_source"], in_pooled_row=v["in_pooled_row"], species=v["species"],
                  site=r["site"], site_trials=r["site_trials"], year=r["collection_year"], year_imputed=False,
                  trial=r["paper_trials"], where=r["location"], quote=r["quote"], note=v["note"],
                  flags=[f.strip().replace("_", " ") for f in r["flags"].split(";") if f.strip()],
                  datasets=["markers"], sources="bioassay_audit/data_v7/markers.csv", paper=r["paper_id"])
    kind = "random" if r["sample_selection"] in RANDOM_SEL else "selected"
    mk_groups.setdefault(r["paper_id"], {}).setdefault(kind, []).append(i)
for pid, gs in mk_groups.items():
    p = PBY[pid]
    used = [int(g["id"].rsplit("-g", 1)[1]) for g in p["groups"] + p.get("also", []) if g["id"].startswith(pid + "-g")]
    k = max(used, default=0)
    for kind, title in (("random", "Resistance markers (5 Dec): random samples"),
                        ("selected", "Resistance markers (5 Dec): samples selected by exposure or outcome")):
        if kind not in gs: continue
        k += 1
        gid = f"{pid}-g{k}"
        p["groups"].append(dict(id=gid, title=title, obs=gs[kind]))
        for i in gs[kind]: obs[i]["group"] = gid
    p["datasets"] = sorted(set(p["datasets"]) | {"markers"})
print("resistance markers:", sum(o["kind"] == "marker" for o in obs.values()), "rows;", len(mk_groups), "papers;",
      sum(len(g) for g in mk_groups.values()), "groups")

for o in obs.values():
    o["flags"] = [f for f in dict.fromkeys(o["flags"]) if f]

# hand corrections to the generated where/how text
OVR = {
    "D1": dict(how="Dead counts are not printed in the paper. Since 2 Dec: read from Fig. 3 (uncorrected %, about ±1 point) x Table 3 n; before, Churcher et al.'s public pyrrole data.", add=["figure read"]),
    "A1": dict(how="Dead counts are not printed in the paper. Since 2 Dec: read from Fig. 3 (uncorrected %, about ±1 point) x Table 3 n; before, Churcher et al.'s public pyrrole data.", add=["figure read"]),
    "U50": dict(how="Dead counts are not printed in the paper. Since 2 Dec: read from Fig. 3 (uncorrected %, about ±1 point) x Table 3 n; before, Nash A2 / Churcher's public file.", add=["figure read"]),
    "P44": dict(add=["compiled counts only"]),
    "A28": dict(how="Approximate: 78% (abstract; time point not stated; WHOPES 2017 Table 2.2 gives 78% at 24 h) x 626.", add=["approximate count"]),
    "BA-pbo_alou2026_Mbe-per-50-3": dict(where="Supplementary Table S1: permethrin 0.75%, 6% mortality (M'be)"),
    "BA-pbo_menze2020_mibellon_2016-per-50-24": dict(where="Menze 2018, Results text: permethrin 48.88 ± 5.76% (females, Jan 2017)"),
    "BA-pbo_menze2020_mibellon_2016-del-50-19": dict(where="Menze 2018, Results text: deltamethrin 38.34 ± 5.79% (females, Jan 2017)"),
    "BA-dual_w32-alp-50-17": dict(where="Djoko Tagne 2025, Results text: Elende alpha-cypermethrin 34.4 ± 2.8% (2022)"),
    "BA-dual_w1-alp-104-33": dict(where="Oumbouke 2019a, Results 'Susceptibility tests': alpha-cypermethrin 31.7% of 104"),
    "BA-agbevo2025_Cove-alp-100-17": dict(how="n not printed: Methods say about 100 per test; dead = 17% x 100."),
    "BA-agbevo2025_Mibellon-alp-100-41": dict(how="n not printed: Methods say about 100 per test; dead = 41% x 100."),
    "BA-agbevo2025_Mbe-per-100-15": dict(how="n not printed: Methods say about 100 per test; dead = 15% x 100."),
}
for k, v in OVR.items():
    o = obs[k]
    for f in ("where", "how"):
        if f in v: o[f] = v[f]
    o["flags"] += v.get("add", [])
for o in obs.values():
    if o.get("species") in ("unknown", "", "NA"): o["species"] = None
    if o["kind"] == "bioassay" and o["sources"].startswith("new:") and "derived count" in o["flags"] and o["how"] == "Printed directly.":
        o["how"] = "Dead derived: % x n."

os.makedirs(f"{ROOT}/src", exist_ok=True)
data = {"built": "2026-12-05", "model_data": "bioassay_audit/data_v7", "out_at": OUT_AT, "out_label": OUT_LABEL,
        "papers": out_papers, "obs": obs}
json.dump(data, open(f"{ROOT}/src/data.json", "w"), indent=None, separators=(",", ":"))
OUT_COLS = ["n_collected", "hut_nights", "nights_flag", "fed", "fed_den", "fed_flag", "exited", "exit_den", "exit_flag"]
class OutWriter:  # appends the hut-outcome columns (5 Dec) to every row
    def __init__(self, f): self.w = csv.writer(f)
    def writerow(self, row):
        out = obs[row[0]].get("out") if row[0] in obs else None
        self.w.writerow(row + ([("" if out.get(k) is None else out[k]) for k in OUT_COLS] if out else [""] * len(OUT_COLS)))
with open(f"{ROOT}/src/observations.csv", "w", newline="") as f:
    csv.writer(f).writerow(["obs_id", "kind", "paper_id", "group_id", "trial", "product_or_insecticide", "n", "dead_24h", "dead_72h",
                "bioassay_N", "bioassay_D", "comparator", "sources", "months", "serves_or_reference", "excluded_from_model",
                "out_collected", "out_hut_nights", "out_nights_flag", "out_fed", "out_fed_denominator", "out_fed_flag",
                "out_exited", "out_exit_denominator", "out_exit_flag"])
    w = OutWriter(f)
    for o in obs.values():
        if o["kind"] == "arm" and o["type"] == "untreated":
            w.writerow([o["id"], "untreated arm", o.get("paper"), o.get("group"), o["trial"], "untreated", o["n"], o["d24"], o["d72"], "", "", "", o["sources"], "", " ".join(o["serves"]), o.get("dropped", "")])
        elif o["kind"] == "arm" and o.get("months"):
            w.writerow([o["id"], "field-aged arm", o.get("paper"), o.get("group"), o["trial"], o["product"], o["n"], o["d24"], o["d72"], "", "", o["model_comparator"], o["sources"], o["months"], o["ref_new"], o.get("dropped", "")])
        elif o["kind"] == "arm":
            w.writerow([o["id"], "arm", o.get("paper"), o.get("group"), o["trial"], o["product"], o["n"], o["d24"], o["d72"], "", "", o["comparator"], o["sources"], "", "", o.get("dropped", "")])
        elif o["kind"] == "marker":  # 5 Dec: product_or_insecticide = marker, n = number genotyped; not model data
            w.writerow([o["id"], "marker", o.get("paper"), o.get("group"), o["trial"], o["marker"], o["n_genotyped"], "", "", "", "", "", o["sources"], "", "", ""])
        else:
            mN, mD = (o["imputed"]["N"], o["imputed"]["D"]) if o.get("imputed") else (o["N"], o["D"])  # the model's values
            w.writerow([o["id"], "bioassay", o.get("paper"), o.get("group"), o["trial"], o["insecticide"], "", "", "", mN, mD, "", o["sources"], "", "", o.get("dropped", "")])
print("wrote", f"{ROOT}/src/data.json", os.path.getsize(f"{ROOT}/src/data.json"), "bytes")
