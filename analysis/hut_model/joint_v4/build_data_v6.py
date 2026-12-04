# data_v6 = data_v5 + Nick's 2 Dec decisions on the 24 h / 72 h hut counts (time_points/, extracted 2 Dec 2026).
# Read-only on data_v5 and time_points/. Run: python3 build_data_v6.py
#   1  drop dual_w13 and dual_w15 (Churcher rows 19, 21 = Martin 2024a mosquitoes already in dual_w26/w27)
#   2  Camara 2018 (dual_w1): 72 h from the paper (Fig. 3); 24 h figure-read too, flagged in sources
#   3  N'Guessan 2016 (Nash trial 13): 24 h = deaths at collection from the S1 dataset (U13 18, P20 100)
#   6  add the newly extracted 24 h counts for arms already in data_v5 (no new arms)
#   7  Sovegnon 2024 trial 1 (dual_w10): 72 h counts dropped, 24 h kept (holding die-off; Nick 2 Dec evening)
import csv, os, shutil

D = "/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai"
V5, V6, TP = f"{D}/joint_v4/data_v5", f"{D}/joint_v4/data_v6", f"{D}/time_points"
DATE = "2026-12-02"

def rd(p):
    with open(p, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))

def wr(p, rows, cols):
    with open(p, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=cols, lineterminator="\n")
        w.writeheader(); w.writerows(rows)

os.makedirs(V6, exist_ok=True)
arms = rd(f"{V5}/arms.csv"); trials = rd(f"{V5}/trials.csv"); bios = rd(f"{V5}/bioassays.csv"); dec = rd(f"{V5}/decisions.csv")
arm_cols = list(arms[0].keys()); tr_cols = list(trials[0].keys()); bio_cols = list(bios[0].keys()); dec_cols = list(dec[0].keys())
tp = {r["arm_id"]: r for r in rd(f"{TP}/time_points_primary.csv") + rd(f"{TP}/time_points_churcher.csv") if r["arm_id"]}
changes, newdec = [], []

def change(a, field, new, source):
    changes.append(dict(arm_id=a["arm_id"], field=field, old=a[field], new=new, source=source))
    a[field] = new

# 1: drop the two duplicate Churcher trials
DROP = {"dual_w13": "Churcher Fig. 1A row 19 = Martin 2024a An. funestus, 12-month hut trials 1-3 (probable match), already in dual_w27",
        "dual_w15": "Churcher Fig. 1A row 21 = Martin 2024a An. gambiae, 12-month hut trials 1-3 (exact match 3/17, 7/18), already in dual_w26"}
for t, why in DROP.items():
    assert not [b for b in bios if b["trial"] == t], t
    for a in [a for a in arms if a["trial"] == t]:
        changes.append(dict(arm_id=a["arm_id"], field="row", old=f"{a['type']} {a['product']} n {a['n']}, d24 {a['d24']}, d72 {a['d72']}",
                            new="dropped", source=f"Nick 2 Dec decision 1: {why}"))
        newdec.append(dict(table="arms", key=a["arm_id"], change="dropped",
                           old_value=f"{a['product']} n {a['n']}, d24 {a['d24']}, d72 {a['d72']}", new_value="",
                           rule="Nick 2 Dec (1)", note=f"{t} dropped: {why}; same mosquitoes counted twice"))
    newdec.append(dict(table="trials", key=t, change="dropped", old_value="", new_value="", rule="Nick 2 Dec (1)", note=why))
arms = [a for a in arms if a["trial"] not in DROP]
trials = [t for t in trials if t["trial"] not in DROP]

by_id = {a["arm_id"]: a for a in arms}
# 2 and 3: values from the paper, replacing compiled values; 6: new 24 h counts
CAMARA = "Camara 2018 Parasite Fig. 3 bar heights read from the figure (uncorrected %, about +-1 point) x Table 3 n"
NGUESSAN = "N'Guessan 2016 S1 dataset (pone.0165925.s001.xlsx) immdead summed by treat code: deaths at collection, a lower bound on 24 h deaths"
for aid, r in sorted(tp.items()):
    if aid not in by_id:
        continue
    a = by_id[aid]
    if a["n"] != r["n"]:
        raise SystemExit(f"n differs for {aid}: {a['n']} vs {r['n']}")
    if a["trial"] == "dual_w1":  # decision 2 (72 h) and the figure-read 24 h
        for f in ("d24", "d72"):
            if a[f] != r[f]:
                kind = f"{f} set" if a[f] == "NA" else f"{f} corrected"
                change(a, f, r[f], f"Nick 2 Dec decision 2: {CAMARA}; figure read")
                newdec.append(dict(table="arms", key=aid, change=kind,
                                   old_value=changes[-1]["old"], new_value=r[f], rule="Nick 2 Dec (2)",
                                   note=f"{CAMARA}; compiled (Churcher/Nash) value replaced; FIGURE READ, approximate"))
        a["sources"] += " | 2 Dec: Camara 2018 Fig. 3, figure read (24 h, 72 h)"
    elif a["trial"] == "Nash trial 13" and aid in ("U13", "P20"):  # decision 3
        new = r["d_immediate"]
        change(a, "d24", new, f"Nick 2 Dec decision 3: {NGUESSAN}")
        newdec.append(dict(table="arms", key=aid, change="d24 corrected", old_value=changes[-1]["old"], new_value=new,
                           rule="Nick 2 Dec (3)", note=f"{NGUESSAN}; the old value was the Nash 2021 database's, not in the paper"))
        a["sources"] += " | 2 Dec: N'Guessan 2016 S1 dataset, d24 = deaths at collection"
    else:  # decision 6
        if a["d72"] != r["d72"]:
            raise SystemExit(f"d72 differs for {aid}: {a['d72']} vs {r['d72']}")
        if a["d24"] == "NA" and r["d24"] != "NA":
            src = f"{r['source']} ({r['d24_status']})"
            change(a, "d24", r["d24"], src)
            newdec.append(dict(table="arms", key=aid, change="d24 set", old_value="NA", new_value=r["d24"], rule="Nick 2 Dec (6)",
                               note=f"time_points extraction: {src}"))
            if r["d24_status"] == "derived from dataset":
                a["sources"] += " | 2 Dec: Sovegnon 2024 dataset, d24 = longevity <= 1 day (derived)"
        elif a["d24"] != r["d24"]:
            raise SystemExit(f"d24 differs for {aid}: {a['d24']} vs {r['d24']}")

# 7: Sovegnon 2024 trial 1 (dual_w10, LRS season): drop the 72 h counts, keep the 24 h counts. Per-mosquito Figshare data:
# untreated 0.6% (2/325) dead by 24 h but 51% (167/325) by 72 h, all on days 2-3 after collection; 31% in weeks 1-3 and
# 55% in weeks 4-6, when catches rose from 8-30 to 64-110 per week; holding temperature as in trial 2 (untreated 12% /
# 20%). The highest untreated 72 h in the data (median 6%). The same late deaths appear in every arm, so the 72 h counts
# would read holding mortality as delayed insecticide killing.
SOV = ("holding die-off in trial 1 (untreated 2/325 dead by 24 h, 167/325 by 72 h, on days 2-3, concentrated in weeks "
       "4-6); 72 h counts dropped, 24 h kept")
for a in [a for a in arms if a["trial"] == "dual_w10"]:
    assert a["d24"] != "NA", a["arm_id"]
    newdec.append(dict(table="arms", key=a["arm_id"], change="d72 dropped", old_value=a["d72"], new_value="NA",
                       rule="Nick 2 Dec (7)", note=f"Sovegnon 2024 trial 1: {SOV}"))
    change(a, "d72", "NA", f"Nick 2 Dec decision 7: {SOV}")

# checks
assert list(arms[0].keys()) == arm_cols
bad = []
for a in arms:
    v = {f: (None if a[f] == "NA" else a[f]) for f in ("n", "d24", "d72")}
    for f, x in v.items():
        if x is not None and (not x.isdigit()):
            bad.append((a["arm_id"], f"{f} not an integer: {x}"))
    n = int(v["n"])
    d24 = int(v["d24"]) if v["d24"] else None; d72 = int(v["d72"]) if v["d72"] else None
    if d24 is not None and d72 is not None and d24 > d72: bad.append((a["arm_id"], f"d24 {d24} > d72 {d72}"))
    if max(x for x in (d24, d72, 0) if x is not None) > n: bad.append((a["arm_id"], f"dead > n {n}"))
used = {a["trial"] for a in arms}
assert all(t["trial"] in used or any(b["trial"] == t["trial"] for b in bios) for t in trials)

wr(f"{V6}/arms.csv", arms, arm_cols)
wr(f"{V6}/trials.csv", trials, tr_cols)
wr(f"{V6}/bioassays.csv", bios, bio_cols)
wr(f"{V6}/decisions.csv", dec + newdec, dec_cols)
# candidates: extracted arms not in data_v5 (not added; decision 6 covers existing arms only)
cand = [dict(trial=r["trial"], paper=r.get("paper") or r.get("source_paper"), paper_arm=r.get("paper_arm", ""), type=r["type"],
             product=r["product"], age_years=r["age_years"], washes=r["washes"], n=r["n"], d24=r["d24"], d72=r["d72"],
             d24_status=r["d24_status"], source=r["source"])
        for r in rd(f"{TP}/time_points_primary.csv") + rd(f"{TP}/time_points_churcher.csv") if not r["arm_id"]]
wr(f"{V6}/candidate_arms.csv", cand, list(cand[0].keys()))
print("candidate arms (not added):", len(cand))
wr(f"{V6}/changes.csv", changes, ["arm_id", "field", "old", "new", "source"])
print("arms", len(arms), "trials", len(trials), "bioassays", len(bios), "changes", len(changes), "new decisions", len(newdec))
print("check exceptions:", bad or "none")
