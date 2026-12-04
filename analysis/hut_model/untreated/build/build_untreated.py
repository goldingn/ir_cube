# Assemble the untreated (control) arms and the field-aged arms for the joint hut-trial model from the skeletons
# (skeleton.py, aged_skeleton.py) and the paper checks (work/*_checked.csv).
#   -> untreated/data_untreated_arms.csv   one row per untreated arm (ids U..., stable via build/ids_untreated.csv)
#   -> untreated/untreated_missing.csv     trials (or hut sub-trials) with no usable untreated arm, and why
#   -> untreated/data_aged_arms.csv        one row per field-aged arm (ids G..., stable via build/ids_aged.csv)
# Read-only outside untreated/. Run: python3 untreated/build/build_untreated.py
import csv, os, sys
D = "/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai"
U = f"{D}/untreated"
sys.path.insert(0, f"{D}/review_artifact/build")
from papers_spec import PAPERS
SHORT = {p["id"]: p["short"] for p in PAPERS}

def rd(p):
    with open(p, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))

def wr(p, rows, cols):
    with open(p, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=cols, extrasaction="ignore")
        w.writeheader(); w.writerows(rows)

def na(x):
    x = (x or "").strip()
    return "NA" if x in ("", "NA", "na", "None") else x

def stable_ids(path, keys, prefix):
    """Map each key to an id; ids already in `path` never change, new keys get the next number."""
    have = {r["key"]: r["id"] for r in rd(path)} if os.path.exists(path) else {}
    nxt = max([int(v[1:]) for v in have.values()] + [0]) + 1
    for k in keys:
        if k not in have:
            have[k] = f"{prefix}{nxt}"; nxt += 1
    wr(path, [{"key": k, "id": v} for k, v in have.items()], ["key", "id"])
    return have

arms = {a["arm_id"]: a for a in rd(f"{D}/joint_v3/arms.csv")}
trials = [t["trial"] for t in rd(f"{D}/joint_v3/trials.csv")]

# ---------------------------------------------------------------- untreated arms
sk = rd(f"{U}/work/skeleton.csv")
chk = {}
for name in ["nash", "newpyr_pbo", "dual"]:
    for r in rd(f"{U}/work/{name}_checked.csv"):
        assert r["slot"] not in chk, r["slot"]
        chk[r["slot"]] = r
# Decisions taken over the checks (each with its reason; the check files stay as the checkers wrote them)
OVERRIDE = {
    # 24 h: the treated arm P44 is Nash's 24 h count (112), not the WHOPES report's 25%, so the control's 24 h count
    # is Nash's too (82, which the report's 10% also allows: 82-89 all round to 10%); 72 h: Nash has none, so the
    # report's 11% x 853 = 94 (derived) is used.
    "Nash trial 33 | Nash trial 33 | ": dict(
        d24="82", agrees="FALSE",
        counts_source="n: Table 1, column 'Untreated', row 'Total females caught' 853; 24 h dead: Nash 2021 Database A1 "
                      "trial 33 (Control_dead 82); 72 h dead: WHOPES 2017 report Table 2.3, row 'Vallée de Kou, Burkina Faso "
                      "(4867)', column 'Untreated net', 11% x 853",
        flags="derived count (72 h); 24 h compilation only; % from WHOPES report, not the paper",
        notes="The paper shows control mortality only as a Fig. 2 bar. 24 h: Nash's 82 (9.6%), kept to match the treated "
              "arm P44 (Nash's 112/519); the WHOPES 2017 report of this trial (Table 2.2) prints 10%, which 82-89 all fit "
              "(round(10% x 853) = 85). 72 h: round(11% x 853) = 94 from the report's Table 2.3. If the report's values "
              "were used for both arms instead, P44 would be about 130 (25%) at 24 h."),
}
for k, v in OVERRIDE.items():
    chk[k].update(v)
need = [s for s in sk if s["agent"] != "none"]
missing_checks = [s["slot"] for s in need if s["slot"] not in chk]
assert not missing_checks, missing_checks
ids = stable_ids(f"{U}/build/ids_untreated.csv", [s["slot"] for s in need], "U")

out, missing = [], []
for s in sk:
    if s["agent"] == "none":
        missing.append(dict(trial=s["trial"], sub_trial=s["sub_trial"], treated_arms=s["treated_arms"],
                            reason="Unpublished row in Churcher et al. 2024's dual-AI fit: no source, so no untreated arm."))
        continue
    c = chk[s["slot"]]
    n, d24, d72 = na(c["n"]), na(c["d24"]), na(c["d72"])
    if n == "NA" or (d24 == "NA" and d72 == "NA"):
        missing.append(dict(trial=s["trial"], sub_trial=s["sub_trial"], treated_arms=s["treated_arms"],
                            reason="Untreated arm not usable: " + (c["notes"] or c["flags"] or "no count found")))
        continue
    out.append(dict(trial=s["trial"], arm_id=ids[s["slot"]], product="untreated", n=n, d24=d24, d72=d72,
                    hut_design=na(c["hut_design"]), source=f"{SHORT.get(s['paper_id'], s['paper_id'])}: {s['sub_trial']}",
                    counts_source=c["counts_source"], counts_exact=na(c["counts_exact"]), flags=c["flags"],
                    species=s["species"], sub_trial=s["sub_trial"], paper_id=s["paper_id"], treated_arms=s["treated_arms"],
                    agrees_with_compiled=na(c["agrees"]), compiled_candidate=f"n {s['cand_n'] or 'NA'}, 24 h {s['cand_d24'] or 'NA'}, "
                    f"72 h {s['cand_d72'] or 'NA'} ({s['cand_source']})", notes=c["notes"]))
for o in out:
    for k in ("n", "d24", "d72"):
        assert o[k] == "NA" or o[k].isdigit(), (o["arm_id"], k, o[k])
    assert all(int(o[k]) <= int(o["n"]) for k in ("d24", "d72") if o[k] != "NA"), o["arm_id"]
    if o["d24"] != "NA" and o["d72"] != "NA": assert int(o["d72"]) >= int(o["d24"]), o["arm_id"]
UCOLS = ["trial", "arm_id", "product", "n", "d24", "d72", "hut_design", "source", "counts_source", "counts_exact", "flags",
         "species", "sub_trial", "paper_id", "treated_arms", "agrees_with_compiled", "compiled_candidate", "notes"]
wr(f"{U}/data_untreated_arms.csv", out, UCOLS)
wr(f"{U}/untreated_missing.csv", missing, ["trial", "sub_trial", "treated_arms", "reason"])
with_u = {o["trial"] for o in out}
print(f"untreated arms: {len(out)} in {len(with_u)} of {len(trials)} trials; trials without: {len(set(trials) - with_u)}")
part = sorted({m["trial"] for m in missing} & with_u)
if part: print("trials with a control for some hut sub-trials only:", part)

# ---------------------------------------------------------------- field-aged arms
ask = rd(f"{U}/work/aged_skeleton.csv")
ach = {r["slot"]: r for r in rd(f"{U}/work/aged_checked.csv")}
assert set(ach) == {a["slot"] for a in ask}, set(ach) ^ {a["slot"] for a in ask}
gids = stable_ids(f"{U}/build/ids_aged.csv", [a["slot"] for a in ask], "G")
# untreated arm of each aged arm's hut trial: same joint_v3 trial and sub-trial (and species where split)
def untreated_for(a):
    sp = "funestus" if "funestus" in a["species"] else "gambiae"
    hits = [o for o in out if o["trial"] == a["trial"] and
            (o["sub_trial"] == a["sub_trial"] or a["ref_new_arm"] in o["treated_arms"].split())]
    if len(hits) > 1: hits = [o for o in hits if sp in o["species"]] or hits
    return hits[0]["arm_id"] if len(hits) == 1 else "NA"
aout = []
for a in ask:
    c = ach[a["slot"]]
    ref = arms[a["ref_new_arm"]]
    assert ref["trial"] == a["trial"] and ref["type"] == a["type"], (a["slot"], ref)
    comparator = a["ref_new_arm"] if a["type"] == "pyrethroid" else ref["comparator"]
    aout.append(dict(arm_id=gids[a["slot"]], trial=a["trial"], type=a["type"], product=a["product"], pyrethroid=a["pyrethroid"],
                     n=na(c["n"]), d24=na(c["d24"]), d72=na(c["d72"]), comparator=comparator, records=1,
                     sources=f"field-aged: {a['sub_trial']}", months=na(c["months"]) if na(c["months"]) != "NA" else a["months"],
                     source=f"{SHORT.get(a['key'], a['key'])}: {a['sub_trial']}", counts_source=c["counts_source"],
                     ref_new_arm=a["ref_new_arm"], untreated_arm=untreated_for(a), species=a["species"], sub_trial=a["sub_trial"],
                     paper_id=a["key"], counts_exact=na(c["counts_exact"]), agrees_with_extraction=na(c["agrees"]),
                     tested_when=c["tested_when"], holes=c["holes"], flags=c["flags"], notes=c["notes"]))
for o in aout:
    for k in ("n", "d24", "d72"):
        assert o[k] == "NA" or o[k].isdigit(), (o["arm_id"], k, o[k])
    assert all(int(o[k]) <= int(o["n"]) for k in ("d24", "d72") if o[k] != "NA"), o["arm_id"]
ACOLS = ["arm_id", "trial", "type", "product", "pyrethroid", "n", "d24", "d72", "comparator", "records", "sources", "months",
         "source", "counts_source", "ref_new_arm", "untreated_arm", "species", "sub_trial", "paper_id", "counts_exact",
         "agrees_with_extraction", "tested_when", "holes", "flags", "notes"]
wr(f"{U}/data_aged_arms.csv", aout, ACOLS)
print(f"aged arms: {len(aout)} in trials {sorted({o['trial'] for o in aout})}; without an untreated arm: "
      f"{[o['arm_id'] for o in aout if o['untreated_arm'] == 'NA']}")
