# Skeleton of the field-aged hut arms (nets after months of household use) from the six papers in
# durability/hut_field_aged_arms.csv, with 24 h and 72 h counts from the extractions they came from
# (va/extract, pbo/extract), the joint_v3 trial of their unused reference arms and the reference arm ids.
# The paper check (work/aged_checked.csv) verifies these; build_untreated.py assembles data_aged_arms.csv.
# Run: python3 untreated/build/aged_skeleton.py
import os
import csv
D = os.environ.get("HUT_DIR", "analysis/hut_model")

def rd(p):
    with open(p, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))

dur = rd(f"{D}/durability/hut_field_aged_arms.csv")
rows = []
for src in ["va/extract", "pbo/extract"]:
    for k in ["agbevo2024", "fagbohoun2026", "martin2024a", "sanou2026", "sovegnon2024", "syme2025"]:
        try:
            rows += [dict(r, _src=src) for r in rd(f"{D}/{src}/{k}_arms.csv") if r["wash_status"] == "field-aged"]
        except FileNotFoundError:
            pass

def product(label):
    l = label.lower()
    if "ig2" in l or "interceptor g2" in l: return "Interceptor G2", "dual", "alpha-cypermethrin"
    if "ig1" in l or "interceptor" in l: return "Interceptor", "pyrethroid", "alpha-cypermethrin"
    if "permanet 3" in l or "p3" in l: return "PermaNet 3.0", "pbo", "deltamethrin"
    if "olyset plus" in l: return "Olyset Plus", "pbo", "permethrin"
    raise ValueError(label)

def months(s):
    s = s.lower()
    n = int(s.split()[0])
    return 12 * n if "year" in s.split()[1] else n

# unused reference arm (same product, same trial/round/species) and joint_v3 trial
REF = {("agbevo2024", "agbevo2024_12m"): ("dual_w20", {"Interceptor": "D25", "Interceptor G2": "A27", "PermaNet 3.0": "Q2"}),
       ("agbevo2024", "agbevo2024_24m"): ("dual_w20", {"Interceptor": "D25", "Interceptor G2": "A27", "PermaNet 3.0": "Q2"}),
       ("agbevo2024", "agbevo2024_36m"): ("dual_w20", {"Interceptor": "D25", "Interceptor G2": "A27", "PermaNet 3.0": "Q2"}),
       ("fagbohoun2026", "fagbohoun2026_6m"): ("dual_w20", {"Interceptor G2": "A29"}),
       ("fagbohoun2026", "fagbohoun2026_24m"): ("dual_w21", {"Interceptor G2": "A30"}),
       ("martin2024a", "martin2024a_12m", "gambiae"): ("dual_w26", {"Interceptor": "D35", "Interceptor G2": "A37", "Olyset Plus": "Q26"}),
       ("martin2024a", "martin2024a_24m", "gambiae"): ("dual_w26", {"Interceptor": "D37", "Interceptor G2": "A39", "Olyset Plus": "Q28"}),
       ("martin2024a", "martin2024a_36m", "gambiae"): ("dual_w26", {"Interceptor": "D39", "Interceptor G2": "A41", "Olyset Plus": "Q30"}),
       ("martin2024a", "martin2024a_12m", "funestus"): ("dual_w27", {"Interceptor": "D36", "Interceptor G2": "A38", "Olyset Plus": "Q25"}),
       ("martin2024a", "martin2024a_24m", "funestus"): ("dual_w27", {"Interceptor": "D38", "Interceptor G2": "A40", "Olyset Plus": "Q27"}),
       ("martin2024a", "martin2024a_36m", "funestus"): ("dual_w27", {"Interceptor": "D40", "Interceptor G2": "A42", "Olyset Plus": "Q29"}),
       ("sanou2026", "Tengrela 2019-2021 pooled"): ("dual_w30", {"Interceptor": "D43", "Interceptor G2": "A45"}),
       ("sanou2026", "Tiefora 2019-2021 pooled"): ("dual_w31", {"Interceptor": "D44", "Interceptor G2": "A46"}),
       ("sovegnon2024", "sovegnon2024_T1"): ("dual_w10", {"Interceptor": "D15"}),
       ("sovegnon2024", "sovegnon2024_T2"): ("dual_w19", {"Interceptor G2": "A26", "PermaNet 3.0": "Q44"}),
       ("syme2025", "syme2025_T1"): ("dual_w21", {"Interceptor": "D46", "Interceptor G2": "A48", "PermaNet 3.0": "Q47"})}

out, seen = [], set()
for r in rows:
    prod, typ, pyr = product(r["net_label"])
    sp = "funestus" if "funestus" in r["species"] else "gambiae"
    m = months(r["n_washes_or_months"])
    key = (r["key"], r["trial_id"], sp, prod, m)
    if key in seen:
        continue
    seen.add(key)
    ref = REF.get((r["key"], r["trial_id"], sp)) or REF[(r["key"], r["trial_id"])]
    in_dur = any(x["key"] == r["key"] and x["trial_id"] == r["trial_id"] and x["product"] == prod and int(x["months"]) == m
                 and x["species"].split()[1].startswith(sp[:4]) for x in dur)
    out.append(dict(slot=f"{r['key']} | {r['trial_id']} | {sp} | {prod} | {m} m", key=r["key"], sub_trial=r["trial_id"],
                    species=r["species"], trial=ref[0], product=prod, type=typ, pyrethroid=pyr, months=m,
                    ref_new_arm=ref[1][prod], cand_n=r["n_total"], cand_d24=r["n_dead_24h"], cand_d72=r["n_dead_72h"],
                    cand_source=f"{r['_src']}/{r['key']}_arms.csv: {r['counts_source']}; exact {r['counts_exact']}",
                    net_label=r["net_label"], in_durability_file=in_dur))
with open(f"{D}/untreated/work/aged_skeleton.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(out[0].keys()))
    w.writeheader(); w.writerows(out)
print(len(out), "aged arms;", sum(not o["in_durability_file"] for o in out), "not in durability/hut_field_aged_arms.csv")
for o in out:
    if not o["in_durability_file"]: print("  extra:", o["slot"])
