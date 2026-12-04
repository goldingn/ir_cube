# Skeleton of the untreated (control) arms the joint_v3 trials need: one slot per (joint_v3 trial, hut sub-trial or
# round, species), with the treated arms it serves and the candidate counts already held in compiled or extracted
# files. The paper checks (work/*_checked.csv) verify and complete these; build_untreated.py assembles the output.
# Read-only on everything outside untreated/. Run: python3 untreated/build/skeleton.py
import csv, os, subprocess, json
D = os.environ.get("HUT_DIR", "analysis/hut_model")
CK = os.path.expanduser(os.environ.get("HUT_OUT", "~/ir_cube_checks/2026-11-30_epi_impact"))
MQ = f"{CK}/nash_replicate/Mosq-Net-Efficacy/data"
OUT = f"{D}/untreated/work/skeleton.csv"

def rd(p):
    with open(p, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))

arms = rd(f"{D}/joint_v3/arms.csv")
trials = [r["trial"] for r in rd(f"{D}/joint_v3/trials.csv")]
by_trial = {}
for a in arms:
    by_trial.setdefault(a["trial"], []).append(a["arm_id"])

# Nash A1 control columns (one value per trial x species), via R readxl
r = subprocess.run(["Rscript", "-e", """
suppressMessages({library(readxl); library(dplyr); library(jsonlite)})
d <- read_excel('%s/churcher_check/data/source/nash2021_mmc2_DatabaseA1.xlsx', 'Data')
x <- d %%>%% distinct(Trial_code, Species, Hut, Control_type, Control_total, Control_dead, Control_perc_dead)
cat(toJSON(x))""" % CK], capture_output=True, text=True, check=True)
nashA1 = json.loads(r.stdout)
mq = rd(f"{MQ}/mortality_data_from_Nash2021.csv")
allhut = rd(f"{MQ}/All Hut Studies April 2022 public.csv")
va = [x for x in rd(f"{D}/va/dual_ai_eht_arms.csv") if x["net_class"] == "untreated"]
ext = []
for k in ["agbevo2025", "bayili2019", "hughes2020", "kweka2019", "ngufor2022", "nounagnon2025", "oumbouke2019b",
          "syme2021", "tungu2021veeralin"]:
    ext += [x for x in rd(f"{D}/joint_v2/extract/{k}_arms.csv") if x["net_class"] == "untreated"]

def nash_ctrl(t, species=None):
    rows = [x for x in nashA1 if str(x["Trial_code"]) == t and (species is None or x["Species"] == species)]
    rows = {(x["Control_total"], x["Control_dead"]): x for x in rows}
    assert len(rows) == 1, (t, species, rows)
    x = list(rows.values())[0]
    return dict(n=x["Control_total"], d24=x["Control_dead"], d72="",
                cand_source=f"Nash 2021 Database A1 trial {t} ({x['Control_type']}, {x['Hut']} hut, {x['Species']}): "
                            f"Control_total {x['Control_total']}, Control_dead {x['Control_dead']} ({x['Control_perc_dead']}%)")

def va_ctrl(key, tid, sp=None):
    rows = [x for x in va if x["key"] == key and x["trial_id"] == tid and (sp is None or x["species_group"] == sp)]
    assert len(rows) == 1, (key, tid, sp, len(rows))
    x = rows[0]
    return dict(n=x["n_total"], d24=x["n_dead_24h"], d72=x["n_dead_72h"], hut=x["hut_design"],
                cand_source=f"va/dual_ai_eht_arms.csv ({key}, {tid}): {x['counts_source']}; exact {x['counts_exact']}")

def ext_ctrl(key, tid):
    rows = [x for x in ext if x["key"] == key and x["trial_id"] == tid]
    assert len(rows) == 1, (key, tid, len(rows))
    x = rows[0]
    return dict(n=x["n_total"], d24=x["n_dead_24h"], d72=x["n_dead_72h"], hut=x["hut_design"],
                cand_source=f"joint_v2/extract/{key}_arms.csv ({tid}): {x['counts_source']}; exact {x['counts_exact']}")

NASH_PAPER = {3: "asale2014", 4: "corbel2010", 5: "corbel2010", 6: "corbel2010", 7: "ketoh2018", 8: "koudou2011",
              9: "kweka2017", 10: "malima2013", 11: "malima2008", 12: "mosha2008", 13: "nguessan2016", 14: "ngufor2014a",
              15: "ngufor2017", 16: "ngufor2016stm", 17: "ngufor2014b", 18: "ngufor2014b", 21: "pennetier2013", 22: "toe2018",
              23: "toe2018", 24: "tungu2010", 26: "tungu2021", 27: "guillet2001", 33: "bayili2017", 34: "whopes2017",
              35: "tungu2021", 36: "unpub_pyr", 37: "unpub_pyr"}
slots = []
def slot(trial, sub, species, paper, treated, agent, **cand):
    assert set(treated) <= set(by_trial[trial]), (trial, treated)
    slots.append(dict(slot=f"{trial} | {sub} | {species}", trial=trial, sub_trial=sub, species=species, paper_id=paper,
                      treated_arms=" ".join(treated), agent=agent, cand_n=cand.get("n", ""), cand_d24=cand.get("d24", ""),
                      cand_d72=cand.get("d72", ""), cand_hut=cand.get("hut", ""), cand_source=cand.get("cand_source", "")))

# A. Churcher's 51 rows (Nash trials)
for t in [3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 21, 22, 23, 24, 26, 27, 33, 34, 35]:
    tr = f"Nash trial {t}"
    if t == 10:
        slot(tr, "Malima 2013", "An. gambiae", NASH_PAPER[t], ["P12"], "nash", **nash_ctrl(str(t), "An. gambiae"))
        slot(tr, "Malima 2013", "An. funestus", NASH_PAPER[t], ["P13"], "nash", **nash_ctrl(str(t), "An. funestus"))
    elif t == 11:
        slot(tr, "Malima 2008", "An. gambiae s.s.", NASH_PAPER[t], ["P14"], "nash", **nash_ctrl(str(t), "An. gambiae s.s."))
        slot(tr, "Malima 2008", "An. funestus", NASH_PAPER[t], ["P16"], "nash", **nash_ctrl(str(t), "An. funestus"))
    else:
        c = nash_ctrl(str(t))
        extra = {13: ("nguessan2016", "nguessan2016_cove"), 15: ("ngufor2017", "ngufor2017_cove_2015"),
                 26: ("tungu2021", "tungu2021_T1"), 35: ("tungu2021", "tungu2021_T2"), 33: ("bayili2017", "bayili2017_T1")}
        if t in extra:
            v = va_ctrl(*extra[t])
            c["cand_source"] += f" | {v['cand_source']}: n {v['n']}, 24 h {v['d24']}, 72 h {v['d72']}"
            if v["d72"] not in ("", "NA"): c["d72"] = v["d72"]
        slot(tr, f"Nash trial {t}", "", NASH_PAPER[t], by_trial[tr], "nash", **c)
for t, oid in [(36, "112"), (37, "140")]:
    m = [x for x in mq if x["Trial_code"] == str(t)][0]
    h = [x for x in allhut if x["Orig_ID"] == oid and x["is_treat"] == "0"][0]
    slot(f"Nash trial {t}", f"Nash trial {t} (unpublished)", m["Species"], "unpub_pyr", by_trial[f"Nash trial {t}"], "nash",
         n=m["Control_total"], d24=m["Control_dead"], d72=h["N_72h_mort"],
         cand_source=f"Mosq-Net-Efficacy data/mortality_data_from_Nash2021.csv trial {t}: Control_total {m['Control_total']}, "
                     f"Control_dead {m['Control_dead']}; 'All Hut Studies April 2022 public.csv' Orig_ID {oid} untreated row: "
                     f"N_total {h['N_total']}, N_24h_mort {h['N_24h_mort']}, N_72h_mort {h['N_72h_mort']} (Data_visible {h['Data_visible']})")

# B. newer pyrethroid-only rows
for tr, key in [("agbevo2025_Cove", "agbevo2025"), ("agbevo2025_Mibellon", "agbevo2025"), ("agbevo2025_Mbe", "agbevo2025"),
                ("bayili2019_VK_2016", "bayili2019"), ("hughes2020_Tengrela_2016wild", "hughes2020"),
                ("hughes2020_Tengrela_2017wild", "hughes2020"), ("ngufor2022_cove_2017", "ngufor2022"),
                ("nounagnon2025_cove_2022", "nounagnon2025"), ("oumbouke2019b_Mbe_2014", "oumbouke2019b"),
                ("syme2021_cove_2018", "syme2021")]:
    slot(tr, tr, "", key, by_trial[tr], "newpyr_pbo", **ext_ctrl(key, tr))
slot("kweka2019_MAGNet", "Kweka 2019 (MAGNet trial)", "An. funestus", "kweka2019", ["P56", "P57", "P58"], "newpyr_pbo",
     **ext_ctrl("kweka2019", "kweka2019_MAGNet"))
slot("kweka2019_MAGNet", "Tungu 2021 (Veeralin trial)", "An. funestus", "tungu2021veeralin", ["Q54", "Q55"], "newpyr_pbo",
     **ext_ctrl("tungu2021veeralin", "tungu2021veeralin_Veeralin"))

# C. PBO trials with their own comparator (candidates from Nash 2021 Database A2 where it has the trial)
A2 = {"pbo_adeogun2012_NewBussa": "61", "pbo_allossogbe2017_cove": "3", "pbo_mahande2018_magugu_2015": "18",
      "pbo_nguessan2010_Akron_2008": "23", "pbo_whopes2012olysetplus_Muheza_2012": "55"}
r = subprocess.run(["Rscript", "-e", """
suppressMessages({library(readxl); library(dplyr); library(jsonlite)})
d <- read_excel('%s/churcher_check/data/source/nash2021_mmc3_DatabaseA2.xlsx', 'Data')
x <- d %%>%% filter(is_treat == 0) %%>%% select(code = `Trial Code`, Mosquito_species, Hut, Site, N_total, N_24h_mort, N_72h_mort, Totals_known)
cat(toJSON(x))""" % CK], capture_output=True, text=True, check=True)
nashA2 = json.loads(r.stdout)
for tr, paper in [("pbo_adeogun2012_NewBussa", "adeogun2012"), ("pbo_allossogbe2017_cove", "allossogbe2017"),
                  ("pbo_alou2026_Mbe", "alou2026"), ("pbo_mahande2018_magugu_2015", "mahande2018"),
                  ("pbo_menze2020_mibellon_2016", "menze2020"), ("pbo_nguessan2010_Akron_2008", "nguessan2010"),
                  ("pbo_whopes2012olysetplus_Muheza_2012", "whopes2012"), ("pbo_yewhalaw2022_asendabo_2020", "yewhalaw2022")]:
    c = {}
    if tr in A2:
        x = [y for y in nashA2 if str(y["code"]) == A2[tr]]
        assert len(x) == 1, (tr, x)
        x = x[0]
        c = dict(n=x["N_total"], d24=x.get("N_24h_mort", ""), d72=x.get("N_72h_mort", ""), hut=x["Hut"],
                 cand_source=f"Nash 2021 Database A2 trial code {A2[tr]} untreated row ({x['Site']}, {x['Mosquito_species']}, "
                             f"{x['Hut']} hut): N_total {x['N_total']}, N_24h_mort {x.get('N_24h_mort', 'NA')}, Totals_known {x['Totals_known']}")
    slot(tr, tr, "", paper, by_trial[tr], "newpyr_pbo", **c)

# D. dual-AI trials (published) and Churcher's unpublished rows
for wi, key, tid, sp, treated, paper in [
    ("dual_w1", "camara2018", "camara2018_T1", None, ["D1", "A1"], "camara2018"),
    ("dual_w3", "syme2023a", "syme2023a_cove_2020", None, ["D8", "A8", "A9", "Q45"], "syme2023a"),
    ("dual_w10", "sovegnon2024", "sovegnon2024_T1", None, ["D15", "A16"], "sovegnon2024"),
    ("dual_w19", "sovegnon2024", "sovegnon2024_T2", None, ["D24", "A26", "Q44"], "sovegnon2024"),
    ("dual_w20", "agbevo2024", "agbevo2024_pooled_new", None, ["D25", "A27", "Q2"], "agbevo2024"),
    ("dual_w20", "fagbohoun2026", "fagbohoun2026_6m", None, ["D27", "A29"], "fagbohoun2026"),
    ("dual_w20", "syme2023b", "syme2023b_T1", None, ["D45", "A47", "Q46"], "syme2023b"),
    ("dual_w21", "fagbohoun2026", "fagbohoun2026_24m", None, ["D28", "A30"], "fagbohoun2026"),
    ("dual_w21", "syme2025", "syme2025_T1", None, ["D46", "A48", "Q47"], "syme2025"),
    ("dual_w22", "kibondo2022", "kibondo2022_main", None, ["D29", "A31"], "kibondo2022"),
    ("dual_w22", "kibondo2022", "kibondo2022_design1_exittrap", None, ["D30", "A32"], "kibondo2022"),
    ("dual_w22", "kibondo2022", "kibondo2022_design2_exittrap", "arabiensis", ["D31", "A33"], "kibondo2022"),
    ("dual_w23", "kibondo2022", "kibondo2022_design2_exittrap", "funestus", ["D32", "A34"], "kibondo2022"),
    ("dual_w24", "lissenden2025", "CSRS IG2", None, ["D33", "A35"], "lissenden2025"),
    ("dual_w25", "lissenden2025", "NIMR IG2", None, ["D34", "A36"], "lissenden2025"),
    ("dual_w26", "martin2024a", "martin2024a_12m", "gambiae", ["D35", "A37", "Q26"], "martin2024a"),
    ("dual_w26", "martin2024a", "martin2024a_24m", "gambiae", ["D37", "A39", "Q28"], "martin2024a"),
    ("dual_w26", "martin2024a", "martin2024a_36m", "gambiae", ["D39", "A41", "Q30"], "martin2024a"),
    ("dual_w27", "martin2024a", "martin2024a_12m", "funestus", ["D36", "A38", "Q25"], "martin2024a"),
    ("dual_w27", "martin2024a", "martin2024a_24m", "funestus", ["D38", "A40", "Q27"], "martin2024a"),
    ("dual_w27", "martin2024a", "martin2024a_36m", "funestus", ["D40", "A42", "Q29"], "martin2024a"),
    ("dual_w28", "oruni2026", "oruni2026_mayuge_wild", "funestus", ["D41", "A43", "Q38", "Q39"], "oruni2026"),
    ("dual_w29", "oruni2026", "oruni2026_mayuge_wild", "gambiae", ["D42", "A44", "Q40", "Q41"], "oruni2026"),
    ("dual_w30", "sanou2026", "Tengrela 2019-2021 pooled", None, ["D43", "A45"], "sanou2026"),
    ("dual_w31", "sanou2026", "Tiefora 2019-2021 pooled", None, ["D44", "A46"], "sanou2026"),
    ("dual_w32", "tchouakui2023", "tchouakui2023_T1", None, ["D47", "A49", "Q48"], "tchouakui2023"),
    ("dual_w33", "zahouli2023", "zahouli2023_T1", None, ["D48", "A50", "A51", "Q58"], "zahouli2023")]:
    slot(wi, tid, sp or "", paper, treated, "dual", **va_ctrl(key, tid, sp))
covered = {s["trial"] for s in slots}
for t in trials:
    if t not in covered:
        slot(t, "Churcher 2024 unpublished dual-AI row", "", "unpub_dual", by_trial[t], "none",
             cand_source="no source: unpublished row in Churcher et al. 2024's dual-AI fit; no control arm available")

# every treated arm served by exactly one slot
served = [a for s in slots for a in s["treated_arms"].split()]
assert len(served) == len(set(served)) == len(arms), (len(served), len(set(served)), len(arms))
with open(OUT, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(slots[0].keys()))
    w.writeheader(); w.writerows(slots)
print(len(slots), "slots;", sum(s["agent"] != "none" for s in slots), "with a control to find;",
      len({s["trial"] for s in slots}), "trials")
