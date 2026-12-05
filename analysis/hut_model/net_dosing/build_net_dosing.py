# ARCHIVED SNAPSHOT (copied 5 Dec 2026 from the working folder ~/ir_cube_checks/2026-11-30_epi_impact; not rerun since).
# Paths below are the working-folder originals; to rerun, repoint them with analysis/hut_model/paths.R (HUT, HUT_OUT).
"""Build net_dosing/products.csv and net_dosing/trials.csv from data_v5 arms plus hand-entered,
sourced product specifications and trial facts (read from the papers listed in each row)."""
import csv, collections

D5 = "/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/joint_v4/data_v5/"
OUT = "/home/nick/ir_cube_checks/2026-11-30_epi_impact/dual_ai/net_dosing/"

arms = [r for r in csv.DictReader(open(D5 + "arms.csv")) if r["type"] in ("pyrethroid", "dual")]
trials = {r["trial"]: r for r in csv.DictReader(open(D5 + "trials.csv"))}


def norm(p):
    if p.startswith("Interceptor G2"): return "Interceptor G2"
    if p.startswith("PermaNet Dual"): return "PermaNet Dual"
    if p.startswith("Interceptor"): return "Interceptor"
    if p.startswith("PermaNet 2.0"): return "PermaNet 2.0"
    if p == "PermaNet": return "PermaNet (original)"
    if p.startswith("Olyset"): return "Olyset Net"
    if p.startswith("DuraNet"): return "DuraNet"
    if p.startswith("MAGNet"): return "MAGNet"
    if p.startswith("DawaPlus 2.0"): return "DawaPlus 2.0"
    if p == "Royal Sentry 2.0": return "Royal Sentry 2.0"
    if p == "Royal Sentry": return "Royal Sentry"
    if p == "Yorkool": return "Yorkool LN"
    raise ValueError(p)


for a in arms:
    a["prod"] = norm(a["product"])

# ---------------------------------------------------------------- products
WHO = "https://extranet.who.int/prequal/sites/default/files/vcp-documents/"
P = {}
P["Interceptor G2"] = dict(
    net_type="dual-AI", manufacturer="BASF",
    pyrethroid="alpha-cypermethrin",
    pyrethroid_target_g_per_kg="2.4 (100 denier); 3.2 (75 denier)",
    pyrethroid_target_mg_per_m2="100",
    second_ai="chlorfenapyr",
    second_ai_target_g_per_kg="4.8 (100 denier); 6.4 (75 denier)",
    second_ai_target_mg_per_m2="200",
    tolerance="+/-25% of declared g/kg",
    fabric="knitted multifilament polyester (minimum 32 filaments)",
    denier="75 or 100; every trial paper that states it used 100 denier",
    fabric_mass_g_per_m2="40 (100 denier); 30 (75 denier)",
    treatment_technology="coated: both AIs in a resin/binder coating on the filaments",
    part_net_differences="none (whole net same treatment)",
    spec_source="WHO specification 454+570/LN (July 2019), clauses 2.2-2.3 and Note 6 (" + WHO + "WHOVC-SP_Alpha-cypermethrin%2BChlorfenapyr_Coated%20LN_2019.pdf); WHOPES 2017 report (WHO/HTM/NTD/WHOPES/2017.04) section 2 (local: review_artifact/pdf/whopes2017.pdf)",
    other_sources="100 denier stated in N'Guessan 2016, Bayili 2017, Camara 2018, Tungu 2021, Kibondo 2022, Sovegnon 2024 Table 1, Agbevo 2024 (fabric 40 g/m2), Syme 2023a, Syme 2025, Sanou 2026 Supp Table 4",
    disagreements="Oruni 2026 Table 1 describes IG2 as 'impregnated in polyester and polyethylene' (all other sources: polyester); Martin 2024a/2024b write 'incorporating' for a coated product (wording only)",
    notes="",
)
P["PermaNet Dual"] = dict(
    net_type="dual-AI", manufacturer="Vestergaard",
    pyrethroid="deltamethrin",
    pyrethroid_target_g_per_kg="2.1",
    pyrethroid_target_mg_per_m2="84",
    second_ai="chlorfenapyr",
    second_ai_target_g_per_kg="5.0",
    second_ai_target_mg_per_m2="200",
    tolerance="+/-25% of declared g/kg; mass per unit area 40 +/-10% g/m2 (Zahouli 2023 Table 2)",
    fabric="polyester",
    denier="100",
    fabric_mass_g_per_m2="40",
    treatment_technology="coated",
    part_net_differences="none",
    spec_source="WHO PQ P-03228, WHOPAR Part 4 (June 2023), 'Nominal Concentrations: 84 mg/m2 (deltamethrin), 200 mg/m2 (chlorfenapyr)' and '(Deltamethrin: 2.1g/kg + Chlorfenapyr: 5.0 g/kg)' (" + WHO + "P-03228%20-%20part4v2.pdf); prequalified March 2023",
    other_sources="Syme 2023a Sci Rep 13:12232 Methods (100 denier polyester, 2.1 and 5 g/kg); Zahouli 2023 Malar J 22:36 Methods and Table 2; Syme 2024 PLoS One 19:e0298513 Methods",
    disagreements="none found",
    notes="",
)
P["Interceptor"] = dict(
    net_type="pyrethroid-only", manufacturer="BASF",
    pyrethroid="alpha-cypermethrin",
    pyrethroid_target_g_per_kg="5.0 (100 denier); 6.7 (75 denier)",
    pyrethroid_target_mg_per_m2="200",
    second_ai="none", second_ai_target_g_per_kg="", second_ai_target_mg_per_m2="",
    tolerance="+/-25% of declared g/kg (= +/-50 mg/m2)",
    fabric="multifilament polyester (minimum 32 filaments)",
    denier="75 or 100; 100 in N'Guessan 2016, Bayili 2017, Camara 2018, Tungu 2021, Kibondo 2022, Sovegnon 2024, Agbevo 2024, Syme 2025, Sanou 2026; 75 in Malima 2013 (Nash trial 10)",
    fabric_mass_g_per_m2="40 (100 denier, Agbevo 2024 Methods); 30 implied for 75 denier",
    treatment_technology="coated: formulation with polymeric binder on the filaments",
    part_net_differences="none",
    spec_source="WHO specification 454/LN/1 (August 2015), clause 2.2 and Note 6 (" + WHO + "WHOVC-SP_Alpha-cypermethrin_Coated%20LN_2015.pdf)",
    other_sources="Malima 2013 Parasit Vectors 6:296 Methods (75 denier, 6.7 g/kg = 200 mg/m2); Agbevo 2024 Malar J 23:388 Methods (100 denier, 5 g/kg, 200 mg/m2, 40 g/m2)",
    disagreements="Oruni 2026 Table 1 says 'impregnated in polyester'; Sanou 2026 calls it 'Interceptor G1' (same product)",
    notes="",
)
P["PermaNet 2.0"] = dict(
    net_type="pyrethroid-only", manufacturer="Vestergaard",
    pyrethroid="deltamethrin",
    pyrethroid_target_g_per_kg="1.4 (100 and 150 denier); 1.8 (75 denier)",
    pyrethroid_target_mg_per_m2="55 (WHO spec Notes; = 1.4 x 40 or 1.8 x 30)",
    second_ai="none", second_ai_target_g_per_kg="", second_ai_target_mg_per_m2="",
    tolerance="+/-25% of declared g/kg",
    fabric="multifilament polyester",
    denier="75, 100 or 150; 100 in Corbel 2010 (VK only), Syme 2023a, Sovegnon 2024, Zahouli 2023 (mass 43.4 g/m2); 75 in Corbel 2010 (Malanville, Pitoa) and Tungu 2010",
    fabric_mass_g_per_m2="40 (100 and 150 denier); 30 (75 denier)",
    treatment_technology="coated",
    part_net_differences="none",
    spec_source="WHO specification 333/LN/1 (September 2020), clause 2.2 and clause 3.1 (" + WHO + "WHOVC-SP_Deltamethrin_Coated%20LN%20_2020.pdf)",
    other_sources="Koudou 2011 and Ngufor 2014b ('55 mg/m2'); Toe 2018 Table 1 (5.5 x 10^-5 kg/m2); Syme 2023a and Sovegnon 2024 Table 1 (100 denier, 1.4 g/kg)",
    disagreements="Tungu 2010 Methods gives 1.8 g/kg (75 denier) as 'approx. 62 mg/m2' rather than 55; Menze 2020 Table 1 gives 1.8 g/kg without denier",
    notes="",
)
P["PermaNet (original)"] = dict(
    net_type="pyrethroid-only", manufacturer="Vestergaard Frandsen",
    pyrethroid="deltamethrin",
    pyrethroid_target_g_per_kg="not stated",
    pyrethroid_target_mg_per_m2="50",
    second_ai="none", second_ai_target_g_per_kg="", second_ai_target_mg_per_m2="",
    tolerance="not stated",
    fabric="polyester", denier="not stated", fabric_mass_g_per_m2="not stated",
    treatment_technology="'wash-resistant formulation' (coated)",
    part_net_differences="none",
    spec_source="Guillet 2001 Med Vet Entomol 15:105-112, abstract (Europe PMC MED/11297094): 'PermaNet wash-resistant formulation of deltamethrin 50 mg/m2'",
    other_sources="", disagreements="", notes="Pre-WHOPES product, not PermaNet 2.0 (review note on Nash trial 27).",
)
P["Olyset Net"] = dict(
    net_type="pyrethroid-only", manufacturer="Sumitomo Chemical",
    pyrethroid="permethrin",
    pyrethroid_target_g_per_kg="20",
    pyrethroid_target_mg_per_m2="not in WHO spec; papers give 860 (Toe 2018, Menze 2020: 8.6 x 10^-4 kg/m2) or 1000 (Tchouakui 2023 Table 1)",
    second_ai="none", second_ai_target_g_per_kg="", second_ai_target_mg_per_m2="",
    tolerance="+/-25% (WHO 2014 evaluation; earlier +/-3 g/kg)",
    fabric="monofilament polyethylene", denier="150", fabric_mass_g_per_m2="not in spec",
    treatment_technology="incorporated into the fibre",
    part_net_differences="none",
    spec_source="WHO specification 331/LN (April 2014), clauses 1 and 2.2 (" + WHO + "WHOVC-SP_Permethrin%20(40%2060%20cis%20trans%20isomer%20ratio)_Incorporated%20LN_2014.pdf)",
    other_sources="Toe 2018 Table 1; Menze 2020 Table 1; Tchouakui 2023 Table 1",
    disagreements="mg/m2 differs between papers (860 vs 1000)", notes="",
)
P["DawaPlus 2.0"] = dict(
    net_type="pyrethroid-only", manufacturer="TANA Netting",
    pyrethroid="deltamethrin",
    pyrethroid_target_g_per_kg="2.0 (100 and 150 denier); 2.7 (75 denier)",
    pyrethroid_target_mg_per_m2="80",
    second_ai="none", second_ai_target_g_per_kg="", second_ai_target_mg_per_m2="",
    tolerance="+/-25% of declared g/kg",
    fabric="multifilament polyester", denier="75, 100 or 150; 100 in Bayili 2019",
    fabric_mass_g_per_m2="30 (75), 40 (100), 42 (150 denier)",
    treatment_technology="coated", part_net_differences="none",
    spec_source="WHO specification 333/LN/2 (January 2019), clause 2.2 and Note 7 (same compilation as PermaNet 2.0)",
    other_sources="Bayili 2019 PLoS One Methods (100 denier, 2.0 g/kg, 80 mg/m2); Toe 2018 Table 1 (8.0 x 10^-5 kg/m2)",
    disagreements="none", notes="",
)
P["Yorkool LN"] = dict(
    net_type="pyrethroid-only", manufacturer="Tianjin Yorkool",
    pyrethroid="deltamethrin",
    pyrethroid_target_g_per_kg="1.4 (100 and 150 denier); 1.8 (75 denier)",
    pyrethroid_target_mg_per_m2="55",
    second_ai="none", second_ai_target_g_per_kg="", second_ai_target_mg_per_m2="",
    tolerance="+/-25% of declared g/kg",
    fabric="multifilament polyester", denier="75 implied in Ketoh 2018 (target 1.8 g/kg)",
    fabric_mass_g_per_m2="30 (75 denier); 40 (100, 150 denier)",
    treatment_technology="coated", part_net_differences="none",
    spec_source="WHO specification 333/LN/1 (September 2020), clause 2.2 (Yorkool LN named in the footnote)",
    other_sources="Ketoh 2018 PLoS One Table 6 (target 1.8 g/kg)", disagreements="none", notes="",
)
for name, mf in (("MAGNet", "V.K.A. Polymers"), ("DuraNet", "Shobikaa Impex"), ("Royal Sentry", "Disease Control Technologies")):
    P[name] = dict(
        net_type="pyrethroid-only", manufacturer=mf,
        pyrethroid="alpha-cypermethrin",
        pyrethroid_target_g_per_kg="5.8", pyrethroid_target_mg_per_m2="261",
        second_ai="none", second_ai_target_g_per_kg="", second_ai_target_mg_per_m2="",
        tolerance="+/-25% of declared g/kg",
        fabric="monofilament high-density polyethylene", denier="150",
        fabric_mass_g_per_m2="45 implied (261/5.8)",
        treatment_technology="incorporated into the fibre", part_net_differences="none",
        spec_source="WHO specification 454/LN/2 (September 2019), clauses 1 and 2.2 and Note 7 '5.8 is equivalent to 261 mg/m2' (" + WHO + "WHOVC-SP_Alpha-cypermethrin_Incorporated%20LN_2020.pdf)",
        other_sources={"MAGNet": "Oumbouke 2019b Methods (5.8 g/kg); Fagbohoun 2026 product list",
                       "DuraNet": "Syme 2021 Methods (261 mg/m2); Agbevo 2025 Methods (150 denier HDPE, 5.8 g/kg)",
                       "Royal Sentry": "Tchouakui 2023 Table 1 (261 mg/m2, polyethylene)"}[name],
        disagreements="none", notes="",
    )
P["Royal Sentry 2.0"] = dict(
    net_type="pyrethroid-only", manufacturer="Disease Control Technologies",
    pyrethroid="alpha-cypermethrin",
    pyrethroid_target_g_per_kg="5.8", pyrethroid_target_mg_per_m2="203",
    second_ai="none", second_ai_target_g_per_kg="", second_ai_target_mg_per_m2="",
    tolerance="+/-25% of declared g/kg; mass 35 +/-10% g/m2",
    fabric="monofilament high-density polyethylene", denier="120 +/-5",
    fabric_mass_g_per_m2="35",
    treatment_technology="incorporated into the fibre", part_net_differences="none",
    spec_source="WHO specification 454/LN/4 (September 2020), clause 2.2, clause 3.1 and evaluation text ('5.8 g/kg ... corresponding to 203 mg/m2 (fabric weight = 35 g/m2)') (same compilation as MAGNet)",
    other_sources="Nounagnon 2025 Parasit Vectors (alpha-cypermethrin-only comparator)", disagreements="none", notes="",
)

by = collections.defaultdict(list)
for a in arms:
    by[a["prod"]].append(a)
order = ["Interceptor G2", "PermaNet Dual", "Interceptor", "PermaNet 2.0", "Royal Sentry", "DuraNet", "MAGNet",
         "Royal Sentry 2.0", "Olyset Net", "DawaPlus 2.0", "Yorkool LN", "PermaNet (original)"]
assert set(order) == set(by), set(by) ^ set(order)
pcols = ["product", "net_type", "manufacturer", "raw_product_strings_in_data_v5", "n_arms", "n_arms_unused",
         "n_arms_field_aged", "n_arms_with_d72", "n_arms_product_assumed", "n_trials", "pyrethroid",
         "pyrethroid_target_g_per_kg", "pyrethroid_target_mg_per_m2", "second_ai", "second_ai_target_g_per_kg",
         "second_ai_target_mg_per_m2", "tolerance", "fabric", "denier", "fabric_mass_g_per_m2",
         "treatment_technology", "part_net_differences", "spec_source", "other_sources", "disagreements", "notes"]
with open(OUT + "products.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=pcols)
    w.writeheader()
    for name in order:
        rs = by[name]
        row = dict(P[name])
        row.update(product=name,
                   raw_product_strings_in_data_v5=" | ".join(sorted(set(r["product"] for r in rs))),
                   n_arms=len(rs),
                   n_arms_unused=sum(r["age_years"] == "0" for r in rs),
                   n_arms_field_aged=sum(r["age_years"] != "0" for r in rs),
                   n_arms_with_d72=sum(r["d72"] != "NA" for r in rs),
                   n_arms_product_assumed=sum("assumed" in r["product"] for r in rs),
                   n_trials=len(set(r["trial"] for r in rs)))
        assert {r["pyrethroid"] for r in rs} == {row["pyrethroid"]}
        w.writerow(row)

# ---------------------------------------------------------------- trials
NOM = {"Interceptor G2": 100, "PermaNet Dual": 84, "Interceptor": 200, "PermaNet 2.0": 55, "Royal Sentry": 261,
       "MAGNet": 261, "DuraNet": 261, "Royal Sentry 2.0": 203, "DawaPlus 2.0": 80, "Yorkool LN": 55,
       "PermaNet (original)": 50, "Olyset Net": "860-1000 (not in WHO spec)"}
UNPUB = ("Unpublished trial row of Churcher et al. 2024 (Lancet Glob Health 12:e1973) Fig. 1A; products assumed "
         "(IG2 vs Interceptor). Churcher 2024 Methods: 'Data were restricted to unwashed WHO recommended ITN products. "
         "Two brands of pyrethroid-pyrrole ITNs were included (Interceptor G2 ... and PermaNet Dual)', so a row could "
         "be PermaNet Dual. No paper to read.")
T = {}  # trial -> dict of hand-entered fields


def t(key, **kw):
    T[key] = kw


t("Nash trial 13", papers="N'Guessan 2016 PLoS One 11:e0165925",
  wash_tested="IG2 and Interceptor each unwashed, 15 and 20 washes (1-day interval); chlorfenapyr CTN",
  data_state="unwashed, new (A2 = IG2 0 washes 697; P20 = Interceptor 0 washes 631; Table 2)",
  fabric="all nets 100 denier polyester (Methods)",
  m_dual="96 +/-5 mg/m2 unused (not hut) nets; 79 +/-1.5 mg/m2 unwashed hut net after trial",
  m_comp="165 +/-12 mg/m2 unused nets; 161 +/-15 mg/m2 unwashed hut net after trial",
  m_ratio="0.58 (unused); 0.49 (hut nets after trial)", basis="mg/m2",
  m_src="N'Guessan 2016 Results 'Chemical analysis and bio-activity' and Fig 2A (BASF, CIPAC 454/LN); WHOPES 2017 Table 2.6 'Benin' gives 2.40 and 4.13 g/kg (converted at 40 g/m2)",
  bio="Kisumu cone 3 min, 72 h mortality, unwashed: Interceptor 100%, IG2 58% (WHOPES 2017 text: 49%), chlorfenapyr CTN 42%; tunnel 94-100% for all",
  notes="After 15-20 washes IG2 kept 63 mg/m2 (80%) alpha-cypermethrin vs Interceptor 14 mg/m2 (9%).")
t("Nash trial 15", papers="Ngufor 2017 Malar J 16:340 (also WHOPES 2017 'Cove study 2')",
  wash_tested="all nets unwashed (Methods: 'All mosquito nets used in the study were unwashed')",
  data_state="unwashed, new", fabric="not stated; Interceptor 200 mg/m2, IG2 100 mg/m2 alpha-cypermethrin (Methods)",
  m_dual="not reported", m_comp="not reported", m_ratio="", basis="", m_src="", bio="", notes="")
t("Nash trial 26", papers="Tungu 2021 Malar J 20:180 trial 1 (Nov-Dec 2015); WHOPES 2017 'Muheza'",
  wash_tested="IG2 and Interceptor each unwashed and 20 washes (1-day interval); chlorfenapyr CTN",
  data_state="unwashed, new (A4 = IG2 0 washes 63; P42 = Interceptor 0 washes 94; Table 1)",
  fabric="all nets 100 denier (Methods)",
  m_dual="2.12 g/kg after trial (no pre-trial sample)", m_comp="3.63 g/kg after trial (no pre-trial sample)",
  m_ratio="0.58 (after trial)", basis="g/kg (same 100 denier fabric)",
  m_src="Tungu 2021 Table 4; WHOPES 2017 Table 2.7 'Muheza'",
  bio="Kisumu cone 3 min (WHOPES 2017 text, trial 1): unwashed Interceptor 96% (72 h); unwashed IG2 60% (24 h), 85% (48 h), 100% (72 h)",
  notes="Interceptor 3.63 g/kg is below the 3.75 g/kg lower limit for 100 denier (5.0 g/kg -25%).")
t("Nash trial 35", papers="Tungu 2021 Malar J 20:180 trial 2 (May-Jul 2016, the WHOPES trial)",
  wash_tested="IG2 and Interceptor each unwashed and 20 washes; chlorfenapyr CTN",
  data_state="unwashed, new (A6 = IG2 0 washes 103; P48 = Interceptor 0 washes 80; Table 1)",
  fabric="all nets 100 denier (Methods)",
  m_dual="2.81 g/kg before trial; 2.85 g/kg after trial", m_comp="5.55 g/kg before trial; 5.18 g/kg after trial",
  m_ratio="0.51 (before trial); 0.55 (after)", basis="g/kg (same 100 denier fabric)",
  m_src="Tungu 2021 Table 4 and Results 'Chemical analysis' (CRA-W, GC-FID); WHOPES 2017 Table 2.10 (3 nets each: IG2 2.81, 2.79, 2.77; Interceptor 5.55, 5.38, 5.37 g/kg)",
  bio="Tungu 2021 Results: Kisumu cone 72 h unwashed IG1 96%, unwashed IG2 '100% after 24 h' (conflicts with WHOPES 2017 text for trial 1, above)",
  notes="")
t("Nash trial 33", papers="Bayili 2017 Malar J 16:190; WHOPES 2017 'Burkina Faso'",
  wash_tested="IG2 and Interceptor each unwashed and 20 washes; chlorfenapyr net",
  data_state="unwashed, new (A28 = IG2 unwashed 626; P44 = Interceptor unwashed 519; Table 1)",
  fabric="all nets 100 denier polyester, factory-coated (Methods)",
  m_dual="2.10 g/kg (84 mg/m2) before washing; 2.00 g/kg after trial", m_comp="5.20 g/kg (208 mg/m2) before washing; 4.00 g/kg after trial",
  m_ratio="0.40 (before); 0.50 (after trial)", basis="g/kg converted by WHOPES from mg/m2 at 40 g/m2",
  m_src="WHOPES 2017 Tables 2.6 and 2.7 'Burkina Faso'; Bayili 2017 Fig 4 (IG2 only, figure)",
  bio="Kisumu cone with 30-min exposure: 100% for all nets (not discriminating)", notes="")
t("dual_w1", papers="Camara 2018 Parasite 25:42 (M'be); WHOPES 2017 'M'be, Cote d'Ivoire' (Camara et al. 2017)",
  wash_tested="IG2 and Interceptor each unwashed and 20 washes (1-day interval); chlorfenapyr CTN",
  data_state="unwashed, new (A1 = IG2 unwashed 305; D1 = Interceptor unwashed 255; Table 3)",
  fabric="all nets 100 denier polyester (Methods)",
  m_dual="2.71 and 2.73 g/kg (2 nets) before; 2.64 g/kg after trial", m_comp="5.52 and 6.86 g/kg (2 nets) before; 5.70 g/kg after trial",
  m_ratio="0.44 (means before); 0.46 (after trial)", basis="g/kg (same 100 denier fabric)",
  m_src="WHOPES 2017 Table 2.10 'Phase II: Cote d'Ivoire' and text (CRA-W, GC-FID); Camara 2018 reports no chemistry",
  bio="Kisumu cone 3 min before washing: Interceptor KD 97%, 72 h mortality 99%; IG2 KD 61%, 72 h 42%; 30 min: IG2 81%. After 20 washes both 100%. After trial: unwashed IG2 35% vs Interceptor 100% (Table 2)",
  notes="One Interceptor net (6.86 g/kg) was above the +25% limit (WHOPES 2017).")
t("dual_w3", papers="Syme 2023a Sci Rep 13:12232 (Cove, Nov 2020-Jan 2021)",
  wash_tested="PermaNet 2.0, PermaNet 3.0, IG2 and PermaNet Dual each unwashed and 20 washes",
  data_state="unwashed, new (D8 = PermaNet 2.0 490; A8 = IG2 623; A9 = PermaNet Dual 459; Table 3)",
  fabric="IG2 and PermaNet Dual 100 denier polyester; PermaNet 2.0 polyester 1.4 g/kg (= 100 denier spec) (Methods)",
  m_dual="PermaNet Dual deltamethrin 2.29 g/kg; IG2 alpha-cypermethrin 2.42 g/kg (unwashed)", m_comp="PermaNet 2.0 deltamethrin 1.25 g/kg (unwashed)",
  m_ratio="PermaNet Dual/PermaNet 2.0 = 1.83; IG2/PermaNet 2.0 not comparable (different pyrethroid)", basis="g/kg (both 100 denier)",
  m_src="Syme 2023a Table 5 (CRA-W)",
  bio="Kisumu cone 3 min, unwashed, before trial (Supp Table S2): PermaNet 2.0 KD 100%, 72 h 100%; IG2 KD 77%, 72 h 17%; PermaNet Dual KD 90%, 72 h 46%",
  notes="Two dual-AI products share one comparator.")
t("dual_w10", papers="Sovegnon 2024 Parasit Vectors 17:300, trial 1 (Za-Kpota, Jul-Aug 2021)",
  wash_tested="new nets, not washed; field-aged nets used 2 years in Burkina Faso households",
  data_state="A16 IG2 and D15 Interceptor new (age 0); G25 Interceptor field-aged 2 years",
  fabric="Interceptor and IG2 both 100 denier polyester (Table 1)",
  m_dual="not reported", m_comp="not reported", m_ratio="", basis="", m_src="", bio="", notes="")
t("dual_w19", papers="Sovegnon 2024 Parasit Vectors 17:300, trial 2 (Za-Kpota, Sep-Nov 2021)",
  wash_tested="new nets, not washed; field-aged nets used 2 years",
  data_state="A26 IG2 and D24 PermaNet 2.0 new (age 0); G26 IG2 field-aged 2 years",
  fabric="IG2 100 denier polyester; PermaNet 2.0 100 denier polyester, 1.4 g/kg (Table 1)",
  m_dual="not reported", m_comp="not reported", m_ratio="", basis="", m_src="", bio="", notes="Comparator carries a different pyrethroid (deltamethrin).")
t("dual_w20", papers="Agbevo 2024 Malar J 23:388 (A27/D25 new pooled; G1-G6 field-aged); Syme 2023b Malar J 22:214 trial 1 (A47/D45); Fagbohoun 2026 PLOS Glob Public Health (doi 10.1371/journal.pgph.0005306) 6-month round (A29/D27; G7)",
  wash_tested="Agbevo 2024: new unused nets and household nets at 12/24/36 months; Syme 2023b: new unused nets; Fagbohoun 2026: new unwashed nets and IG2 used 6 months in Mozambique",
  data_state="all age-0 arms new and unwashed; G arms household use (age_years 0.5-3)",
  fabric="Agbevo 2024: Interceptor and IG2 both 100 denier polyester, 40 g/m2",
  m_dual="Agbevo 2024: 2.6 g/kg new; Syme 2023b trial 1: 2.6 g/kg before, 2.6 after",
  m_comp="Agbevo 2024: 6.3 g/kg new; Syme 2023b trial 1: 5.3 g/kg before, 5.9 after",
  m_ratio="0.41 (Agbevo 2024 new); 0.49 (Syme 2023b before) / 0.44 (after)", basis="g/kg (same 100 denier, 40 g/m2 fabric)",
  m_src="Agbevo 2024 Supplementary Table S2 (CRA-W); Syme 2023b Additional file 1 Table S1",
  bio="",
  notes="Field-aged (Agbevo 2024 Table S2, g/kg alpha-cypermethrin, IG2 vs Interceptor): 12 m 1.6 vs 1.9 (ratio 0.84); 24 m 1.2 vs 1.6 (0.75); 36 m 1.0 vs 0.9 (1.11). Fagbohoun 2026 hut nets: no chemistry.")
t("dual_w21", papers="Syme 2025 Parasit Vectors 18:148 (A48/D46 new; G27/G28 3-year field-aged); Fagbohoun 2026 24-month round (A30/D28; G8)",
  wash_tested="Syme 2025: new unwashed, washed 20 times, field-aged 3 years; Fagbohoun 2026: new unwashed and IG2 used 24 months",
  data_state="age-0 arms new unwashed (Syme 2025 Table 3 'New unwashed'); washed-20 arms not in data_v5; G arms household use",
  fabric="Interceptor and IG2 100 denier polyester (Syme 2025 Methods)",
  m_dual="2.6 g/kg new unwashed; 2.1 washed 20x; 1.0 field-aged 3 y", m_comp="6.3 g/kg new unwashed; 2.8 washed 20x; 0.9 field-aged 3 y",
  m_ratio="0.41 (new); 1.11 (3 y field-aged)", basis="g/kg (same fabric)",
  m_src="Syme 2025 Additional file 1 Table S3 (values identical to Agbevo 2024 Table S2 for new and 36-month nets)",
  bio="", notes="")
t("dual_w22", papers="Kibondo 2022 Parasit Vectors 15:124 (Lupiro, Ifakara huts; main trial and design experiments)",
  wash_tested="IG2 and Interceptor each unwashed and 20 washes (1-day interval)",
  data_state="unwashed arms only (D29-D31, A31-A33; Additional file 3)",
  fabric="both 100 denier polyester (Methods)", m_dual="not reported", m_comp="not reported", m_ratio="", basis="", m_src="",
  bio="Kisumu, unwashed: cone 72 h IG2 42.2% vs Interceptor 88.3%; pieces passing cone 2/60 vs 50/60; tunnel 72 h 94.0% vs 99.1%; I-ACT 98.7% vs 99.1%; tunnel blood-feeding inhibition 89.7% vs 94.5% (Results; Table 4)",
  notes="")
t("dual_w23", papers="Kibondo 2022 (An. funestus arm of design experiment 2)", wash_tested="as dual_w22",
  data_state="unwashed arms only (A34, D32)", fabric="both 100 denier polyester", m_dual="not reported", m_comp="not reported",
  m_ratio="", basis="", m_src="", bio="see dual_w22", notes="")
t("dual_w24", papers="Lissenden 2025 Malar J 24:34 (CSRS Tiassale)", wash_tested="'Nets were unwashed' (Methods, Experimental hut trials)",
  data_state="unwashed, new", fabric="not stated; Table 2: Interceptor 200 mg/m2, IG2 100 mg/m2 alpha-cypermethrin",
  m_dual="not reported", m_comp="not reported", m_ratio="", basis="", m_src="", bio="",
  notes="The review page took washing as 'not mentioned'; the Methods do say unwashed.")
t("dual_w25", papers="Lissenden 2025 Malar J 24:34 (NIMR Misungwi)", wash_tested="'Nets were unwashed' (Methods)",
  data_state="unwashed, new", fabric="as dual_w24", m_dual="not reported", m_comp="not reported", m_ratio="", basis="", m_src="", bio="", notes="")
for k, sp in (("dual_w26", "An. gambiae s.l."), ("dual_w27", "An. funestus s.l.")):
    t(k, papers="Martin 2024a PLOS Glob Public Health 4:e0002586 (Welamasonga, " + sp + ")",
      wash_tested="new unwashed nets (t0) and nets collected from Misungwi cRCT households at 12, 24, 36 months (Table 1)",
      data_state="age-0 arms = t0 nets of arm 4 (Interceptor) and arm 2 (IG2), 'new unwashed with 6 holes'; G arms household use",
      fabric="IG2 polyester; Interceptor polyester filament (Methods)",
      m_dual="2.5 g/kg (SD 0.3) new nets of the Misungwi cRCT", m_comp="4.7 g/kg (SD 0.4) new nets of the Misungwi cRCT",
      m_ratio="0.53 (new cRCT nets, not the hut nets themselves)", basis="g/kg",
      m_src="Mosha 2022 Lancet appendix Table S5 (HPLC; 30 nets per type); durability/data/mosha2022_*content.csv",
      bio="Same cohort, new nets (Martin 2024b Curr Res Parasitol Vector Borne Dis, Supp Table S3): Kisumu cone 3 min, 24 h mortality Interceptor 96% (KD 99%, 30/30 nets pass); IG2 38% (KD 91%, 11/30 pass)",
      notes="Field-aged (Mosha 2022/2024 appendices, g/kg, IG2 vs Interceptor): 12 m 1.3 vs 2.3 (0.57); 24 m 0.7 vs 1.6 (0.44); 36 m 0.7 vs 0.8 (0.88).")
for k in ("dual_w28", "dual_w29"):
    t(k, papers="Oruni 2026 Sci Rep 16:4292 (Mayuge, Sep-Nov 2023)",
      wash_tested="new nets; washing not assessed (Discussion, limitations)", data_state="unwashed, new",
      fabric="Interceptor 'impregnated in polyester'; IG2 'impregnated in polyester and polyethylene' (Table 1)",
      m_dual="not reported", m_comp="not reported", m_ratio="", basis="", m_src="", bio="",
      notes="Comparator counts are 24 h only.")
for k, s in (("dual_w30", "Tengrela"), ("dual_w31", "Tiefora")):
    t(k, papers="Sanou 2026 Research Square preprint (" + s + ", 2019-2021 pooled)",
      wash_tested="IG1 (Interceptor) unwashed; IG2 unwashed and 20 washes (1-day interval); both aged 2 years (2021); Royal Guard",
      data_state="IG1_unw and IG2_unw rows (Supp Table 1); G arms = IG1_aged and IG2_aged",
      fabric="both 100 denier polyester, NMCP nets (Supp Table 4)",
      m_dual="not reported", m_comp="not reported", m_ratio="", basis="", m_src="", bio="", notes="")
t("dual_w32", papers="Tchouakui 2023 Infect Dis Poverty 12:81 (Elende, An. funestus)",
  wash_tested="Royal Sentry, Royal Guard, PermaNet 3.0, IG2 each unwashed and 20 washes",
  data_state="unwashed (D47 Royal Sentry 0W 253; A49 IG2 0W 221; Additional file 2 Table S1)",
  fabric="Royal Sentry polyethylene (incorporated); IG2 polyester (coated) (Table 1)",
  m_dual="not reported", m_comp="not reported", m_ratio="", basis="", m_src="", bio="",
  notes="Same pyrethroid but different fabric and technology: IG2 100 mg/m2 coated polyester vs Royal Sentry 261 mg/m2 incorporated polyethylene.")
t("dual_w33", papers="Zahouli 2023 Malar J 22:36 (Tiassale, Mar-Aug 2020)",
  wash_tested="PermaNet Dual batch A unwashed; batch B unwashed and 20 washes; PermaNet 3.0 and PermaNet 2.0 unwashed and 20 washes",
  data_state="unwashed (A50 Dual A 421; A51 Dual B 381; D48 PermaNet 2.0 381; Table 1)",
  fabric="all polyester; PermaNet Dual and PermaNet 2.0 mass 40 +/-10% g/m2 target (Table 2)",
  m_dual="PermaNet Dual A 1.84 g/kg x 39.80 g/m2 = 73 mg/m2; B 2.41 g/kg x 41.12 g/m2 = 99 mg/m2 (unwashed, before trial)",
  m_comp="PermaNet 2.0 1.34 g/kg x 43.40 g/m2 = 58 mg/m2 (unwashed, before trial)",
  m_ratio="A 1.26, B 1.70 (mg/m2); A 1.37, B 1.80 (g/kg)", basis="mg/m2 computed from printed g/kg and g/m2",
  m_src="Zahouli 2023 Table 2 (Vestergaard ISO 17025 laboratory, HPLC)",
  bio="Kisumu cone: KD 90-100% for all nets; corrected mortality, unwashed PermaNet Dual A 70% (unused) and 34% (used), B 76% (unused) and 86% (used); PermaNet 2.0 >80% (Results 'Cone bioassay', Fig 2)",
  notes="Two PermaNet Dual batches share one comparator.")
for k in ("dual_w2", "dual_w4", "dual_w5", "dual_w6", "dual_w7", "dual_w8", "dual_w9", "dual_w11", "dual_w12",
          "dual_w13", "dual_w14", "dual_w15", "dual_w16", "dual_w17", "dual_w18"):
    t(k, papers="unpublished (Churcher 2024 Fig 1A row)", wash_tested="unwashed per Churcher 2024 Methods",
      data_state="unwashed per Churcher 2024", fabric="unknown", m_dual="unknown", m_comp="unknown", m_ratio="", basis="",
      m_src="", bio="", notes=UNPUB)

# pyrethroid-only trials (no dual-AI arm)
NASH = "Nash 2021 Database A1 N_washes = 0 ('all nets unwashed in this analysis')"
t("Nash trial 3", papers="Asale 2014 Parasit Vectors 7:131", wash_tested="PermaNet 2.0 bought on local market; no washing described", data_state="unwashed; " + NASH, fabric="polyester multifilament, 55 mg/m2 (Methods)")
t("Nash trial 4", papers="Corbel 2010 Malar J 9:113 (Malanville)", wash_tested="PermaNet 2.0 unwashed and 20 washes", data_state="unwashed; " + NASH, fabric="75 denier, target 1.8 g/kg",
  m_comp="2.09 g/kg before, 1.74 after testing (unwashed)", m_src="Corbel 2010 Table 3")
t("Nash trial 5", papers="Corbel 2010 Malar J 9:113 (Vallee du Kou)", wash_tested="PermaNet 2.0 unwashed and 20 washes", data_state="unwashed; " + NASH, fabric="100 denier, target 1.4 g/kg",
  m_comp="1.31 g/kg before, 1.32 after testing (unwashed)", m_src="Corbel 2010 Table 3")
t("Nash trial 6", papers="Corbel 2010 Malar J 9:113 (Pitoa)", wash_tested="PermaNet 2.0 unwashed and 20 washes", data_state="unwashed; " + NASH, fabric="75 denier, target 1.8 g/kg",
  m_comp="2.53 g/kg before (above the 2.25 upper limit), 2.51 after testing (unwashed)", m_src="Corbel 2010 Table 3")
t("Nash trial 7", papers="Ketoh 2018 PLoS One 13:e0192492", wash_tested="Yorkool, PermaNet 3.0, Olyset Plus each 0 and 20 washes", data_state="unwashed (Table 5 'Yorkool 0x' 389)", fabric="target 1.8 g/kg (75 denier implied)",
  m_comp="1.79 g/kg (0 wash)", m_src="Ketoh 2018 Table 6")
t("Nash trial 8", papers="Koudou 2011 Malar J 10:172", wash_tested="PermaNet 2.0 unwashed and 20 washes", data_state="unwashed; " + NASH, fabric="55 mg/m2 (Methods)")
t("Nash trial 9", papers="Kweka 2017 Infect Dis Poverty 6:11", wash_tested="PermaNet 2.0 unwashed and 20 washes", data_state="unwashed; " + NASH, fabric="polyester (Methods)")
t("Nash trial 10", papers="Malima 2013 Parasit Vectors 6:296", wash_tested="Interceptor 0, 20 and 30 washes", data_state="unwashed (Table 1 'Interceptor 0 W')", fabric="75 denier polyester, 6.7 g/kg = 200 mg/m2",
  m_comp="209 mg/m2 unwashed in the Phase I laboratory study (hut-net contents in Fig 3, not extracted)", m_src="Malima 2013 Results 'Chemical analysis'")
t("Nash trial 11", papers="Malima 2008 Malar J 7:38", wash_tested="new Olyset nets and Olyset nets used 7 years in villages", data_state="new Olyset (Tables 2-3 'New Olyset' 177 and 222)", fabric="polyethylene, permethrin incorporated")
t("Nash trial 12", papers="Mosha 2008 Ann Trop Med Parasitol 102:367 (paywalled, not read)", wash_tested="not checked (no open copy)", data_state="unwashed per " + NASH, fabric="")
t("Nash trial 14", papers="Ngufor 2014a Malar J 13:396", wash_tested="no washing described; LLIN (PermaNet 2.0) with/without wall lining", data_state="unwashed, new; " + NASH, fabric="100 denier polyester, coated (Methods)")
t("Nash trial 16", papers="Ngufor 2016 Sci Transl Med 8:356ra121 (not open access, not read)", wash_tested="not checked", data_state="unwashed per " + NASH, fabric="")
t("Nash trial 17", papers="Ngufor 2014b PLoS One 9:e83897", wash_tested="no washing described", data_state="unwashed, new; " + NASH, fabric="polyester, 55 mg/m2 (Methods)")
t("Nash trial 18", papers="Ngufor 2014b PLoS One 9:e83897", wash_tested="no washing described", data_state="unwashed, new; " + NASH, fabric="polyester, 55 mg/m2 (Methods)")
t("Nash trial 21", papers="Pennetier 2013 PLoS One 8:e75134", wash_tested="Olyset Net and Olyset Plus unwashed and 20 washes", data_state="unwashed (Table 4 'Olyset Net, unwashed' 96)", fabric="polyethylene, incorporated",
  m_comp="19.68 g/kg permethrin before, 19.69 after testing (unwashed)", m_src="Pennetier 2013 chemical-content table (permethrin, g/kg)")
t("Nash trial 22", papers="Toe 2018 Med Vet Entomol (doi 10.1111/mve.12316) (VK5)", wash_tested="unwashed only ('not washed prior to testing')", data_state="unwashed, new", fabric="Table 1 loadings: Olyset 860, PermaNet 2.0 55, DawaPlus 2.0 80 mg/m2")
t("Nash trial 23", papers="Toe 2018 Med Vet Entomol (doi 10.1111/mve.12316) (Tengrela)", wash_tested="unwashed only", data_state="unwashed, new", fabric="as Nash trial 22")
t("Nash trial 24", papers="Tungu 2010 Malar J 9:21", wash_tested="PermaNet 2.0 unwashed and 20 washes", data_state="unwashed (Table 1: 574 caught, 548 dead = 95%, the abstract's unwashed value)", fabric="75 denier, 1.8 g/kg ('approx. 62 mg/m2')",
  m_comp="Fig 7 only (not extracted)", m_src="Tungu 2010 Fig 7")
t("Nash trial 27", papers="Guillet 2001 Med Vet Entomol 15:105 (paywalled; abstract only)", wash_tested="not stated in abstract", data_state="unwashed per " + NASH, fabric="polyester, deltamethrin 50 mg/m2 wash-resistant formulation (abstract)")
t("Nash trial 37", papers="unpublished (Ngufor et al.; Nash/Churcher data only)", wash_tested="unknown", data_state="unwashed per Mosq-Net-Efficacy mortality_data_from_Nash2021.csv (N_washes 0)", fabric="")
t("oumbouke2019b_Mbe_2014", papers="Oumbouke 2019b Parasit Vectors 12:544", wash_tested="MAGNet and Veeralin unwashed and 20 washes", data_state="unwashed (Table 1 'MAGNet 0w' 506)", fabric="5.8 g/kg (Methods)",
  m_comp="6.39 and 5.95 g/kg initial (2 nets)", m_src="Oumbouke 2019b Results (Tables 2-3)")
t("bayili2019_VK_2016", papers="Bayili 2019 PLoS One 14:e0226191", wash_tested="DawaPlus 2.0/3.0/4.0 unwashed and 20 washes", data_state="unwashed (S1 File 'DawaPlus 2.0 0W')", fabric="100 denier polyester, 2.0 g/kg (Methods)", m_comp="not extracted")
t("hughes2020_Tengrela_2016wild", papers="Hughes 2020 Parasit Vectors 13:17", wash_tested="unwashed PermaNet 2.0 (Methods)", data_state="unwashed", fabric="deltamethrin 1.4-1.8 g/kg")
t("hughes2020_Tengrela_2017wild", papers="Hughes 2020 Parasit Vectors 13:17", wash_tested="unwashed PermaNet 2.0", data_state="unwashed", fabric="deltamethrin 1.4-1.8 g/kg")
t("kweka2019_MAGNet", papers="Kweka 2019 Malar J 18:335", wash_tested="MAGNet and DuraNet unwashed and 20 washes; Interceptor unwashed", data_state="unwashed (Table 1: MAGNet 202, DuraNet 288, Interceptor 171, all 'Unwashed')", fabric="MAGNet incorporated polyethylene")
t("syme2021_cove_2018", papers="Syme 2021 PLoS One 16:e0245804", wash_tested="no washing described (DuraNet with IRS)", data_state="unwashed, new", fabric="DuraNet 261 mg/m2 (Methods)")
t("ngufor2022_cove_2017", papers="Ngufor 2022 Malar J 21:20", wash_tested="Olyset Net, PermaNet 3.0, Olyset Plus unwashed and 20 washes", data_state="unwashed (Table 3; washed arms not used)", fabric="Olyset polyethylene", m_comp="not extracted")
t("nounagnon2025_cove_2022", papers="Nounagnon 2025 Parasit Vectors 18:397", wash_tested="Royal Sentry 2.0, Olyset Plus, Vector Guard unwashed and 20 washes", data_state="unwashed (Table 3/4 'Royal Sentry 2.0 Unwashed' 936)", fabric="HDPE", m_comp="not extracted")
for k, s in (("agbevo2025_Cove", "Cove"), ("agbevo2025_Mibellon", "Mibellon"), ("agbevo2025_Mbe", "M'be")):
    t(k, papers="Agbevo 2026 Malar J 25:358 (" + s + ")", wash_tested="DuraNet, Olyset Plus, DuraNet Plus unwashed and 20 washes", data_state="unwashed (Table 1/2 'DuraNet Net Unwashed')", fabric="150 denier HDPE, 5.8 g/kg (Methods)",
      m_comp="5.83 g/kg unwashed (Benin row)" if s == "Cove" else "not extracted", m_src="Agbevo 2025 chemical-content table" if s == "Cove" else "")
t("pbo_adeogun2012_NewBussa", papers="Adeogun 2012 (not read; Nash 2021 Database A2 trial 61)", wash_tested="not checked", data_state="unwashed per Nash Database A2 is_washed 0", fabric="")
t("pbo_allossogbe2017_cove", papers="Allossogbe 2017 (no open copy read)", wash_tested="not checked", data_state="not verified", fabric="")
t("pbo_alou2026_Mbe", papers="Alou 2026 preprint", wash_tested="unwashed and 20 washes", data_state="unwashed (product string; Supp Table S4a)", fabric="")
t("pbo_mahande2018_magugu_2015", papers="Mahande 2018 Trop Med Health 46:36", wash_tested="DuraNet and PermaNet 3.0 unwashed and 20 washes", data_state="unwashed (product string; Table 1)", fabric="")
t("pbo_menze2020_mibellon_2016", papers="Menze 2020 Genes 11:143", wash_tested="no washing described", data_state="unwashed, new", fabric="Olyset 860 mg/m2; PermaNet 2.0 1.8 g/kg (Table 1)")
t("pbo_nguessan2010_Akron_2008", papers="N'Guessan 2010 Trans R Soc Trop Med Hyg (not read; n from Gleave 2021)", wash_tested="not checked", data_state="not verified", fabric="")
t("pbo_whopes2012olysetplus_Muheza_2012", papers="WHOPES 2012 report (not read here)", wash_tested="not checked", data_state="unwashed (product string)", fabric="")
t("pbo_yewhalaw2022_asendabo_2020", papers="Yewhalaw 2022 Malar J 21:238", wash_tested="no washing described", data_state="unwashed, new", fabric="")

# measured-content wording where no value was taken
T["Nash trial 3"]["m_comp"] = "within manufacturer specification by HPLC (41.25-68.75 mg/m2); value not printed (Asale 2014 Results)"
T["Nash trial 8"]["m_comp"] = "not done ('Chemical analysis ... was not conducted', Koudou 2011 Discussion)"
for k in ("Nash trial 12", "Nash trial 16", "Nash trial 27", "pbo_adeogun2012_NewBussa", "pbo_allossogbe2017_cove",
          "pbo_nguessan2010_Akron_2008", "pbo_whopes2012olysetplus_Muheza_2012"):
    T[k]["m_default"] = "not checked (paper not read)"
T["Nash trial 37"]["m_default"] = "unknown (unpublished)"
for k in ("bayili2019_VK_2016", "ngufor2022_cove_2017", "nounagnon2025_cove_2022", "agbevo2025_Mibellon",
          "agbevo2025_Mbe", "pbo_alou2026_Mbe"):
    T[k]["m_comp"] = "reported in paper, not extracted here"

tcols = ["trial", "site", "year", "source_papers", "dual_arms", "pyrethroid_arms", "same_pyrethroid",
         "dual_ai_net_pyrethroid_nominal_mg_per_m2", "pyrethroid_only_net_nominal_mg_per_m2",
         "nominal_loading_ratio_dual_ai_to_pyrethroid_only", "wash_states_tested_in_paper", "data_v5_arm_state",
         "fabric_denier_loading_as_stated", "dual_ai_net_measured_pyrethroid", "pyrethroid_only_net_measured_pyrethroid",
         "measured_ratio_dual_ai_to_pyrethroid_only", "measured_ratio_basis", "measured_content_source",
         "susceptible_strain_bioassay_new_nets", "notes"]
tarms = collections.defaultdict(list)
for a in arms:
    tarms[a["trial"]].append(a)
rows = []
for k in sorted(tarms, key=lambda x: (not any(a["type"] == "dual" for a in tarms[x]), x)):
    A = tarms[k]
    d = T[k]
    dual = [a for a in A if a["type"] == "dual"]
    pyr = [a for a in A if a["type"] == "pyrethroid"]
    fmt = lambda L: "; ".join(f"{a['arm_id']} {a['prod']}{' (assumed)' if 'assumed' in a['product'] else ''} age {a['age_years']} y" for a in L)
    row = dict(trial=k, site=trials[k]["site"], year=trials[k]["year"], source_papers=d.get("papers", ""),
               dual_arms=fmt(dual), pyrethroid_arms=fmt(pyr),
               wash_states_tested_in_paper=d.get("wash_tested", ""), data_v5_arm_state=d.get("data_state", ""),
               fabric_denier_loading_as_stated=d.get("fabric", ""), dual_ai_net_measured_pyrethroid=d.get("m_dual", ""),
               pyrethroid_only_net_measured_pyrethroid=d.get("m_comp", ""), measured_ratio_dual_ai_to_pyrethroid_only=d.get("m_ratio", ""),
               measured_ratio_basis=d.get("basis", ""), measured_content_source=d.get("m_src", ""),
               susceptible_strain_bioassay_new_nets=d.get("bio", ""), notes=d.get("notes", ""))
    if dual:
        dprods = sorted({a["prod"] for a in dual}); pprods = sorted({a["prod"] for a in pyr})
        pyr_of = {a["prod"]: a["pyrethroid"] for a in A}
        row["same_pyrethroid"] = "; ".join(
            f"{dp} vs {pp}: {'yes' if pyr_of[dp] == pyr_of[pp] else 'no'} ({pyr_of[dp]} vs {pyr_of[pp]})"
            for dp in dprods for pp in pprods)
        row["dual_ai_net_pyrethroid_nominal_mg_per_m2"] = "; ".join(f"{dp} {NOM[dp]}" for dp in dprods)
        row["pyrethroid_only_net_nominal_mg_per_m2"] = "; ".join(f"{pp} {NOM[pp]}" for pp in pprods)
        rr = []
        for dp in dprods:
            for pp in pprods:
                samep = pyr_of[dp] == pyr_of[pp]
                rr.append(f"{dp}/{pp} {NOM[dp] / NOM[pp]:.2f}" + ("" if samep else " (different pyrethroid, not comparable)"))
        row["nominal_loading_ratio_dual_ai_to_pyrethroid_only"] = "; ".join(rr)
    else:
        row["same_pyrethroid"] = "NA (no dual-AI arm)"
        row["pyrethroid_only_net_nominal_mg_per_m2"] = "; ".join(f"{pp} {NOM[pp]}" for pp in sorted({a["prod"] for a in pyr}))
        if not row["pyrethroid_only_net_measured_pyrethroid"]:
            row["pyrethroid_only_net_measured_pyrethroid"] = d.get("m_default", "not reported in paper")
    rows.append(row)
with open(OUT + "trials.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=tcols)
    w.writeheader()
    w.writerows(rows)
print(len(rows), "trials written")
