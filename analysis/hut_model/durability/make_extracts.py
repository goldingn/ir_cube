# Writes the durability extracts (dual-AI topic) to data/<key>_dualai_<type>.csv (see scope filter at the end).
# Every number is typed from the source named in source_location; derived values are flagged exact=FALSE.
import csv, os

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
os.makedirs(OUT, exist_ok=True)

COLS = {
    "bioefficacy": "key,country,study_design,net_product,net_class,component,criterion,test_strain,months,n_nets,n_meet,pct_meet,mean_mortality_pct,source_location,exact,notes",
    "content": "key,country,net_product,net_class,component,months,n_nets,statistic,value,unit,pct_of_baseline,source_location,exact,notes",
    "hut": "key,country,site,net_product,net_class,months,species,n_total,n_dead,holding_h,source_location,exact,notes",
    "estimates": "key,net_product,component,quantity,value,lower,upper,unit,definition,source_location,notes",
    "physical": "key,country,net_product,net_class,months,measure,value,lower,upper,n,source_location,exact,notes",
}
ROWS = {}


def add(key, kind, **kw):
    cols = COLS[kind].split(",")
    bad = set(kw) - set(cols)
    assert not bad, (key, kind, bad)
    row = {c: kw.get(c, "") for c in cols}
    row["key"] = key
    ROWS.setdefault((key, kind), []).append(row)


def r1(x):
    return "" if x == "" else f"{x:.1f}"


PY, CFP, PPF, PBO = "pyrethroid-only", "pyrethroid-chlorfenapyr", "pyrethroid-pyriproxyfen", "pyrethroid-PBO"

# ---------------------------------------------------------------------------------------------
# martin2024bioefficacy: Tanzania (Misungwi) durability cohort nested in the cRCT; lab bioassays
# Martin JL et al. 2024 Curr Res Parasitol Vector Borne Dis 6:100216 (PMC11470491); supplement mmc1.pdf
# ---------------------------------------------------------------------------------------------
K = "martin2024b"  # same key as dual_ai/va and pbo extracts for this paper (PMC11470491)
SD = "prospective durability cohort nested in cRCT (Misungwi; nets distributed Jan 2019); 30 nets/type withdrawn at 0, 12, 24 months and 50 at 36 months (6, 18, 30 months only if needed)"
cone_crit = "WHO cone (3 min), pooled per net: KD60 >= 95% or 24 h mortality >= 80%"
comb_crit = "WHO cone then tunnel for cone failures (combined): cone KD60 >= 95% or 24 h mortality >= 80%; else tunnel 24 h mortality >= 80% or BFI >= 90%"
tun_crit = "WHO tunnel (overnight) on nets failing cone only: 24 h mortality >= 80% or BFI >= 90%"
S3 = "Supplementary Table S3 (mmc1.pdf)"
# net, class, months, n cone, n pass cone, % pass cone, % dead cone 24h, tunnel n, tunnel pass, tunnel % dead, tunnel % pass printed
s3 = [
    ("Interceptor", PY, [(0, 30, 30, 100, 96, 15, None, 68, "NA"), (12, 30, 3, 10, 52, 27, 27, 74, "100"), (24, 30, 0, 0, 25, 30, 30, 60, "100"), (36, 50, 0, 0, 12, 50, 50, 66, "100")]),
    ("Interceptor G2", CFP, [(0, 30, 11, 37, 38, 19, 19, 69, "100"), (12, 30, 0, 0, 30, 30, 30, 78, "100"), (24, 30, 0, 0, 21, 30, 30, 58, "100"), (36, 50, 0, 0, 6, 50, 50, 64, "100")]),
    ("Royal Guard", PPF, [(0, 30, 30, 100, 100, None, None, None, "NA"), (12, 30, 13, 10, 73, 27, 27, 75, "100"), (24, 30, 0, 0, 26, 30, 30, 57, "100"), (36, 50, 1, 3, 31, 49, 49, 67, "100")]),
    ("Olyset Plus", PBO, [(0, 30, 30, 100, 99, None, None, None, "NA"), (12, 30, 3, 10, 55, 27, 27, 76, "95"), (24, 30, 0, 0, 28, 30, 30, 64, "100"), (36, 50, 0, 0, 13, 50, 50, 69, "100")]),
]
for net, cls, rows in s3:
    for m, n, pc, ppc, dead, tn, tp, tdead, tpp in rows:
        note = "Pyrethroid component per paper's test plan (Table 1): susceptible Kisumu tests alpha-cypermethrin/permethrin; KD and 24 h mortality only."
        if net == "Royal Guard" and m == 12:
            note += " Printed 'N passed cone' = 13 but '% passage' = 10 (3/30) and 27 nets went to tunnel, so 3 is consistent; n_meet as printed (SOURCE CONFLICT)."
        if net == "Royal Guard" and m == 36:
            note += " 1/50 = 2%, printed 3%."
        if net == "Interceptor G2":
            note += " IG2 alpha-cypermethrin dose is half that of Interceptor (100 vs 200 mg/m2)."
        add(K, "bioefficacy", country="Tanzania", study_design=SD, net_product=net, net_class=cls, component="pyrethroid",
            criterion=cone_crit, test_strain="An. gambiae s.s. Kisumu (susceptible)", months=m, n_nets=n, n_meet=pc, pct_meet=ppc,
            mean_mortality_pct=dead, source_location=S3 + " cone rows 'N passed cone', '% passage', '% dead'", exact="TRUE", notes=note)
        # combined pass
        if tp is None:
            ex, cn = "TRUE", "Tunnel passage printed NA; combined pass = printed cone pass."
            if net == "Interceptor" and m == 0:
                cn = "All 30 passed cone but S3 also lists 15 nets tunnel-tested at 0 months (passage NA); combined = cone pass."
            nm = pc
        else:
            cone_ok = n - tn  # nets not sent to tunnel
            nm, ex = cone_ok + tp, "FALSE"
            cn = f"Derived: nets passing cone ({cone_ok} = n - nets tunnel-tested) + nets passing tunnel ({tp})."
        if net == "Olyset Plus" and m == 12:
            cn += " Tunnel row prints 27/27 passed but '% passage' 95 (SOURCE CONFLICT)."
        if m == 36:
            cn += " Text (Results) instead reports tunnel pass at 36 months of 88% Interceptor, 96% IG2, 100% Olyset Plus, 95% Royal Guard (SOURCE CONFLICT with S3, which prints 100% for all)."
        cn += " Text: most nets met criteria through tunnel BFI (75%, 361/480) rather than mortality (10%, 46/480)."
        add(K, "bioefficacy", country="Tanzania", study_design=SD, net_product=net, net_class=cls, component="pyrethroid",
            criterion=comb_crit, test_strain="An. gambiae s.s. Kisumu (susceptible)", months=m, n_nets=n, n_meet=nm,
            pct_meet=r1(100 * nm / n), mean_mortality_pct="", source_location=S3, exact=ex, notes=cn)
        if tn:
            add(K, "bioefficacy", country="Tanzania", study_design=SD, net_product=net, net_class=cls, component="pyrethroid",
                criterion=tun_crit, test_strain="An. gambiae s.s. Kisumu (susceptible)", months=m, n_nets=tn, n_meet="" if tp is None else tp,
                pct_meet=tpp if tpp != "NA" else "", mean_mortality_pct=tdead, source_location=S3 + " tunnel rows",
                exact="TRUE", notes="Tunnel 24 h mortality (all nets in tunnel had failed cone). BFI 96.9-100% where printed.")

# resistant Muleba-Kis, Table S5 (mean mortality only; no pass criterion applied)
S5 = "Supplementary Table S5 (mmc1.pdf)"
strainR = "An. gambiae s.s. Muleba-Kis (pyrethroid-resistant, kdr-East + P450; colony selected with alpha-cypermethrin)"
for m, ig2, icp in [(0, 52, 26), (12, 34, 17), (24, 21, 14), (30, 20, 38), (36, 20, 17)]:
    add(K, "bioefficacy", country="Tanzania", study_design=SD, net_product="Interceptor G2", net_class=CFP, component="chlorfenapyr",
        criterion="WHO tunnel (overnight), 72 h mortality; no pass criterion applied", test_strain=strainR, months=m,
        mean_mortality_pct=ig2, source_location=S5 + " 'Interceptor G2 vs Interceptor, 72-h mortality', tunnel", exact="TRUE",
        notes="Paper's test plan assigns this test to chlorfenapyr (Table 1). n nets per time point not printed (design: one piece per net; 30 nets, 50 at 36 months). Text: 52% (95% CI 45-58) new to 20% (17-24) at 36 months; resistant-strain BFI 75% new to 29% at 36 months (Fig 6 otherwise figure-only). 30-month test done last with less resistant colony (Interceptor 38%).")
    add(K, "bioefficacy", country="Tanzania", study_design=SD, net_product="Interceptor", net_class=PY, component="pyrethroid",
        criterion="WHO tunnel (overnight), 72 h mortality; no pass criterion applied", test_strain=strainR, months=m,
        mean_mortality_pct=icp, source_location=S5 + " 'Interceptor G2 vs Interceptor, 72-h mortality', tunnel (comparator value)", exact="TRUE",
        notes="Field-aged Interceptor of the same age tested in parallel with IG2.")
for m, c_op, c_ic, t_op, t_ic in [(0, 67, 7, 84, 26), (12, 7, 2, 46, 40), (24, 5, 1, 44, 21), (30, 2, 0, 44, 53), (36, 6, 2, 33, 17)]:
    for crit, a, b in [("WHO cone (3 min), 24 h mortality; no pass criterion applied", c_op, c_ic), ("WHO tunnel (overnight), 24 h mortality; no pass criterion applied", t_op, t_ic)]:
        add(K, "bioefficacy", country="Tanzania", study_design=SD, net_product="Olyset Plus", net_class=PBO, component="PBO", criterion=crit,
            test_strain=strainR, months=m, mean_mortality_pct=a, source_location=S5 + " 'Olyset Plus vs Interceptor'", exact="TRUE",
            notes="Muleba-Kis selected at larval stage only (0.08 ug/ml alpha-cypermethrin) for Olyset Plus and Royal Guard tests.")
        add(K, "bioefficacy", country="Tanzania", study_design=SD, net_product="Interceptor", net_class=PY, component="pyrethroid", criterion=crit,
            test_strain=strainR, months=m, mean_mortality_pct=b, source_location=S5 + " 'Olyset Plus vs Interceptor' (comparator value)", exact="TRUE",
            notes="Comparator run in parallel with Olyset Plus.")
rg_cone = [(0, 83, 15), (6, 58, 6), (12, 41, 7), (24, 28, 3), (30, 53, 3), (36, 17, 4)]
rg_tun = {12: (63, 38), 24: (58, 32), 30: (78, 29)}
for m, a, b in rg_cone:
    ster = {0: "Sterility (cone, blood-fed, dissection at 72 h; eggs stage I-IV = infertile) 88% when new", 6: "Sterility 46% at 6 months"}.get(m, "Text: sterility subsequently 5% to 2%")
    add(K, "bioefficacy", country="Tanzania", study_design=SD, net_product="Royal Guard", net_class=PPF, component="whole net",
        criterion="WHO cone (3 min), 24 h mortality; no pass criterion applied", test_strain=strainR, months=m, mean_mortality_pct=a,
        source_location=S5 + " 'Royal Guard vs Interceptor', cone", exact="TRUE",
        notes=f"Mortality of resistant strain (pyrethroid and/or pyriproxyfen). {ster}; no pass shares for pyriproxyfen printed.")
    add(K, "bioefficacy", country="Tanzania", study_design=SD, net_product="Interceptor", net_class=PY, component="pyrethroid",
        criterion="WHO cone (3 min), 24 h mortality; no pass criterion applied", test_strain=strainR, months=m, mean_mortality_pct=b,
        source_location=S5 + " 'Royal Guard vs Interceptor', cone (comparator value)", exact="TRUE", notes="Comparator run in parallel with Royal Guard.")
for m, (a, b) in rg_tun.items():
    add(K, "bioefficacy", country="Tanzania", study_design=SD, net_product="Royal Guard", net_class=PPF, component="whole net",
        criterion="WHO tunnel (overnight), 24 h mortality; no pass criterion applied", test_strain=strainR, months=m, mean_mortality_pct=a,
        source_location=S5 + " 'Royal Guard vs Interceptor', tunnel", exact="TRUE", notes="Tunnel sterility <5% at 24 months (text); tunnel not done at 36 months.")
    add(K, "bioefficacy", country="Tanzania", study_design=SD, net_product="Interceptor", net_class=PY, component="pyrethroid",
        criterion="WHO tunnel (overnight), 24 h mortality; no pass criterion applied", test_strain=strainR, months=m, mean_mortality_pct=b,
        source_location=S5 + " 'Royal Guard vs Interceptor', tunnel (comparator value)", exact="TRUE", notes="")
# Table S4: Kisumu 72 h mortality IG2 vs Interceptor
for m, c_ig, c_ic, t_ig, t_ic in [(0, 59, 97, 92, 91), (12, 49, 75, 91, 89), (24, 43, 48, 73, 72), (36, 18, 22, 72, 73)]:
    for crit, a, b in [("WHO cone (3 min), 72 h mortality; no pass criterion applied", c_ig, c_ic), ("WHO tunnel (overnight; cone-failing nets), 72 h mortality; no pass criterion applied", t_ig, t_ic)]:
        add(K, "bioefficacy", country="Tanzania", study_design=SD, net_product="Interceptor G2", net_class=CFP, component="whole net", criterion=crit,
            test_strain="An. gambiae s.s. Kisumu (susceptible)", months=m, mean_mortality_pct=a, source_location="Supplementary Table S4 (mmc1.pdf) 'Interceptor G2 vs Interceptor, 72-h mortality'",
            exact="TRUE", notes="72 h mortality in a susceptible strain: both AIs can contribute.")
        add(K, "bioefficacy", country="Tanzania", study_design=SD, net_product="Interceptor", net_class=PY, component="pyrethroid", criterion=crit,
            test_strain="An. gambiae s.s. Kisumu (susceptible)", months=m, mean_mortality_pct=b, source_location="Supplementary Table S4 (mmc1.pdf) (comparator value)",
            exact="TRUE", notes="")

# ---------------------------------------------------------------------------------------------
# mosha2022 / mosha2024: Tanzania cRCT appendices, chemical content (same nets as the cohort; HPLC)
# ---------------------------------------------------------------------------------------------
cont = [  # net, class, component, AI label, t0 (mean, sd), t12, t24, t36
    ("Interceptor", PY, "pyrethroid", "alpha-cypermethrin", (4.7, 0.4), (2.3, 1.3), (1.6, 1.2), (0.8, 0.8)),
    ("Royal Guard", PPF, "pyrethroid", "alpha-cypermethrin", (5.3, 0.2), (4.3, 0.8), (3.0, 1.5), (3.3, 1.0)),
    ("Royal Guard", PPF, "pyriproxyfen", "pyriproxyfen", (5.4, 0.2), (2.3, 0.8), (1.5, 0.7), (1.5, 0.8)),
    ("Interceptor G2", CFP, "pyrethroid", "alpha-cypermethrin", (2.5, 0.3), (1.3, 0.5), (0.7, 0.4), (0.7, 0.4)),
    ("Interceptor G2", CFP, "chlorfenapyr", "chlorfenapyr", (5.0, 0.6), (1.4, 1.1), (0.9, 0.7), (0.4, 0.6)),
    ("Olyset Plus", PBO, "pyrethroid", "permethrin", (19.4, 0.4), (12.9, 3.2), (10.5, 3.3), (8.3, 2.8)),
    ("Olyset Plus", PBO, "PBO", "PBO", (9.6, 0.3), (4.0, 1.4), (2.9, 1.7), (0.7, 0.8)),
]
for net, cls, comp, ai, t0, t12, t24, t36 in cont:
    for m, (v, sd) in [(0, t0), (12, t12), (24, t24)]:
        add("mosha2022", "content", country="Tanzania", net_product=net, net_class=cls, component=comp, months=m, n_nets=30,
            statistic="mean", value=v, unit="g/kg", pct_of_baseline="" if m == 0 else r1(100 * v / t0[0]),
            source_location="Lancet 2022 appendix (mmc1.pdf) p 9, S5 'Concentration of active ingredient'", exact="TRUE" if m == 0 else "FALSE",
            notes=f"{ai}; SD {sd}. HPLC. n = 30 from main text ('Chemical analysis on 30 nets per group'), not printed per time point. pct_of_baseline derived = value / t0 mean. Main text: at 24 months partner-AI retention 28% pyriproxyfen, 18% chlorfenapyr, 30% PBO.")
    add("mosha2024", "content", country="Tanzania", net_product=net, net_class=cls, component=comp, months=36, n_nets="",
        statistic="mean", value=t36[0], unit="g/kg", pct_of_baseline=r1(100 * t36[0] / t0[0]),
        source_location="Lancet Infect Dis 2024 appendix (mmc1.pdf) p 9, S7 'Concentration of active ingredient'", exact="FALSE",
        notes=f"{ai}; SD {t36[1]}. Column headed '36 months (t24)' (header typo; table text says 36 months of community use). t0 column identical to Mosha 2022 S5. n not printed (protocol: 50 nets at 36 months). pct_of_baseline derived vs t0 mean {t0[0]}.")
for net, cls, n12, g12, a12, t12, n24, g24, a24, t24 in [
        ("Interceptor", PY, 286, 68.2, 18.5, 13.3, 303, 44.9, 26.7, 28.4),
        ("Royal Guard", PPF, 243, 69.1, 14.0, 16.9, 282, 36.5, 24.8, 38.7),
        ("Interceptor G2", CFP, 342, 70.2, 18.1, 11.7, 284, 36.3, 29.9, 33.8),
        ("Olyset Plus", PBO, 245, 49.8, 21.6, 28.6, 188, 33.0, 23.9, 43.1)]:
    for m, n, g, a, t in [(12, n12, g12, a12, t12), (24, n24, g24, a24, t24)]:
        for meas, v in [("% good (hole area <= 79 cm2)", g), ("% acceptable (80-789 cm2)", a), ("% torn (>= 790 cm2)", t)]:
            add("mosha2022", "physical", country="Tanzania", net_product=net, net_class=cls, months=m, measure=meas, value=v, n=n,
                source_location="Lancet 2022 appendix (mmc1.pdf) p 8, S4", exact="TRUE", notes="Study nets inspected in household cross-sectional surveys; 95% CIs in source.")

# martin2024fabric: Tanzania cohort, physical
for net, cls, att, msurv, mfs in [
        ("Interceptor", PY, [6.3, 15.9, 40.6, 52.8, 62.9], ("2.4", "2.4", "2.7"), ("1.9", "1.9", "2.0")),
        ("Interceptor G2", CFP, [9.1, 21.1, 43.2, 57.9, 63.3], ("2.4", "2.4", "2.5"), ("1.9", "1.9", "1.9")),
        ("Olyset Plus", PBO, [17.9, 50.7, 81.9, 85.2, 90.5], ("1.9", "1.8", "1.9"), ("0.9", "0.9", "1.0")),
        ("Royal Guard", PPF, [10.1, 29.9, 60.1, 72.6, 81.9], ("1.9", "1.9", "2.4"), ("1.9", "1.9", "1.9"))]:
    for m, v in zip([6, 12, 24, 30, 36], att):
        add("martin2024fabric", "physical", country="Tanzania", net_product=net, net_class=cls, months=m, measure="% attrition (all causes)", value=v,
            source_location="Insects 2024 Table 2", exact="TRUE", notes="3072 cohort nets followed; 95% CI in source.")
    add("martin2024fabric", "estimates", net_product=net, component="whole net (physical)", quantity="median functional survival", value=mfs[0], lower=mfs[1], upper=mfs[2],
        unit="years", definition="median time nets remain present and serviceable (physical; not insecticidal)", source_location="Insects 2024 Table 3", notes="")
    add("martin2024fabric", "estimates", net_product=net, component="whole net (physical)", quantity="median survivorship", value=msurv[0], lower=msurv[1], upper=msurv[2],
        unit="years", definition="median time nets remain present in household regardless of condition", source_location="Insects 2024 Table 3", notes="")

# martin2024a (hut paper, PMC11451999): Royal Guard arms of the Tanzania field-aged hut series (other arms in va/pbo extracts)
for sp, rows, tab in [("An. gambiae s.l.", [(0, 79, 27, 29), (12, 161, 36, 54), (24, 126, 17, 30), (36, 77, 6, 12)], "S2 Table"),
                      ("An. funestus s.l.", [(0, 60, 6, 14), (12, 61, 10, 17), (24, 99, 14, 21), (36, 44, 2, 2)], "S3 Table (titled 'An. gambiae s.l.' in error; values are An. funestus s.l.)")]:
    for m, n, d24, d72 in rows:
        for h, d in [(24, d24), (72, d72)]:
            add("martin2024a", "hut", country="Tanzania", site="Welamasonga village, Magu district, Mwanza (East African huts)", net_product="Royal Guard",
                net_class=PPF, months=m, species=sp, n_total=n, n_dead=d, holding_h=h,
                source_location=f"S1 Data (pgph.0002586.s002.dta) summed by nettype x netage; equals {tab}", exact="TRUE",
                notes=("months 0 = new t0 nets pooled over all 12 seasonal trials (72 nights). " if m == 0 else "Field-aged nets from the Misungwi cohort; 120 nights over 4 seasonal trials. ")
                + "Dead cumulative at the stated holding time. S1 Table (combined species) dead counts do not equal S2+S3 (SOURCE CONFLICT inside S1 Table); dataset used. Interceptor, IG2 arms: dual_ai/va/extract/martin2024a_arms.csv; Olyset Plus: pbo/extract/martin2024a_arms.csv.")

# ---------------------------------------------------------------------------------------------
# ngufor2024: Benin (Zou) durability study embedded in cRCT
# ---------------------------------------------------------------------------------------------
K = "ngufor2024"
SD = "prospective durability study embedded in cRCT (Cove/Zagnanado/Ouinhi, Zou; nets distributed Mar 2020); cohort 2: 30 nets/type withdrawn at 0, 12, 24, 36 months for bioassay and chemistry"
for m, nmeet, cdead, tn, tpass in [(0, 30, 76.8, 14, None), (12, 30, 75.8, 6, None), (24, 19, 58.3, 15, None), (36, 27, 44.4, 16, None)]:
    add(K, "bioefficacy", country="Benin", study_design=SD, net_product="Interceptor", net_class=PY, component="pyrethroid",
        criterion="WHO cone then tunnel for cone failures (combined): cone pooled KD60 >= 95% or 24 h mortality >= 80%; else tunnel 24 h mortality >= 80% or BFI >= 90%",
        test_strain="An. gambiae s.s. Kisumu (susceptible)", months=m, n_nets=30, n_meet=nmeet, pct_meet=r1(100 * nmeet / 30), mean_mortality_pct=cdead,
        source_location="Parasit Vectors 2024 Table 5 ('Number of ITNs passing WHO criteria'; cone '% Dead')", exact="TRUE",
        notes="mean_mortality = pooled cone 24 h mortality. Fig 6 / text: pass 100, 100, 65 (19/30 = 63%), 90%. Interceptor not tested with the resistant strain.")
    add(K, "bioefficacy", country="Benin", study_design=SD, net_product="Interceptor", net_class=PY, component="pyrethroid",
        criterion="WHO cone (3 min), pooled per net: KD60 >= 95% or 24 h mortality >= 80%", test_strain="An. gambiae s.s. Kisumu (susceptible)",
        months=m, n_nets=30, n_meet=30 - tn, pct_meet=r1(100 * (30 - tn) / 30), mean_mortality_pct=cdead,
        source_location="Table 5 (n_meet derived = 30 - 'Number of ITN pieces tested' in tunnel; one piece per failing net)", exact="FALSE",
        notes=f"Tunnel-tested (cone-failing) nets: {tn}; of these {nmeet - (30 - tn)} passed in tunnel (derived).")
for m, d in [(0, 100), (12, 98.5), (24, 93.8), (36, 96.4)]:
    add(K, "bioefficacy", country="Benin", study_design=SD, net_product="Royal Guard", net_class=PPF, component="pyrethroid",
        criterion="WHO cone (3 min), pooled per net: KD60 >= 95% or 24 h mortality >= 80% (tunnel for failures; none needed)",
        test_strain="An. gambiae s.s. Kisumu (susceptible)", months=m, n_nets=30, n_meet=30, pct_meet="100.0", mean_mortality_pct=d,
        source_location="Table 6 (Kisumu rows)", exact="TRUE", notes="")
for m, nm, red in [(0, 30, 99.3), (12, 13, 35.3), (24, 11, 36.0), (36, 4, 24.3)]:
    add(K, "bioefficacy", country="Benin", study_design=SD, net_product="Royal Guard", net_class=PPF, component="pyriproxyfen",
        criterion="WHO cone (3 min), blood-fed females, ovary dissection 72 h: >= 50% reduction in fertility vs control (Christophers stage V = fertile)",
        test_strain="An. coluzzii Akron (pyrethroid-resistant; kdr L1014F, Ace-1R, P450s)", months=m, n_nets=30, n_meet=nm, pct_meet=r1(100 * nm / 30),
        source_location="Table 6 (Akron rows)", exact="TRUE", notes=f"Pooled % reduction in fertility {red} (not mortality; mean_mortality left blank).")
for m, nm, d, bfi in [(0, 30, 95.7, 73.7), (12, 19, 82.1, 61.2), (24, 6, 51.7, 31.0), (36, 8, 60.2, 41.5)]:
    add(K, "bioefficacy", country="Benin", study_design=SD, net_product="Interceptor G2", net_class=CFP, component="chlorfenapyr",
        criterion="WHO tunnel (overnight, 1 piece/net, ~100 mosquitoes): 72 h mortality >= 80% or BFI >= 90%",
        test_strain="An. coluzzii Akron (pyrethroid-resistant; <50% alpha-cypermethrin bottle mortality, >90% chlorfenapyr)", months=m, n_nets=30, n_meet=nm,
        pct_meet=r1(100 * nm / 30), mean_mortality_pct=d, source_location="Table 7", exact="TRUE",
        notes=f"BFI {bfi}%. IG2 alpha-cypermethrin component NOT tested (protocol Table 2: low pyrethroid dose; chlorfenapyr prioritised), so no IG2 pyrethroid pass share. "
        + ("36-month CI printed '(49.22-53.4)' does not match 60.2 = 1938/3218 (typo). " if m == 36 else "")
        + "Protocol (Ngufor 2023 Malar J 22:278 Table 2) stated BFI >= 80%; results paper used BFI >= 90%.")
ch8 = [("Interceptor", PY, "pyrethroid", "alpha-cypermethrin", [(6.3, "6.0-6.5", ""), (1.9, "1.6-2.3", 69.2), (1.6, "1.1-2.2", 74), (0.9, "0.6-1.2", 85.1)]),
       ("Royal Guard", PPF, "pyrethroid", "alpha-cypermethrin", [(5.8, "5.7-5.9", ""), (4.4, "4.1-4.7", 24.2), (3.6, "3.2-3.9", 38.5), (3.1, "2.7-3.5", 46.8)]),
       ("Royal Guard", PPF, "pyriproxyfen", "pyriproxyfen", [(6.3, "6.3-6.4", ""), (3.0, "2.6-3.4", 53), (1.8, "1.5-2.2", 70.9), (1.7, "1.3-2.1", 73.6)]),
       ("Interceptor G2", CFP, "pyrethroid", "alpha-cypermethrin", [(2.6, "2.5-2.7", ""), (1.6, "1.4-1.8", 37.7), (1.2, "1.0-1.4", 53.1), (1.0, "0.8-1.2", 62.7)]),
       ("Interceptor G2", CFP, "chlorfenapyr", "chlorfenapyr", [(5.0, "4.8-5.1", ""), (2.0, "1.5-2.5", 59.8), (1.2, "0.8-1.7", 75.7), (0.7, "0.4-1.1", 85.3)])]
for net, cls, comp, ai, vals in ch8:
    for m, (v, ci, red) in zip([0, 12, 24, 36], vals):
        add(K, "content", country="Benin", net_product=net, net_class=cls, component=comp, months=m, n_nets=30, statistic="mean", value=v, unit="g/kg",
            pct_of_baseline="" if red == "" else r1(100 - red), source_location="Parasit Vectors 2024 Table 8; retention also printed in Agbevo et al. 2024 Malar J Supplementary Table S2",
            exact="TRUE", notes=f"{ai}; 95% CI {ci}; GC-FID (CRA-W); one pooled reading per net. pct_of_baseline = 100 - printed '% reduction in AI content' (relative to new nets) = Agbevo 2024 S2 '% AI retention'.")
for net, cls, fs, att in [("Interceptor", PY, [99.7, 96, 64.2, 48.3, 19.5], [12.1, 25.9, 47.0, 64.9, 80.6]),
                          ("Royal Guard", PPF, [94.5, 79.0, 38.1, 17.8, 6.2], [22.2, 43.0, 66.2, 83.0, 92.6]),
                          ("Interceptor G2", CFP, [93.6, 83.7, 54.9, 42, 18.4], [14.9, 30.1, 56.2, 71.2, 79.9])]:
    for m, f, a in zip([6, 12, 24, 30, 36], fs, att):
        add(K, "physical", country="Benin", net_product=net, net_class=cls, months=m, measure="% functional survival (serviceable, excluding given away/sold/stolen)", value=f,
            source_location="Table 2", exact="TRUE", notes="Cohort 1 (2428 nets). 95% CI in source.")
        add(K, "physical", country="Benin", net_product=net, net_class=cls, months=m, measure="% attrition (all causes)", value=a, source_location="Table 2", exact="TRUE", notes="")
for net, v, lo, hi, hr in [("Interceptor", "2.3", "2.2", "2.4", "1 (reference)"), ("Royal Guard", "1.6", "1.4", "1.8", "1.49 (1.36-1.66) vs Interceptor"), ("Interceptor G2", "2.1", "2.0", "2.3", "1.13 (1.02-1.26) vs Interceptor")]:
    add(K, "estimates", net_product=net, component="whole net (physical)", quantity="median ITN survival time", value=v, lower=lo, upper=hi, unit="years",
        definition="median functional survival (physical; linear extrapolation of % serviceable to 50%), not insecticidal", source_location="Table 3",
        notes=f"HR {hr}. Text gives IG2 CI 2.0-2.2 (Table 3: 2.0-2.3).")

# accrombessi2023: Benin cRCT appendix, baseline content of the trial nets (new)
for net, cls, comp, ai, tgt, v, rsd in [("Royal Guard", PPF, "pyrethroid", "alpha-cypermethrin", "220 (+/-25%)", 264.9, 10.5), ("Royal Guard", PPF, "pyriproxyfen", "pyriproxyfen", "220 (+/-25%)", 289.0, 6.8),
                                        ("Interceptor G2", CFP, "pyrethroid", "alpha-cypermethrin", "100 (+/-25%)", 109.0, 7.7), ("Interceptor G2", CFP, "chlorfenapyr", "chlorfenapyr", "200 (+/-25%)", 208, 8.9),
                                        ("Interceptor", PY, "pyrethroid", "alpha-cypermethrin", "200 (+/-25%)", 275.0, 9.0)]:
    add("accrombessi2023", "content", country="Benin", net_product=net, net_class=cls, component=comp, months=0, n_nets=30, statistic="mean", value=v, unit="mg/m2",
        source_location="Lancet 2023 appendix (mmc1.pdf) p 4, Table S1", exact="TRUE",
        notes=f"{ai}; target {tgt} mg/m2; RSD {rsd}%. New nets, GC-FID. Field-aged content of the same trial nets: ngufor2024 (g/kg).")

# agbevo2024: Royal Guard hut arms (other arms in va/pbo extracts) and PermaNet 3.0 content
for m, n, d24, d72, nets, fr in [(0, 3340, 993, 1096, 24, 75.4), (12, 867, 165, 183, 84, 30.5), (24, 1120, 157, 194, 54, 11.0), (36, 786, 84, 114, 54, 25.4)]:
    for h, d in [(24, d24), (72, d72)]:
        add("agbevo2024", "hut", country="Benin", site="Cove (CREC/LSHTM hut station), West African huts", net_product="Royal Guard", net_class=PPF, months=m,
            species="An. gambiae s.l. (wild, pyrethroid-resistant)", n_total=n, n_dead=d, holding_h=h,
            source_location="Malar J 2024 Supplementary Table S1 ('N collected', 'N 24 h mortality', 'N 72 h mortality')", exact="TRUE",
            notes=f"{nets} replicate nets. " + ("New nets pooled over all hut trials (no per-round new-net counts). " if m == 0 else "Field-aged nets from the Benin trial cohort 2. ")
            + f"Reduction in fertility of blood-fed survivors {fr}%. Interceptor, IG2: dual_ai/va/extract/agbevo2024_arms.csv; PermaNet 3.0: pbo/extract/agbevo2024_arms.csv.")
for comp, ai, new, n36, ret in [("pyrethroid", "deltamethrin (sides)", (1.9, "1.8-2.1"), (0.3, "0.1-0.4"), 14.0), ("pyrethroid", "deltamethrin (roof)", (4.0, "3.9-4.1"), (2.7, "2.6-2.8"), 68.4), ("PBO", "PBO (roof)", (20.8, "20.0-21.6"), (5.7, "4.7-6.7"), 27.4)]:
    add("agbevo2024", "content", country="Benin", net_product="PermaNet 3.0", net_class=PBO, component=comp, months=0, n_nets="", statistic="mean", value=new[0], unit="g/kg",
        source_location="Malar J 2024 Supplementary Table S2", exact="TRUE", notes=f"{ai}; 95% CI {new[1]}. Not analysed at 12 and 24 months. PermaNet 3.0 was not a trial arm; field-aged nets for huts. ")
    add("agbevo2024", "content", country="Benin", net_product="PermaNet 3.0", net_class=PBO, component=comp, months=36, n_nets="", statistic="mean", value=n36[0], unit="g/kg", pct_of_baseline=ret,
        source_location="Malar J 2024 Supplementary Table S2", exact="TRUE", notes=f"{ai}; 95% CI {n36[1]}; % AI retention printed.")

# ---------------------------------------------------------------------------------------------
# fagbohoun2026: Mozambique, New Nets Project (cross-sectional withdrawals, 4 districts)
# ---------------------------------------------------------------------------------------------
K = "fagbohoun2026"
SD = "New Nets Project; repeated cross-sectional withdrawal of 2020 campaign nets near durability cohorts (one net type per district); ~30 nets/type at 6, 12, 24 months; baseline = new unused nets"
comb = "WHO cone then tunnel for cone failures (combined): cone KD60 >= 95% or 24 h mortality >= 80%; else tunnel mortality >= 80% or BFI >= 90%"
for m, n, d in [(0, 38, 88.7), (6, 30, 87.1), (12, 30, 98.3), (24, 30, 99.4)]:
    add(K, "bioefficacy", country="Mozambique", study_design=SD, net_product="pyrethroid-only pooled (MAGNet, DuraNet, Olyset Net; Gurue)", net_class=PY, component="pyrethroid",
        criterion=comb, test_strain="An. gambiae s.s. KISUMU (susceptible)", months=m, n_nets=n, n_meet=n, pct_meet="100.0", mean_mortality_pct=d,
        source_location="PLOS Glob Public Health 2026 Table 2 ('N ITNs passing')", exact="TRUE",
        notes="Brands pooled: whole nets MAGNet 16/22/19, DuraNet 5/1/4, Olyset Net 9/7/7 at 6/12/24 months (Table 1). mean_mortality = cone 24 h. Tunnel needed for 7 pieces (6 m) and 1 piece (24 m).")
for m, n, nm, d in [(0, 22, 22, 99.4), (6, 30, 30, 71.4), (12, 30, 30, 76.3), (24, 30, 30, 59.1)]:
    add(K, "bioefficacy", country="Mozambique", study_design=SD, net_product="Olyset Plus (Changara)", net_class=PBO, component="pyrethroid", criterion=comb,
        test_strain="An. gambiae s.s. KISUMU (susceptible)", months=m, n_nets=n, n_meet=nm, pct_meet="100.0", mean_mortality_pct=d, source_location="Table 3", exact="TRUE", notes="mean_mortality = cone 24 h.")
for m, n, nm, d in [(0, 16, 16, 98.5), (6, 30, 22, 81.4), (12, 30, 16, 76.5), (24, 30, 14, 50.9)]:
    add(K, "bioefficacy", country="Mozambique", study_design=SD, net_product="Olyset Plus (Changara)", net_class=PBO, component="PBO",
        criterion="WHO tunnel: 24 h mortality >= 80% or BFI >= 90%", test_strain="An. coluzzii AKRON (pyrethroid-resistant, P450-mediated; PBO restores)", months=m, n_nets=n, n_meet=nm,
        pct_meet=r1(100 * nm / n), mean_mortality_pct=d, source_location="Table 4", exact="TRUE", notes="")
for m, n, d in [(0, 19, 99.6), (6, 30, 99.5), (12, 30, 99.8), (24, 31, 99.6)]:
    add(K, "bioefficacy", country="Mozambique", study_design=SD, net_product="Royal Guard (Mandimba)", net_class=PPF, component="pyrethroid",
        criterion="WHO cone: KD60 >= 95% or 24 h mortality >= 80%", test_strain="An. gambiae s.s. KISUMU (susceptible)", months=m, n_nets=n, n_meet=n, pct_meet="100.0",
        mean_mortality_pct=d, source_location="Table 5", exact="TRUE", notes="")
for m, n, nm, red in [(0, 21, 21, 100), (6, 30, 13, 46), (12, 30, 18, 53.5), (24, 31, 27, 72.3)]:
    add(K, "bioefficacy", country="Mozambique", study_design=SD, net_product="Royal Guard (Mandimba)", net_class=PPF, component="pyriproxyfen",
        criterion="WHO cone, blood-fed, ovary dissection: >= 50% reduction in fertility vs control", test_strain="An. coluzzii AKRON (pyrethroid-resistant)", months=m, n_nets=n, n_meet=nm,
        pct_meet=r1(100 * nm / n), source_location="Table 5", exact="TRUE", notes=f"Pooled % reduction in fertility {red} (not mortality). Authors call the rise over time 'unusual'.")
for m, n, nm, d, bfi in [(0, 16, 16, 96.6, 77.0), (6, 30, 30, 96.5, 85.3), (12, 30, 29, 95.8, 93.6), (24, 30, 28, 90.8, 46.3)]:
    add(K, "bioefficacy", country="Mozambique", study_design=SD, net_product="Interceptor G2 (Guro)", net_class=CFP, component="chlorfenapyr",
        criterion="WHO tunnel (1 piece/net): 72 h mortality >= 80% or BFI >= 90%", test_strain="An. gambiae s.s. VKPER (moderately pyrethroid-resistant, mainly kdr L1014F; <60% alpha-cypermethrin bottle mortality)",
        months=m, n_nets=n, n_meet=nm, pct_meet=r1(100 * nm / n), mean_mortality_pct=d, source_location="Table 6", exact="TRUE",
        notes=f"BFI {bfi}%. Paper assigns this test to chlorfenapyr; with VKPER the pyrethroid may contribute. 6 and 24 month nets tested in huts first, then cut. "
        + ("24-month '% blood-fed' printed 49.2 equals '% passage' (351/3148 = 11.2%; probable typo). " if m == 24 else "")
        + "No IG2 pyrethroid (Kisumu) test.")
for net, cls, comp, ai, vals, note in [
        ("MAGNet (Gurue)", PY, "pyrethroid", "alpha-cypermethrin", [(12, 73), (24, 56)], ""),
        ("Olyset Net and DuraNet (Gurue)", PY, "pyrethroid", "permethrin / alpha-cypermethrin", [(24, "")], "Text: 'maintained relatively high levels ... (>=80%) after 24 months'; exact values figure-only (Fig 6)."),
        ("Olyset Plus (Changara)", PBO, "pyrethroid", "permethrin", [(12, 73), (24, 48)], ""),
        ("Olyset Plus (Changara)", PBO, "PBO", "PBO", [(12, 48), (24, 8)], ""),
        ("Royal Guard (Mandimba)", PPF, "pyrethroid", "alpha-cypermethrin", [(24, "")], "Text: alpha-cypermethrin and pyriproxyfen 'both ... retaining approximately 47-67% by 24 months' (not assigned per AI); Fig 6 only."),
        ("Royal Guard (Mandimba)", PPF, "pyriproxyfen", "pyriproxyfen", [(24, "")], "See alpha-cypermethrin row: 47-67% range for both AIs; Fig 6 only."),
        ("Interceptor G2 (Guro)", CFP, "pyrethroid", "alpha-cypermethrin", [(24, 66)], ""),
        ("Interceptor G2 (Guro)", CFP, "chlorfenapyr", "chlorfenapyr", [(24, 32)], "Abstract: 'only ... 32% remaining at 24 months'.")]:
    for m, p in vals:
        add(K, "content", country="Mozambique", net_product=net, net_class=cls, component=comp, months=m, n_nets="", statistic="% retention vs baseline (text)", value="", unit="",
            pct_of_baseline=p, source_location="Results 'Chemical analysis results' paragraph (Fig 6 is figure-only)", exact="TRUE" if p != "" else "",
            notes=f"{ai}. GC-FID (CRA-W); pieces pooled per net (n nets ~ Table 1). {note} g/kg values not printed.")

# ---------------------------------------------------------------------------------------------
# raharinjatovo2024: Burkina Faso PMI VectorLink / NNP durability monitoring (one brand per district)
# ---------------------------------------------------------------------------------------------
K = "raharinjatovo2024"
SD = "PMI durability monitoring, prospective cohort of 2019 campaign nets; one brand per district (Banfora IG2, Gaoua Interceptor, Orodara PermaNet 3.0); 30 nets/round withdrawn from neighbouring households (cohort nets only at endline)"
S8 = "Malar J 2024 Additional file 1, table headed 'Table 8. Insecticide Effectiveness of Campaign ITNs' (text cites Table S8)"
for (m, o, mi, d, kd) in [(4.3, 100, 100, 99.9, 96.9), (13.1, 100, 100, 99.2, 94.0), (24.1, 100, 100, 99.5, 95.8), (36.1, 60.0, 86.7, 70.8, 75.8)]:
    add(K, "bioefficacy", country="Burkina Faso", study_design=SD, net_product="Interceptor (Gaoua)", net_class=PY, component="pyrethroid",
        criterion="WHO cone, 'optimal effectiveness': KD60 >= 95% or 24 h mortality >= 80% (cone only; no tunnel)", test_strain="An. gambiae Kisumu (susceptible)",
        months=m, n_nets=30, n_meet=round(o * 30 / 100), pct_meet=o, mean_mortality_pct=d, source_location=S8, exact="FALSE",
        notes=f"n_meet derived = pct x 30 / 100. months = mean months since campaign (nominal rounds baseline/12/24/36). Minimal effectiveness (KD60 >= 75% or mortality >= 50%) {mi}%. Mean KD60 {kd}%. 95% CI at endline 37.2-82.8.")
for (m, n, s72, s24, r72, r24, bs, br) in [(1.4, 30, 99.1, 98.8, 84.5, 71.2, 89.2, 55.2), (10.1, 30, 99.2, 99.2, 66.2, 55.1, 97.6, 55.1), (24.1, 24, 98.8, 98.8, 71.8, 57.3, 50.9, 61.9), (33.1, 30, 93.3, 86.9, 50.5, 44.5, 78.8, 53.6)]:
    add(K, "bioefficacy", country="Burkina Faso", study_design=SD, net_product="Interceptor G2 (Banfora)", net_class=CFP, component="whole net",
        criterion="WHO tunnel, 72 h mortality (mean of nets); no pass shares printed", test_strain="An. gambiae Kisumu (susceptible)", months=m, n_nets=n,
        mean_mortality_pct=s72, source_location=S8, exact="TRUE", notes=f"24 h mortality {s24}%; BFI {bs}%. Susceptible strain: pyrethroid and chlorfenapyr both act.")
    add(K, "bioefficacy", country="Burkina Faso", study_design=SD, net_product="Interceptor G2 (Banfora)", net_class=CFP, component="chlorfenapyr",
        criterion="WHO tunnel, 72 h mortality (mean of nets); no pass shares printed", test_strain="An. coluzzii VKPER (pyrethroid-resistant, kdr L1014F f=0.82-0.95; chlorfenapyr-susceptible)",
        months=m, n_nets=n, mean_mortality_pct=r72, source_location=S8, exact="TRUE",
        notes=f"24 h mortality {r24}%; BFI {br}%. Component per study design; kdr-only resistance so the pyrethroid may contribute. 36-month round in Banfora done at 33 months.")
for (m, sk, rk, rs) in [(5.5, 100, 71.7, 23.8), (14.4, 99.1, 75.1, 52.6), (24.2, 97.2, 51.6, 21.1), (36.1, 71.9, 25.7, 10.9)]:
    add(K, "bioefficacy", country="Burkina Faso", study_design=SD, net_product="PermaNet 3.0 (Orodara), side panels", net_class=PBO, component="pyrethroid",
        criterion="WHO cone, 24 h mortality (mean); no pass shares printed", test_strain="An. gambiae Kisumu (susceptible)", months=m, n_nets=30, mean_mortality_pct=sk, source_location=S8, exact="TRUE", notes="")
    add(K, "bioefficacy", country="Burkina Faso", study_design=SD, net_product="PermaNet 3.0 (Orodara), roof", net_class=PBO, component="PBO",
        criterion="WHO cone, 24 h mortality (mean); no pass shares printed", test_strain="An. coluzzii VKPER (pyrethroid-resistant)", months=m, n_nets=30, mean_mortality_pct=rk, source_location=S8, exact="TRUE",
        notes=f"Side panels (pyrethroid only) vs VKPER: {rs}%.")
for net, cls, comp, ai, ms, vals in [
        ("Interceptor G2 (Banfora)", CFP, "pyrethroid", "alpha-cypermethrin (target 2.4 g/kg)", [1.4, 10.1, 24.1, 33.1], [2.7, 2.3, 2.0, 1.7]),
        ("Interceptor G2 (Banfora)", CFP, "chlorfenapyr", "chlorfenapyr (target 4.8 g/kg)", [1.4, 10.1, 24.1, 33.1], [5.0, 3.5, 2.2, 1.6]),
        ("Interceptor (Gaoua)", PY, "pyrethroid", "alpha-cypermethrin (target 5.0 g/kg)", [4.3, 13.1, 24.1, 36.1], [3.3, 2.7, 1.7, 0.8]),
        ("PermaNet 3.0 (Orodara), side panels", PBO, "pyrethroid", "deltamethrin (target 2.1 g/kg)", [5.5, 14.4, 24.2, 36.1], [1.5, 0.8, 0.8, 0.3]),
        ("PermaNet 3.0 (Orodara), roof", PBO, "pyrethroid", "deltamethrin (target 4.0 g/kg)", [5.5, 14.4, 24.2, 36.1], [3.5, 3.3, 3.0, 2.6]),
        ("PermaNet 3.0 (Orodara), roof", PBO, "PBO", "PBO (target 25 g/kg)", [5.5, 14.4, 24.2, 36.1], [15.2, 9.0, 7.8, 3.9])]:
    for i, (m, v) in enumerate(zip(ms, vals)):
        add(K, "content", country="Burkina Faso", net_product=net, net_class=cls, component=comp, months=m, n_nets="", statistic="mean", value=v, unit="g/kg",
            pct_of_baseline="" if i == 0 else r1(100 * v / vals[0]), source_location=S8 + ", 'Chemical Content'", exact="TRUE" if i == 0 else "FALSE",
            notes=f"{ai}. Pieces pooled per net (CRA-W). n per round not printed (30 nets withdrawn; IG2 bioassay N=24 at 24 months). pct_of_baseline derived vs FIRST ROUND (already {ms[0]} months after campaign), not vs new nets. Paper's reductions are vs target dose (endline: CFP -67%, IG2 alpha-cypermethrin -29%, Interceptor -84%, PBO -84%).")
for net, cls, vals, med in [("Interceptor G2 (Banfora)", CFP, [94.9, 63.4, 47.5], ("2.6", "1.9", "3.2")), ("Interceptor (Gaoua)", PY, [85.0, 57.8, 37.1], ("2.4", "1.9", "2.9")), ("PermaNet 3.0 (Orodara)", PBO, [88.6, 71.4, 53.8], ("3.2", "2.5", "4.0"))]:
    for m, v in zip([12, 24, 36], vals):
        add(K, "physical", country="Burkina Faso", net_product=net, net_class=cls, months=m, measure="% cohort nets surviving in serviceable condition", value=v,
            source_location="Table 1 (second, third round, endline)", exact="TRUE", notes="Nominal months (rounds at 12/24/36 months; Banfora endline at 33 months). 95% CI in source.")
    add(K, "estimates", net_product=net, component="whole net (physical)", quantity="median useful life", value=med[0], lower=med[1], upper=med[2], unit="years",
        definition="median survival in serviceable condition (physical; linear extrapolation of last two rounds)", source_location="Table 1", notes="Brands confounded with district.")

# ---------------------------------------------------------------------------------------------
# cyubahiro2026: Rwanda PMI durability monitoring 2020-2023 (preprint + PMI Evolve 36-month report)
# ---------------------------------------------------------------------------------------------
K = "cyubahiro2026"
SD = "PMI durability monitoring, prospective cohort of 2020 campaign nets; one brand per district (Karongi IG2, Ruhango Yahe, Burera Olyset, Kicukiro PermaNet 3.0); 30 nets/round withdrawn from neighbouring non-cohort households"
REP = "PMI Evolve Rwanda 36-month DM report (durabilitymonitoring.org, Aug 2026)"
PRE = "Research Square preprint rs-11127486 (2026)"
for net, ms, opt, mi, d, kd, tab in [
        ("Yahe LN (Ruhango)", [6.9, 15.6, 25.0, 39.1], [100, 80.0, 53.3, 0.0], ["100", "100", "100.0", "0.6 (0.4-0.8) [as printed]"], [100, 85.1, 81.3, 53.3], [98.7, 83.1, 85.9, 54.2], "Table 19 (= preprint Table 9)"),
        ("Olyset (Burera)", [6.5, 15.2, 24.6, 38.5], [43.3, 53.3, 0.0, 0.0], ["93.3", "83.3", "93.3", "0.6 (0.4-0.7) [as printed]"], [75.8, 66.2, 62.6, 52.2], [69.7, 85.0, 67.5, 51.7], "Table 21 (= preprint Table 11)")]:
    for m, o, mm, dd, k in zip(ms, opt, mi, d, kd):
        add(K, "bioefficacy", country="Rwanda", study_design=SD, net_product=net, net_class=PY, component="pyrethroid",
            criterion="WHO cone, 'optimal effectiveness': KD60 >= 95% or 24 h mortality >= 80% (cone only)", test_strain="An. gambiae s.s. Kisumu (susceptible)",
            months=m, n_nets=30, n_meet=round(o * 30 / 100), pct_meet=o, mean_mortality_pct=dd, source_location=f"{REP} {tab}; months from report Table 1",
            exact="FALSE", notes=f"n_meet derived = pct x 30 / 100. Minimal effectiveness {mm}%. Mean KD60 {k}%. Yahe target 1.4 g/kg deltamethrin; Olyset 20 g/kg permethrin.")
for m, kd, d in [(3.2, 95.3, 99.5), (11.9, 96.3, 93.3), (24.4, 80.1, 80.0), (35.2, 55.9, 56.5)]:
    add(K, "bioefficacy", country="Rwanda", study_design=SD, net_product="Interceptor G2 (Karongi)", net_class=CFP, component="pyrethroid",
        criterion="WHO cone, 24 h mortality (mean); no pass shares printed for IG2", test_strain="An. gambiae s.s. Kisumu (susceptible)", months=m, n_nets=30, mean_mortality_pct=d,
        source_location=f"{REP} Table 25; months from Table 1", exact="TRUE", notes=f"Mean KD60 {kd}%. Report Table 1 shows '--' for IG2 optimal effectiveness.")
for m, d72, d24, bfi in [(3.2, 81.8, 72.5, 41.1), (24.4, 53.0, 44.7, 74.3), (35.2, 56.5, 42.4, 44.7)]:
    add(K, "bioefficacy", country="Rwanda", study_design=SD, net_product="Interceptor G2 (Karongi)", net_class=CFP, component="chlorfenapyr",
        criterion="WHO tunnel, 72 h mortality (mean); no pass shares printed", test_strain="wild pyrethroid-resistant An. gambiae s.l. (Rukara/Mwogo; 37-75% deltamethrin/alpha-cypermethrin tube mortality)",
        months=m, n_nets=30, mean_mortality_pct=d72, source_location=f"{REP} Table 26; months from Table 1", exact="TRUE",
        notes=f"24 h {d24}%; BFI {bfi}%. Not done at 12 months (budget). New IG2 positive control 72 h: 93.3, 97.3, 98.0%; new alpha-cypermethrin-only net 72 h: 78.8, 0.0, 0.0%. Preprint text gives baseline BFI 55.0% (report 41.1%; SOURCE CONFLICT).")
for m, sk, rk, sk_side in [(6.9, 100, 98.9, 99.8), (15.5, 99.7, 52.2, 96.9), (25.0, 92.4, 51.2, 81.7), (39.0, 70.3, 48.0, 56.7)]:
    add(K, "bioefficacy", country="Rwanda", study_design=SD, net_product="PermaNet 3.0 (Kicukiro), roof", net_class=PBO, component="PBO",
        criterion="WHO cone, 24 h mortality (mean); no pass shares printed", test_strain="wild pyrethroid-resistant An. gambiae s.l.", months=m, n_nets=30, mean_mortality_pct=rk,
        source_location=f"{REP} Table 23; months from Table 1", exact="TRUE", notes=f"Kisumu: roof {sk}%, sides (pyrethroid only) {sk_side}%.")
for net, cls, comp, ai, ms, vals, ns, tab in [
        ("Yahe LN (Ruhango)", PY, "pyrethroid", "deltamethrin (target 1.4 g/kg)", [6.9, 15.6, 25.0, 39.1], [0.9, 0.5, 0.4, 0.2], 15, "Table 20"),
        ("Olyset (Burera)", PY, "pyrethroid", "permethrin (target 20 g/kg)", [6.5, 15.2, 24.6, 38.5], [22.0, 20.0, 17.7, 19.0], 15, "Table 22"),
        ("Interceptor G2 (Karongi)", CFP, "pyrethroid", "alpha-cypermethrin (target 2.4 g/kg)", [11.9, 24.4, 35.2], [2.1, 1.7, 1.3], 15, "Table 27"),
        ("Interceptor G2 (Karongi)", CFP, "chlorfenapyr", "chlorfenapyr (target 4.8 g/kg)", [11.9, 24.4, 35.2], [3.0, 2.2, 1.9], 15, "Table 27"),
        ("PermaNet 3.0 (Kicukiro), side panels", PBO, "pyrethroid", "deltamethrin (target 2.1 g/kg)", [6.9, 15.5, 25.0, 39.0], [1.5, 1.0, 0.7, 0.4], 15, "Table 24"),
        ("PermaNet 3.0 (Kicukiro), roof", PBO, "pyrethroid", "deltamethrin (target 4 g/kg)", [6.9, 15.5, 25.0, 39.0], [3.3, 3.5, 3.1, 3.7], 15, "Table 24"),
        ("PermaNet 3.0 (Kicukiro), roof", PBO, "PBO", "PBO (target 25 g/kg)", [6.9, 15.5, 25.0, 39.0], [14.9, 13.5, 11.4, 4.8], 15, "Table 24")]:
    for i, (m, v) in enumerate(zip(ms, vals)):
        add(K, "content", country="Rwanda", net_product=net, net_class=cls, component=comp, months=m, n_nets=ns, statistic="mean", value=v, unit="g/kg",
            pct_of_baseline="" if i == 0 else r1(100 * v / vals[0]), source_location=f"{REP} {tab}", exact="TRUE" if i == 0 else "FALSE",
            notes=f"{ai}; CDC Atlanta. pct_of_baseline derived vs first listed round ({ms[0]} months), not new nets."
            + (" Report table has no baseline column; preprint text gives baseline alpha-cypermethrin 2.6 (2.3-2.8) and chlorfenapyr 4.4 (3.9-5.0) g/kg (not in report)." if "G2" in net else "")
            + (" PermaNet side-panel baseline N=14." if "side" in net and i == 0 else ""))
for comp, v, ci in [("pyrethroid", 2.6, "2.3-2.8"), ("chlorfenapyr", 4.4, "3.9-5.0")]:
    add(K, "content", country="Rwanda", net_product="Interceptor G2 (Karongi)", net_class=CFP, component=comp, months=3.2, n_nets="", statistic="mean", value=v, unit="g/kg",
        source_location=f"{PRE} Results text (Insecticidal Efficacy)", exact="TRUE", notes=f"Baseline round (mean 3.2 months after campaign per report Table 1); 95% CI {ci}; not in report Table 27.")
for net, cls, vals, med, g in [("PermaNet 3.0 (Kicukiro)", PBO, [89.3, 78.8, 60.9], ("4.0", "3.6", "4.4"), "3.4 / 3.8"), ("Yahe LN (Ruhango)", PY, [91.9, 83.7, 66.2], ("4.3", "4.0", "4.7"), "4.0 / 4.2"),
                               ("Interceptor G2 (Karongi)", CFP, [87.3, 72.9, 53.0], ("3.1", "2.7", "3.8"), "3.0 / 3.1"), ("Olyset (Burera)", PY, [69.8, 54.1, 33.4], ("2.3", "2.0", "2.7"), "2.4 / 2.6")]:
    for m, v in zip([12, 24, 36], vals):
        add(K, "physical", country="Rwanda", net_product=net, net_class=cls, months=m, measure="% cohort nets surviving in serviceable condition", value=v,
            source_location=f"{PRE} Table 6", exact="TRUE", notes="Nominal months. 95% CI in source.")
    add(K, "estimates", net_product=net, component="whole net (physical)", quantity="median useful life", value=med[0], lower=med[1], upper=med[2], unit="years",
        definition="median survival in serviceable condition (physical; extrapolated from last two rounds)", source_location=f"{PRE} Table 6",
        notes=f"Graphical estimates at 24/36 months: {g} years. Brands confounded with district.")

# ---------------------------------------------------------------------------------------------
# esch2026: Cameroon streamlined DM (IG2 Lagdo; DuraNet Plus Pitoa); no pyrethroid-only comparator
# ---------------------------------------------------------------------------------------------
K = "esch2026"
SD = "PMI streamlined durability monitoring (repeat cross-sectional withdrawal of 30 campaign nets/round; 2022 campaign); IG2 in Lagdo, DuraNet Plus in Pitoa; no pyrethroid-only arm"
T4 = "Malar J 2026 Table 4"
for m, s72, s24, r72, r24, bfr, n in [(0, 93.5, 78.6, 86.7, 79.5, 89.5, 20), (12.6, 91.8, 77.1, 70.3, 54.4, 43.4, 30), (22.5, 90.9, 88.9, 71.0, 51.7, 84.1, 30), (32.5, 80.5, 74.3, 55.3, 42.6, 9.0, 30)]:
    add(K, "bioefficacy", country="Cameroon", study_design=SD, net_product="Interceptor G2 (Lagdo)", net_class=CFP, component="whole net",
        criterion="WHO tunnel (13 h), 72 h mortality (mean); no pass shares", test_strain="An. gambiae Kisumu (susceptible)", months=m, n_nets=n, mean_mortality_pct=s72,
        source_location=T4, exact="TRUE", notes=f"24 h {s24}%. months 0 = pre-distribution samples; others mean months since campaign.")
    add(K, "bioefficacy", country="Cameroon", study_design=SD, net_product="Interceptor G2 (Lagdo)", net_class=CFP, component="chlorfenapyr",
        criterion="WHO tunnel (13 h), 72 h mortality (mean); no pass shares", test_strain="An. coluzzii Monatele (wild-caught larvae, pyrethroid-resistant)", months=m, n_nets=n,
        mean_mortality_pct=r72, source_location=T4, exact="TRUE", notes=f"24 h {r24}%; BFI {bfr}%. New IG2 positive control 72 h 60.5, 62.0, 68.7% at 12/24/36-month rounds.")
for m, s, r, n in [(0, 100, 23.0, 20), (15.8, 99.7, 24.2, 30), (25.3, 92.2, 16.4, 30), (35.4, 99.8, 5.1, 30)]:
    add(K, "bioefficacy", country="Cameroon", study_design=SD, net_product="DuraNet Plus (Pitoa)", net_class=PBO, component="pyrethroid",
        criterion="WHO cone, 24 h mortality (mean)", test_strain="An. gambiae Kisumu (susceptible)", months=m, n_nets=n, mean_mortality_pct=s, source_location="Malar J 2026 Table 3", exact="TRUE", notes="")
    add(K, "bioefficacy", country="Cameroon", study_design=SD, net_product="DuraNet Plus (Pitoa)", net_class=PBO, component="PBO",
        criterion="WHO cone, 24 h mortality (mean)", test_strain="An. coluzzii Monatele (pyrethroid-resistant)", months=m, n_nets=n, mean_mortality_pct=r, source_location="Malar J 2026 Table 3", exact="TRUE",
        notes="New DuraNet Plus control 23.7, 22.2, 8.7%.")
for net, cls, comp, ai, ms, vals, meds in [
        ("Interceptor G2 (Lagdo)", CFP, "pyrethroid", "alpha-cypermethrin (target 2.4 g/kg)", [0, 12.6, 22.5, 32.5], [2.2, 1.7, 1.3, 0.9], [2.2, 1.9, 1.4, 0.7]),
        ("Interceptor G2 (Lagdo)", CFP, "chlorfenapyr", "chlorfenapyr (target 4.8 g/kg)", [0, 12.6, 22.5, 32.5], [4.0, 2.4, 1.5, 1.0], [3.9, 2.5, 1.3, 0.6]),
        ("DuraNet Plus (Pitoa)", PBO, "pyrethroid", "alpha-cypermethrin (target 6 g/kg)", [0, 15.8, 25.3, 35.4], [5.8, 2.0, 4.0, 2.4], [5.9, 2.1, 4.5, 2.6]),
        ("DuraNet Plus (Pitoa)", PBO, "PBO", "PBO (target 2.2 g/kg)", [0, 15.8, 25.3, 35.4], [2.0, 0.6, 0.9, 0.4], [2.0, 0.4, 0.6, 0.3])]:
    for i, (m, v, md) in enumerate(zip(ms, vals, meds)):
        add(K, "content", country="Cameroon", net_product=net, net_class=cls, component=comp, months=m, n_nets=10 if i == 0 else 30, statistic="mean", value=v, unit="g/kg",
            pct_of_baseline="" if i == 0 else r1(100 * v / vals[0]), source_location=f"Malar J 2026 Table {'4' if 'G2' in net else '3'} 'Chemical content'",
            exact="TRUE" if i == 0 else "FALSE", notes=f"{ai}; median {md}. Pre-distribution and 12/24 months by CDC, endline by CRA-W. pct_of_baseline derived vs pre-distribution mean.")
for net, cls, vals in [("Interceptor G2 (Lagdo)", CFP, [(12, 13.9, 6.3), (24, 41.2, 12.7), (36, 42.5, 31.5)]), ("DuraNet Plus (Pitoa)", PBO, [(12, 5.5, 1.3), (24, 42.5, 7.5), (36, 50.5, 35.0)])]:
    for m, a, w in vals:
        add(K, "physical", country="Cameroon", net_product=net, net_class=cls, months=m, measure="% attrition (all causes)", value=a, source_location="Table 1", exact="TRUE",
            notes="Abstract says all-cause attrition 51% DNP and 32% IG2 at 36 months; Table 1 / text give IG2 42.5% all-cause and 31.5% wear and tear (abstract conflates).")
        add(K, "physical", country="Cameroon", net_product=net, net_class=cls, months=m, measure="% attrition due to wear and tear", value=w, source_location="Table 1", exact="TRUE", notes="")

# pmievolve2024cdi: Cote d'Ivoire DM snapshot (IG2 Aboisso; PermaNet 3.0 Abengourou)
K = "pmievolve2024cdi"
SD = "PMI durability monitoring (2021 campaign), one brand per district; 36-month snapshot report"
SRC = "PMI Evolve Cote d'Ivoire 36-month DM snapshot (Sep 2024, durabilitymonitoring.org) Table 1"
for m, r, ci, cfp, ccfp in [(5.6, 63.1, "53.1-73.1", 3.78, "3.44-4.12"), (11.3, 63.7, "59.3-68.2", 2.61, "2.01-3.21"), (23.7, 58.3, "50.1-66.4", 1.53, "1.09-1.98"), (34.7, 66.0, "63.7-68.3", 1.52, "1.01-2.04")]:
    add(K, "bioefficacy", country="Cote d'Ivoire", study_design=SD, net_product="Interceptor G2 (Aboisso)", net_class=CFP, component="chlorfenapyr",
        criterion="WHO tunnel, 72 h mortality (mean); no pass shares printed", test_strain="wild-strain An. gambiae s.l. (pyrethroid-resistant)", months=m,
        mean_mortality_pct=r, source_location=SRC, exact="TRUE", notes=f"95% CI {ci}. n nets not printed. Text: BFI 74% at baseline to 43% at 36 months; Kisumu mortality >99% at 36 months for both brands.")
    add(K, "content", country="Cote d'Ivoire", net_product="Interceptor G2 (Aboisso)", net_class=CFP, component="chlorfenapyr", months=m, statistic="mean", value=cfp, unit="g/kg",
        pct_of_baseline="" if m == 5.6 else r1(100 * cfp / 3.78), source_location=SRC, exact="TRUE" if m == 5.6 else "FALSE",
        notes=f"95% CI {ccfp}; target 4.8 g/kg (acceptable 3.6-6). pct_of_baseline derived vs first round (5.6 months).")
add(K, "content", country="Cote d'Ivoire", net_product="Interceptor G2 (Aboisso)", net_class=CFP, component="pyrethroid", months=34.7, statistic="mean", value=1.52, unit="g/kg",
    source_location="snapshot text (IG2 bioassay and chemical results)", exact="TRUE", notes="alpha-cypermethrin; '37% loss vs target 2.4 g/kg'; earlier rounds figure-only.")
for m, r, pbo in [(5.6, 52.3, 14.91), (11.3, 54.0, 12.03), (23.7, 45.7, 6.24), (34.7, 12.0, 6.81)]:
    add(K, "bioefficacy", country="Cote d'Ivoire", study_design=SD, net_product="PermaNet 3.0 (Abengourou), roof", net_class=PBO, component="PBO",
        criterion="WHO cone, 24 h mortality (mean)", test_strain="wild-strain An. gambiae s.l. (pyrethroid-resistant)", months=m, mean_mortality_pct=r, source_location=SRC, exact="TRUE", notes="")
    add(K, "content", country="Cote d'Ivoire", net_product="PermaNet 3.0 (Abengourou), roof", net_class=PBO, component="PBO", months=m, statistic="mean", value=pbo, unit="g/kg",
        pct_of_baseline="" if m == 5.6 else r1(100 * pbo / 14.91), source_location=SRC, exact="TRUE" if m == 5.6 else "FALSE",
        notes="Footnote says PBO 'manufactured with 4 g/kg on roof' but text says target 25 g/kg (SOURCE CONFLICT in footnote). pct_of_baseline derived vs first round.")
add(K, "estimates", net_product="Interceptor G2 (Aboisso)", component="whole net (physical)", quantity="median useful life", value="4.8", lower="3.7", upper="6.2", unit="years",
    definition="median survival in serviceable condition (physical)", source_location="snapshot, 'Cohort ITN Survival in Serviceable Condition'",
    notes="Authors: interpret with caution (24-month survival 84.5% bordered the 85% rule). PermaNet 3.0 median not calculable (85.8% at endline).")

# gw2026nigeria: Nigeria streamlined DM (IG2 only, Kebbi)
K = "gw2026nigeria"
SRC = "GiveWell/PMI Evolve Nigeria SDM 36-month snapshot (Jun 2026, durabilitymonitoring.org) Table 1"
for m, r72, bfi, ac, cfp in [(0, 67.7, 95.5, 2.20, 4.02), (14.9, 48.8, 97.4, 1.25, 1.19), (24.8, 62.3, 98.3, 0.67, 0.36), (36.7, 43.8, 98.1, 0.71, 0.35)]:
    add(K, "bioefficacy", country="Nigeria", study_design="streamlined durability monitoring, IG2 only (Argungu LGA, Kebbi; Nov 2022 campaign); 30 nets/round", net_product="Interceptor G2",
        net_class=CFP, component="chlorfenapyr", criterion="WHO tunnel, 72 h mortality (mean); no pass shares printed", test_strain="An. arabiensis Kingani (pyrethroid-resistant; alpha-cypermethrin-only net gave 59% 72 h tunnel mortality)",
        months=m, n_nets=30 if m else "", mean_mortality_pct=r72, source_location=SRC, exact="TRUE",
        notes=f"BFI {bfi}%. Susceptible An. gambiae Ifakara 72 h >92% all rounds (text). Kingani strain only partly resistant, so pyrethroid contributes to this measure.")
    for comp, v, b in [("pyrethroid", ac, 2.20), ("chlorfenapyr", cfp, 4.02)]:
        add(K, "content", country="Nigeria", net_product="Interceptor G2", net_class=CFP, component=comp, months=m, statistic="mean", value=v, unit="g/kg",
            pct_of_baseline="" if m == 0 else r1(100 * v / b), source_location=SRC, exact="TRUE" if m == 0 else "FALSE",
            notes="months 0 = pre-distribution. Printed reductions are vs target (2.4 / 4.8 g/kg); pct_of_baseline derived vs pre-distribution.")

# nnp2023report: New Nets Project final report (Nigeria durability text; Mozambique survival)
K = "nnp2023report"
SRC = "PATH New Nets Project final report, Dec 2023, Nigeria 'Durability monitoring' (p 68-69)"
for net, cls, comp, m, d, note in [
        ("Interceptor G2", CFP, "chlorfenapyr", 0, 70, "Tunnel 72 h, resistant NAG strain; 'blood feeding index' 22.3 at baseline, 43.8 at 12 months, 34.2 at 24 months (undefined index)."),
        ("Interceptor G2", CFP, "chlorfenapyr", 24, 46.5, "Tunnel 72 h, NAG; interim results."),
        ("Royal Guard", PPF, "whole net", 24, 55, "Mortality vs NAG 54% at 24 h, 55% at 72 h; baseline 'optimal knockdown and mortality' vs NAG."),
        ("pyrethroid-PBO ITN (brand not named in text)", PBO, "PBO", 24, 60.3, "88.4% knockdown; baseline optimal vs NAG.")]:
    add(K, "bioefficacy", country="Nigeria", study_design="New Nets Project durability monitoring (one net type per LGA incl. standard ITNs in Ejigbo); interim 24-month results",
        net_product=net, net_class=cls, component=comp, criterion="mean mortality vs resistant Nigeria An. gambiae (NAG) strain, as printed in text; test type/holding as noted",
        test_strain="Nigeria An. gambiae (NAG), pyrethroid-resistant", months=m, mean_mortality_pct=d, source_location=SRC, exact="TRUE",
        notes=note + " Text: 'All four brands of ITNs achieved optimal effectiveness against susceptible Kisumu strains at all timepoints' (no n printed). Final bioassay report not found.")
for net, v in [("Olyset Plus (Changara, Mozambique)", "1.8"), ("Royal Guard (Mandimba, Mozambique)", "1.8"), ("Interceptor G2 (Guro, Mozambique)", "2.5")]:
    add(K, "estimates", net_product=net, component="whole net (physical)", quantity="median survival in serviceable condition", value=v, unit="years",
        definition="physical median lifespan from 22-month durability data", source_location="NNP final report, Mozambique 'Durability monitoring' (p 35-36, Fig MN14)",
        notes="Survival in serviceable condition at 22 months: 53% PBO, 71% IG2, 47% RG. Nigeria sites: >= 5 years all sites (low use).")

# konan2026: Cote d'Ivoire cross-sectional, 3 years after 2021 campaign
for net, cls, n, d in [("new-generation LLINs pooled (Interceptor G2 and deltamethrin-PBO)", "mixed (pyrethroid-chlorfenapyr, pyrethroid-PBO)", 229, 51.23), ("standard LLINs pooled (alpha-cypermethrin and deltamethrin brands)", PY, 341, 49.32)]:
    add("konan2026", "bioefficacy", country="Cote d'Ivoire", study_design="cross-sectional withdrawal of 570 nets from 10 districts, ~3 years after 2021 campaign",
        net_product=net, net_class=cls, component="whole net", criterion="WHO cone (3 min), 24 h mortality (mean)", test_strain="An. gambiae s.l. Tiassale (wild, pyrethroid-resistant)",
        months=36, n_nets=n, mean_mortality_pct=d, source_location="Trans R Soc Trop Med Hyg 2026 Results 'LLIN bioefficacy' and Fig 3", exact="TRUE",
        notes="24 h cone cannot capture chlorfenapyr. All collected nets gave 100% KD60 and mortality vs Kisumu (text; no per-type n). IG2 not reported separately.")

# azizi2023: Tanzania (Misungwi) one 36-month net per type vs new
for net, cls, rows in [
        ("Interceptor G2", CFP, [("WHO cone, 24 h mortality", "An. gambiae s.s. Kisumu", 71.3, 51.3), ("WHO cone, 72 h mortality", "An. gambiae s.s. Kisumu", 81.3, 67.5),
                                 ("WHO cone, mortality (holding time not stated)", "An. gambiae s.s. Muleba-Kis (resistant)", 43.8, 18.8),
                                 ("WHO tunnel, mortality (holding time not stated)", "An. gambiae s.s. Kisumu", 95.1, 87.9), ("WHO tunnel, mortality (holding time not stated)", "An. gambiae s.s. Muleba-Kis (resistant)", 26.5, 20.2)]),
        ("Olyset Plus", PBO, [("WHO cone, 24 h mortality", "An. gambiae s.s. Kisumu", 90, 40), ("WHO cone, 72 h mortality", "An. gambiae s.s. Kisumu", 92.5, 52.5),
                              ("WHO cone, mortality (holding time not stated)", "An. gambiae s.s. Muleba-Kis (resistant)", 88.8, 5)])]:
    for crit, strain, new, aged in rows:
        for m, v in [(0, new), (36, aged)]:
            add("azizi2023", "bioefficacy", country="Tanzania", study_design="one new and one 36-month field net per type from the Misungwi trial (plus one lab-washed); fabric and bioassay comparison",
                net_product=net, net_class=cls, component="whole net", criterion=crit + " (mean; one net)", test_strain=strain, months=m, n_nets=1, mean_mortality_pct=v,
                source_location="Trop Med Infect Dis 2023 Results 3.1.1-3.1.2 (Figs 1-2)", exact="TRUE",
                notes="n = 1 net per condition (2 pieces x 40 mosquitoes in cones; 100 in tunnels). No pyrethroid-only comparator. Olyset Plus tunnel: 36-month 77.5% (Kisumu) and 23% (Muleba-Kis); new values not given in text.")

# ---------------------------------------------------------------------------------------------
# Modelling assumptions
# ---------------------------------------------------------------------------------------------
add("churcher2024", "estimates", net_product="pyrethroid-pyrrole ITN (Interceptor G2, PermaNet Dual)", component="whole net", quantity="assumption on waning of killing activity",
    unit="", definition="ability to kill mosquitoes wanes at the same rate as a pyrethroid-only ITN with the same hut-trial mortality",
    source_location="Lancet Glob Health 2024 Methods ('Given that pyrethroid-pyrrole ITN durability over their 3-year life expectancy is unknown, we assumed ...'); appendix 1 Eq S26-S27 (p 13)",
    notes="Basis: durability unknown. Half-life of a pyrethroid-only net in wild mosquitoes scaled by loss of killing in 20x-washed pyrethroid-only nets (EHT); logit(decay) linear in hut survival. Appendix 1 p 21 (trial validation): 'half-life of insecticide ... assumed to be equivalent between the net types in the absence of durability data for newer nets'. Appendix 1 p 21-22 limitation: uncertainty about how next-generation ITNs age.")
for cls, fn, vals in [("pyrethroid-only", "appendix 3 (mmc3.csv)", [3.809, 2.909, 2.079, 1.670, 0.769]), ("pyrethroid-PBO", "appendix 4 (mmc4.csv)", [4.350, 3.704, 3.380, 2.984, 1.150]),
                      ("pyrethroid-pyrrole", "appendix 5 (mmc5.csv)", [4.339, 3.884, 3.572, 3.368, 1.695])]:
    for res, v in zip([0, 0.5, 0.8, 0.9, 1.0], vals):
        add("churcher2024", "estimates", net_product=f"{cls} ITN (model class)", component="whole net", quantity=f"gamman at pyrethroid resistance {res}", value=f"{v:.3f}", unit="years",
            definition="model half-life of ITN insecticidal (killing) activity (malariasimulation 'gamman'); resistance = proportion surviving WHO discriminating-dose bioassay",
            source_location=f"Lancet Glob Health 2024 supplementary {fn}, row resistance = {res}",
            notes="Values rounded to 3 dp from the CSV. Class differences arise only through hut mortality (Eq S27), not from field durability data.")
for trial, vals in [("Mosha et al. (Tanzania)", [("pyrethroid-only", "2.3"), ("Interceptor G2", "2.4"), ("Olyset Plus", "1.7")]), ("Protopopoff et al. (Tanzania)", [("pyrethroid-only", "2.7"), ("Olyset Plus", "2.4")]),
                    ("Staedke et al. (Uganda)", [("both arms", "4.2")]), ("Accrombessi et al. (Benin)", [("pyrethroid-only", "4.6"), ("Interceptor G2", "3.3")])]:
    for net, v in vals:
        add("champagne2025", "estimates", net_product=net, component="whole net (use/physical)", quantity=f"ITN functional survival half-life, {trial}", value=v, unit="years",
            definition="half-life of a Weibull decay fitted to trial ITN usage (net loss), applied to effective coverage",
            source_location="Nat Commun 2025 Table 3", notes="Methods say half-life capped at 3 years, yet Table 3 prints 4.2-4.6 (SOURCE CONFLICT). Shape (Tanzania, Table 4): 2.4 IG2, 1.9 Olyset Plus.")
add("champagne2025", "estimates", net_product="Interceptor G2, Olyset Plus, pyrethroid-only", component="whole net", quantity="assumption on insecticidal durability", unit="",
    definition="entomological effects (deterrence, pre- and post-prandial killing) decay linearly from unwashed-net EHT estimate to 20x-washed estimate at 3 years (or field-aged estimate at 2 or 3 years)",
    source_location="Nat Commun 2025 Methods and Table 4 ('Insecticidal durability')", notes="Per net type and EHT; the authors note washing may not reproduce field loss for PBO or chlorfenapyr nets.")

# ---------------------------------------------------------------------------------------------
# Scope filter. The PBO extraction writes data/<key>_<type>.csv for the same sources (PBO and pyrethroid-only
# rows), so this script writes data/<key>_dualai_<type>.csv and drops rows that file set already holds:
# all PBO-net rows, and the pyrethroid-only rows listed below (identical values from the same tables).
PBO_PRODUCTS = ("Olyset Plus", "PermaNet 3.0", "DuraNet Plus", "pyrethroid-PBO")


def keep(key, kind, r):
    if r.get("net_class") == PBO:
        return False
    if kind == "estimates" and any(r["net_product"].startswith(p) for p in PBO_PRODUCTS):
        return False
    prod, src = r.get("net_product", ""), r.get("source_location", "")
    if key == "martin2024b" and prod == "Interceptor" and (src.startswith("Supplementary Table S3") or "Olyset Plus vs Interceptor" in src):
        return False  # in pbo martin2024b_bioefficacy.csv
    if key in ("mosha2022", "mosha2024") and kind == "content" and prod == "Interceptor":
        return False  # in pbo mosha2022/2024_content.csv
    if key == "fagbohoun2026" and r.get("net_class") == PY:
        return False  # pooled pyrethroid-only rows in pbo fagbohoun2026_*.csv
    if key == "raharinjatovo2024" and kind in ("bioefficacy", "content", "estimates") and prod.startswith("Interceptor ("):
        return False  # in pbo raharinjatovo2024_*.csv
    return True


for (key, kind), rows in sorted(ROWS.items()):
    rows = [r for r in rows if keep(key, kind, r)]
    if not rows:
        continue
    path = os.path.join(OUT, f"{key}_dualai_{kind}.csv")
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=COLS[kind].split(","))
        w.writeheader()
        w.writerows(rows)
    print(f"{path}: {len(rows)} rows")
