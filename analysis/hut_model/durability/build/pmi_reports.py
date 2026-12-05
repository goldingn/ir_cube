from w import write
# Zambia snapshot
key = "pmievolve2024zambia"
src = "PMI Evolve Zambia Durability Monitoring Snapshot 36 months (durabilitymonitoring.org, PMI_Evolve_Zambia_DM_36M_Snapshot-w-chemical-results_Approved_091224.docx), summary table"
des = "PMI Evolve durability monitoring, Zambia 2021-2024; ONE PRODUCT PER DISTRICT (Olyset Plus Nyimba; Veeralin Serenje); no pyrethroid-only field comparator (new Olyset used only as positive control)"
A = "pyrethroid-resistant An. arabiensis colony (characterised by WHO tube + molecular markers; PBO synergism not reported)"
K = "pyrethroid-susceptible An. gambiae s.s."
rows = []
for p, ms, mo in [("Olyset Plus", [8.1, 13.7, 25.2, 36.8], [40.1, 66.2, 12.9, 18.8]), ("Veeralin", [9.4, 23.1, 35.0], [34.3, 11.3, 19.8])]:
    for m, v in zip(ms, mo):
        rows.append(dict(net_product=p, net_class="pyrethroid-PBO", component="whole net", criterion="mean cone 24 h mortality (%)", test_strain=A, months=m, n_nets=None, mean_mortality_pct=v, source_location=src, exact="TRUE", notes="months = time since distribution printed in parentheses; number of nets tested per round not printed; KD60 100% at all rounds for both brands (text)"))
for p, m0, m1, v0, v1 in [("Olyset Plus", 8.1, 36.8, 76, 33), ("Veeralin", 9.4, 35.0, 99, 92)]:
    for m, v in [(m0, v0), (m1, v1)]:
        rows.append(dict(net_product=p, net_class="pyrethroid-PBO", component="pyrethroid", criterion="mean cone 24 h mortality (%)", test_strain=K, months=m, n_nets=None, mean_mortality_pct=v, source_location=src.replace("summary table", "text 'Bioassay and Chemical Results'"), exact="TRUE", notes="baseline and endline values only (rounded, text)"))
write(key, "bioefficacy", rows, dict(country="Zambia", study_design=des))
rows = []
for p, ms, vals, cis, tgt in [("Olyset Plus", [8.1, 13.7, 25.2, 36.8], [4.5, 3.8, 2.1, 1.7], ["3.8-5.1", "3.1-4.6", "1.5-2.6", "1.0-2.4"], "10 g/kg"), ("Veeralin", [9.4, 23.1, 35.0], [1.7, 1.3, 1.0], ["1.6-1.7", "1.2-1.5", "0.8-1.2"], "2.2 g/kg")]:
    for m, v, ci in zip(ms, vals, cis):
        rows.append(dict(net_product=p, net_class="pyrethroid-PBO", component="PBO", months=m, n_nets=None, statistic="mean (95% CI)", value=v, unit="g/kg", pct_of_baseline=round(100*v/vals[0], 1), source_location=src, exact="FALSE", notes=f"PBO, target {tgt}; 95% CI {ci}; pct_of_baseline derived vs FIRST round (not new nets); Olyset Plus PBO below target range even at baseline"))
rows.append(dict(net_product="Olyset Plus", net_class="pyrethroid-PBO", component="pyrethroid", months=36.8, statistic="mean", value=10.2, unit="g/kg", pct_of_baseline=None, source_location=src.replace("summary table", "text"), exact="TRUE", notes="permethrin; 49% loss vs 20 g/kg target"))
rows.append(dict(net_product="Veeralin", net_class="pyrethroid-PBO", component="pyrethroid", months=35.0, statistic="mean", value=4.7, unit="g/kg", pct_of_baseline=None, source_location=src.replace("summary table", "text"), exact="TRUE", notes="alpha-cypermethrin; 22% loss vs 6 g/kg target"))
write(key, "content", rows, dict(country="Zambia"))
write(key, "estimates", [dict(net_product="Olyset Plus", component="physical", quantity="median useful life", value=2.0, lower=1.2, upper=2.5, unit="years", definition="PMI method, Nyimba", source_location=src.replace("summary table", "text"), notes="PHYSICAL; Veeralin (Serenje) 2.8 (2.3-3.2) y")])
# Cote d'Ivoire snapshot (PermaNet 3.0 only; IG2 left to the dual-AI extraction)
key = "pmievolve2024cdi"
src = "PMI Evolve Cote d'Ivoire Durability Monitoring Snapshot 36 months (PMI-Evolve-CDI-36m-Snapshot-CLEAN-09-27-2024_Approved_100124.docx), Table 1 and text"
ms = [5.6, 11.3, 23.7, 34.7]
rows = [dict(net_product="PermaNet 3.0", net_class="pyrethroid-PBO", component="whole net", criterion="mean cone 24 h mortality (%), ROOF (deltamethrin+PBO)", test_strain="wild pyrethroid-resistant An. gambiae s.l. colony (deltamethrin 0.05% 24 h mortality 6%; PBO pre-exposure +78 percentage points: PBO-sensitive)", months=m, n_nets=None, mean_mortality_pct=v, source_location=src, exact="TRUE", notes=f"95% CI {ci}; Abengourou; nets tested per round not printed; side panels 'remained low' (values in figure only); susceptible-strain mortality >99% at 36 m (text)") for m, v, ci in zip(ms, [52.3, 54.0, 45.7, 12.0], ["35.6-69.1", "38.8-69.2", "26.9-64.4", "3.0-21.0"])]
write(key, "bioefficacy", rows, dict(country="Cote d'Ivoire", study_design="PMI Evolve durability monitoring 2021-2024; PermaNet 3.0 Abengourou, Interceptor G2 Aboisso; no pyrethroid-only comparator"))
rows = [dict(net_product="PermaNet 3.0", net_class="pyrethroid-PBO", component="PBO", months=m, statistic="mean (95% CI)", value=v, unit="g/kg", pct_of_baseline=round(100*v/14.91, 1), source_location=src, exact="FALSE", notes=f"roof PBO (target 25 g/kg; Table 1 footnote misprints '4 g/kg'); 95% CI {ci}; pct_of_baseline derived vs first round; text: 73% reduction vs target at endline") for m, v, ci in zip(ms, [14.91, 12.03, 6.24, 6.81], ["13.55-16.26", "11.09-12.97", "5.25-7.23", "5.25-8.37"])]
rows += [dict(net_product="PermaNet 3.0", net_class="pyrethroid-PBO", component="pyrethroid", months=34.7, statistic="mean", value=3.87, unit="g/kg", source_location=src.replace("Table 1 and text", "text"), exact="TRUE", notes="roof deltamethrin (target 4.0)"),
         dict(net_product="PermaNet 3.0", net_class="pyrethroid-PBO", component="pyrethroid", months=34.7, statistic="mean", value=0.87, unit="g/kg", source_location=src.replace("Table 1 and text", "text"), exact="TRUE", notes="side deltamethrin (target 2.1; 59% loss)")]
write(key, "content", rows, dict(country="Cote d'Ivoire"))
# Burundi 24-month report
key = "pmivectorlink2022burundi"
src = "PMI VectorLink Burundi 24-Month Durability Monitoring Report (approved Aug 2022; durabilitymonitoring.org)"
des = "PMI durability monitoring of 2019 campaign nets, Burundi; ONE PRODUCT PER COMMUNE: PermaNet 3.0 Vumbi (Kirundo), Yorkool (deltamethrin-only) Gashoho (Muyinga); 30 nets per round per site; follow-up stopped at 24 months"
ms = [7.8, 13.4, 26.5]
K = "An. gambiae s.s. Kisumu (susceptible); cone, 4 positions x 2 reps x 5 mosq"
rows = []
for m, mo, kd in zip(ms, [86.13, 99.5, 95.91], [71.6, 81.4, 57.67]):
    rows.append(dict(net_product="Yorkool", net_class="pyrethroid-only", component="pyrethroid", criterion="optimal effectiveness: cone KD60 >=95% or 24 h mortality >=80%", test_strain=K, months=m, n_nets=30, n_meet=30, pct_meet=100.0, mean_mortality_pct=mo, source_location=src + ", Table 22", exact="FALSE", notes=f"months = time since distribution of the round; n_meet derived from 100%; KD60 {kd}%"))
for m, pm in zip(ms[:2], [100.0, 100.0]):
    rows.append(dict(net_product="PermaNet 3.0", net_class="pyrethroid-PBO", component="pyrethroid", criterion="optimal effectiveness (as for pyrethroid-only nets, Kisumu)", test_strain=K, months=m, n_nets=30, n_meet=30, pct_meet=pm, source_location=src + ", Table 1 (summary)", exact="FALSE", notes="n_meet derived; 24-month value printed '--' in Table 1 but text says all PermaNet 3.0 field samples achieved optimal effectiveness against Kisumu at 24 months (100% mortality)"))
for panel, strain, vals in [("sides (deltamethrin only)", K, [97.3, 99.7, 100.0]), ("roof (deltamethrin + PBO)", K, [98.0, 100.0, 100.0]),
                            ("sides (deltamethrin only)", "An. gambiae Kisumu RSP (reduced susceptibility to permethrin; mechanism not stated)", [97.0, 100, 98.72]), ("roof (deltamethrin + PBO)", "An. gambiae Kisumu RSP", [98.0, 99.7, 99])]:
    for m, v in zip(ms, vals):
        rows.append(dict(net_product="PermaNet 3.0", net_class="pyrethroid-PBO", component="pyrethroid" if ("sides" in panel or strain == K) else "whole net", criterion=f"mean cone 24 h mortality (%), {panel}", test_strain=strain, months=m, n_nets=30, mean_mortality_pct=v, source_location=src + ", Table 23", exact="TRUE", notes="Vumbi (Kirundo)"))
for panel, vals in [("sides (deltamethrin only)", [85.6, 89.56]), ("roof (deltamethrin + PBO)", [87.9, 94.89])]:
    for m, v in zip(ms[1:], vals):
        rows.append(dict(net_product="PermaNet 3.0", net_class="pyrethroid-PBO", component="pyrethroid" if "sides" in panel else "whole net", criterion=f"mean cone 24 h mortality (%), {panel}", test_strain="wild An. gambiae s.l. Nyanza-Lac (resistance profile not given here)", months=m, n_nets=30, mean_mortality_pct=v, source_location=src + ", Table 23", exact="TRUE", notes="wild strain only killed slightly less on sides than roof, i.e. strain barely resistant"))
write(key, "bioefficacy", rows, dict(country="Burundi", study_design=des))
write(key, "estimates", [dict(net_product="PermaNet 3.0", component="physical", quantity="median useful life", value=1.7, unit="years", definition="PMI method at 27 months, Kirundo", source_location=src + ", Executive summary / Fig. 7", notes="PHYSICAL; Yorkool (Muyinga) 1.1 y in summary, 1.3 y in Fig. 7 text (inconsistent in report)")])
