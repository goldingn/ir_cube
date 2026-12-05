from w import write
key = "reid2026"
des = "PREPRINT (Research Square rs-11693787 v1, 2026): nets from PMI durability monitoring, Sud-Ubangi province DRC (PermaNet 3.0 and PermaNet 2.0 withdrawn at 7, 14, 24, 36 m, plus warehouse-stored unused nets); also Veeralin (Tanganika DRC) and LLINEUP Olyset Plus (figures only); LSTM lab cone tests and HPLC (total and surface content)"
T = "An. gambiae s.l. Tiassale (Cote d'Ivoire 2012 colony: kdr + Ace-1 + elevated P450s; shows PBO synergism of pyrethroids in WHO tubes); 3-min WHO cone, 20-25 mosq per net piece"
rows = []
for panel, comp, mo, kd in [("roof (deltamethrin + PBO)", "whole net", [49.25, 49.15, 17.40, 5.55], [92.87, 86.10, 76.56, 22.35]),
                            ("side (deltamethrin only, coated)", "pyrethroid", [9.80, 25.62, 5.85, 3.19], [45.18, 40.50, 24.31, 2.02])]:
    for i, m in enumerate([7, 14, 24, 36]):
        rows.append(dict(net_product="PermaNet 3.0", net_class="pyrethroid-PBO", component=comp, criterion=f"mean cone 24 h mortality (%), {panel}, field-used nets", test_strain=T, months=m, n_nets=None, mean_mortality_pct=mo[i], source_location="Supplementary.docx Table S6 (Used rows)", exact="TRUE", notes=f"KD60 {kd[i]}%; n nets per age not printed (~94 roof/side pairs in total); unused stored PermaNet 3.0 roof: 76.51, 100, 100, 100% at 7/14/24/36 m (Table S6)"))
for i, (m, mo, kd) in enumerate([(7, 16.42, 31.83), (14, 27.38, 51.75), (24, 2.67, 8.01), (36, 1.34, 3.35)]):
    rows.append(dict(net_product="PermaNet 2.0", net_class="pyrethroid-only", component="pyrethroid", criterion="mean cone 24 h mortality (%), one side piece, field-used nets", test_strain=T + " [strain NOT stated in Table S1; methods say trial 1 used Kisumu and Tiassale - assumed Tiassale given low mortality; verify]", months=m, n_nets=None, mean_mortality_pct=mo, source_location="Supplementary.docx Table S1 (Used rows)", exact="TRUE", notes=f"KD60 {kd}%; unused stored PermaNet 2.0: 4.00, 6.00, 0.80, 2.44% mortality (lower than used nets, as printed); same Sud-Ubangi trial as the PermaNet 3.0 rows"))
write(key, "bioefficacy", rows, dict(country="DR Congo", study_design=des))
rows = [
 dict(net_product="PermaNet 3.0", net_class="pyrethroid-PBO", component="PBO", months="7->36", statistic="% decline in total (complete) roof PBO between 7 and 36 months", value=71.32, unit="% decline", source_location="Results 3.2 text; Fig. 1A", exact="TRUE", notes="field-used roof panels, Sud-Ubangi DRC; surface PBO declined 73.68% over same period; absolute g/kg in figure only"),
 dict(net_product="PermaNet 3.0", net_class="pyrethroid-PBO", component="pyrethroid", months="7->36", statistic="% decline in total (complete) roof deltamethrin between 7 and 36 months", value=33.87, unit="% decline", source_location="Results 3.2 text; Fig. 1A", exact="TRUE", notes="surface deltamethrin declined 86%; at 7 m roof had lost 6.25% and side panels 55.23% of target deltamethrin (Fig. 2)"),
 dict(net_product="Veeralin", net_class="pyrethroid-PBO", component="PBO", months=0, statistic="mean total PBO, unused (baseline) nets", value=1.15, unit="g/kg", source_location="Results text (Veeralin)", exact="TRUE", notes="95% CI 1.11-1.19; target 2.2 g/kg; 'reduced by 33.04% after 12 months then again further by 83.12% after 24 months' (wording ambiguous: cumulative or step); Tanganika DRC; no pyrethroid-only comparator in this trial"),
 dict(net_product="Veeralin", net_class="pyrethroid-PBO", component="pyrethroid", months=0, statistic="mean total alpha-cypermethrin, unused (baseline) nets", value=6.20, unit="g/kg", source_location="Results text (Veeralin)", exact="TRUE", notes="'reduced by 38.87% after 12 months, reducing further by 16.09% after 24 months'"),
]
write(key, "content", rows, dict(country="DR Congo"))
