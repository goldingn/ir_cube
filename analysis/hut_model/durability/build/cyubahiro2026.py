from w import write
key = "cyubahiro2026"
des = "PMI durability monitoring of 2020 campaign nets, Rwanda (PREPRINT, Research Square rs-11127486 v1, CC-BY); ONE PRODUCT PER DISTRICT: PermaNet 3.0 Kicukiro, Yahe LN (deltamethrin 1.4 g/kg polyester, pyrethroid-only) Ruhango, Olyset Net Burera, Interceptor G2 Karongi; 30 nets per round withdrawn"
K = "An. gambiae s.s. Kisumu (insectary pyrethroid-susceptible); 5 pieces x 2 cones x 5 mosq = 50 per net"
R = "wild pyrethroid-resistant An. gambiae s.l. (characterisation results not printed); PermaNet 3.0 roof only, 3 pieces x 3 cones x 5 = 45 per net"
ms = [6.9, 15.5, 25, 39]
S10 = "Additional Tables docx, Table 10 (PermaNet 3.0)"
rows = []
for panel, s, mo, kd in [("sides (deltamethrin only)", "K", [99.8, 96.9, 81.7, 56.7], [94.4, 96.1, 79.8, 77.4]),
                         ("roof (deltamethrin + PBO)", "K", [100.0, 99.7, 92.4, 70.3], [99.0, 98.6, 93.3, 75.5]),
                         ("roof (deltamethrin + PBO)", "R", [98.9, 52.2, 51.2, 48.0], [97.8, 87.2, 81.3, 76.3])]:
    for i, m in enumerate(ms):
        rows.append(dict(net_product="PermaNet 3.0", net_class="pyrethroid-PBO", component="pyrethroid" if s == "K" else "whole net", criterion=f"mean cone 24 h mortality (Abbott-adjusted), {panel}; no per-net pass shares printed", test_strain=K if s == "K" else R, months=m, n_nets=30, mean_mortality_pct=mo[i], source_location=S10, exact="TRUE", notes=f"months = mean months since campaign; mean KD60 {kd[i]}%; Kicukiro"))
for p, mo, kd, src in [("Yahe LN", [100.0, 85.1, 81.3, 53.3], [98.7, 83.1, 85.9, 54.2], "Table 9 (Yahe)"), ("Olyset Net", [75.8, 66.2, 62.6, 52.2], [69.7, 85.0, 67.5, 51.7], "Table 11 (Olyset)")]:
    for i, m in enumerate(ms):
        rows.append(dict(net_product=p, net_class="pyrethroid-only", component="pyrethroid", criterion="mean cone 24 h mortality (Abbott-adjusted), whole net", test_strain=K, months=m, n_nets=30, mean_mortality_pct=mo[i], source_location=src + " (main text PDF)", exact="TRUE", notes=f"months = mean months since campaign; mean KD60 {kd[i]}%; {'Ruhango' if p=='Yahe LN' else 'Burera'}; Yahe LN is the deltamethrin-only comparator for PermaNet 3.0 (different district)" if p=='Yahe LN' else f"months = mean months since campaign; mean KD60 {kd[i]}%; Burera; permethrin-only"))
    rows.append(dict(net_product=p, net_class="pyrethroid-only", component="pyrethroid", criterion="optimal effectiveness as defined in Methods: KD60 >=95% AND 24 h mortality >=80% (printed 'and'); minimal effectiveness 1% at endline", test_strain=K, months=39, n_nets=30, n_meet=0, pct_meet=0, mean_mortality_pct=mo[3], source_location="Results 'Insecticidal Efficacy' text", exact="FALSE", notes="text: 'decline of both optimal and minimal effectiveness to 0% and 1%'; n_meet derived from 0%; earlier-round shares not printed"))
write(key, "bioefficacy", rows, dict(country="Rwanda", study_design=des))
rows = []
for p, cl, comp, what, means, cis, src in [
    ("PermaNet 3.0", "pyrethroid-PBO", "pyrethroid", "deltamethrin side panels (target 2.1)", [1.5, 1.0, 0.7, 0.4], ["1.0-2.1", "0.5-1.5", "0.3-1.1", "0.0-0.8"], S10),
    ("PermaNet 3.0", "pyrethroid-PBO", "pyrethroid", "deltamethrin roof (target 4.0)", [3.3, 3.5, 3.1, 3.7], ["3.1-3.6", "3.3-3.6", "3.0-3.3", "3.1-4.2"], S10),
    ("PermaNet 3.0", "pyrethroid-PBO", "PBO", "PBO roof (target 25)", [14.9, 13.5, 11.4, 4.8], ["13.0-16.7", "11.7-15.2", "9.0-13.8", "3.1-6.5"], S10),
    ("Yahe LN", "pyrethroid-only", "pyrethroid", "deltamethrin (target 1.4)", [0.9, 0.5, 0.4, 0.2], ["0.7-1.2", "0.3-0.8", "0.3-0.6", "0.2-0.3"], "Table 9 (Yahe)"),
    ("Olyset Net", "pyrethroid-only", "pyrethroid", "permethrin (target 20)", [22.0, 20.0, 17.7, 19.0], ["21.5-22.4", "19.6-20.5", "17.0-18.5", "18.0-20.0"], "Table 11 (Olyset)")]:
    for i, m in enumerate(ms):
        rows.append(dict(net_product=p, net_class=cl, component=comp, months=m, n_nets=30, statistic="mean (95% CI)", value=means[i], unit="g/kg", pct_of_baseline=round(100*means[i]/means[0], 1), source_location=src, exact="FALSE", notes=f"{what}; 95% CI {cis[i]}; pct_of_baseline derived vs FIRST round (6.9 months after campaign); CDC Atlanta"))
write(key, "content", rows, dict(country="Rwanda"))
rows = []
for p, v, lo, hi in [("PermaNet 3.0", 4.0, 3.6, 4.4), ("Yahe LN", 4.3, 4.0, 4.7), ("Olyset Net", 2.3, 2.0, 2.7)]:
    rows.append(dict(net_product=p, component="physical", quantity="median useful life (survival in serviceable condition), from last two data points", value=v, lower=lo, upper=hi, unit="years", definition="PMI method; site-specific", source_location="Table 6", notes="PHYSICAL/ATTRITION; IG2 3.1 (2.7-3.8)"))
write(key, "estimates", rows)
