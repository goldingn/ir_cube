from w import write
key = "sudoi2025"
des = "PMI VectorLink prospective durability monitoring of 2020 campaign nets, Sierra Leone; ONE PRODUCT PER DISTRICT (PermaNet 3.0 Bo, Olyset Plus Moyamba); NO pyrethroid-only comparator; 30 nets per round withdrawn for bioassay and chemistry"
K = "An. gambiae s.s. Kisumu (pyrethroid-susceptible insectary strain)"
R = "wild pyrethroid-resistant An. gambiae s.l. (larvae from Western Rural Area reared to adults; resistance mechanism / PBO synergism not reported in main text)"
src = "Supplementary material 1"
rows = []
mPN = [6.3, 11.9, 23, 34.1]; mOP = [6.3, 11.9, 22.9, 34.1]
pn = {("sides (deltamethrin only)", "K"): [83.5, 96.6, 47.6, 58.7], ("roof (deltamethrin + PBO)", "K"): [98.6, 99.2, 79.8, 88.9],
      ("sides (deltamethrin only)", "R"): [17.4, 19.6, 2.6, 3.2], ("roof (deltamethrin + PBO)", "R"): [48.1, 39.0, 9.1, 12.8]}
kdpn = {("sides (deltamethrin only)", "K"): [3.3, 19.3, 22.6, 50.5], ("roof (deltamethrin + PBO)", "K"): [40.3, 49.8, 45.4, 81.9],
        ("sides (deltamethrin only)", "R"): [1.5, 0.3, 0.2, 0.3], ("roof (deltamethrin + PBO)", "R"): [20.1, 14.0, 3.1, 4.2]}
for (panel, s), mo in pn.items():
    comp = "whole net" if (s == "R" and panel.startswith("roof")) else "pyrethroid"
    for i, m in enumerate(mPN):
        rows.append(dict(net_product="PermaNet 3.0", net_class="pyrethroid-PBO", component=comp, criterion=f"mean cone 24 h mortality, {panel}; no per-net pass shares printed", test_strain=K if s == "K" else R, months=m, n_nets=30, n_meet=None, pct_meet=None, mean_mortality_pct=mo[i], source_location=src + " Table 8 (PermaNet 3.0, Bo)", exact="TRUE", notes=f"months = mean months since campaign; mean KD60 {kdpn[(panel, s)][i]}%; 3 side positions and 3 roof locations x 2 reps x 5 mosq per net" + ("; roof vs resistant = deltamethrin+PBO together" if comp == "whole net" else "")))
op = {"K": ([89.4, 91.7, 47.1, 41.3], [48.4, 56.7, 22.0, 30.4]), "R": ([15.9, 26.5, 4.1, 2.9], [5.2, 5.0, 1.6, 0.2])}
for s, (mo, kd) in op.items():
    for i, m in enumerate(mOP):
        rows.append(dict(net_product="Olyset Plus", net_class="pyrethroid-PBO", component="pyrethroid" if s == "K" else "whole net", criterion="mean cone 24 h mortality, whole net (positions 2, 3, 4 + roof); no per-net pass shares printed", test_strain=K if s == "K" else R, months=m, n_nets=60, n_meet=None, pct_meet=None, mean_mortality_pct=mo[i], source_location=src + " Table 9 (Olyset Plus, Moyamba)", exact="TRUE", notes=f"months = mean months since campaign; mean KD60 {kd[i]}%; N=60 as printed in Table 9 header (abstract and methods say 30 ITNs per round)"))
write(key, "bioefficacy", rows, dict(country="Sierra Leone", study_design=des))
rows = []
cont = [("PermaNet 3.0", "pyrethroid", "deltamethrin, side panels (target 2.1 g/kg)", mPN, [1.5, 1.0, 0.8, 0.6], [1.5, 0.8, 0.4, 0.4], 30),
        ("PermaNet 3.0", "pyrethroid", "deltamethrin, roof (target 4.0 g/kg)", mPN, [3.5, 3.6, 4.0, 3.2], [3.5, 3.6, 4.1, 3.2], 30),
        ("PermaNet 3.0", "PBO", "PBO, roof (target 25 g/kg)", mPN, [15.9, 11.0, 8.4, 13.4], [15.8, 10.4, 7.7, 13.9], 30),
        ("Olyset Plus", "pyrethroid", "permethrin (target 20 g/kg)", mOP, [22.3, 16.4, 15.7, 14.1], [21.7, 16.6, 16.3, 14.7], 60),
        ("Olyset Plus", "PBO", "PBO (target 10 g/kg)", mOP, [9.5, 8.8, 4.3, 2.3], [9.4, 8.4, 4.4, 2.2], 60)]
for p, comp, what, ms, means, meds, n in cont:
    for i, m in enumerate(ms):
        rows.append(dict(net_product=p, net_class="pyrethroid-PBO", component=comp, months=m, n_nets=n, statistic="mean", value=means[i], unit="g/kg", pct_of_baseline=round(100*means[i]/means[0], 1), source_location=src + (" Table 8" if p == "PermaNet 3.0" else " Table 9") + " Chemical Content", exact="FALSE", notes=f"{what}; pct_of_baseline derived vs FIRST round (6.3 months after campaign); CDC Atlanta CIPAC 454/LN/M/3.2; n = N in table header" + ("; PBO rose 8.4 -> 13.4 g/kg from 23 to 34 m as printed; abstract reports 46% PBO reduction vs target dose at 34 m" if (comp == "PBO" and p == "PermaNet 3.0" and i == 3) else "") + ("; abstract: 77% PBO reduction vs target" if (comp == "PBO" and p == "Olyset Plus" and i == 3) else "")))
        rows.append(dict(net_product=p, net_class="pyrethroid-PBO", component=comp, months=m, n_nets=n, statistic="median", value=meds[i], unit="g/kg", source_location=src + (" Table 8" if p == "PermaNet 3.0" else " Table 9"), exact="TRUE", notes=what))
write(key, "content", rows, dict(country="Sierra Leone"))
write(key, "estimates", [
 dict(net_product="PermaNet 3.0", component="physical", quantity="median useful life (survival in serviceable condition)", value=3.0, lower=2.7, upper=3.5, unit="years", definition="PMI method, Bo", source_location="Abstract; Table 3", notes="PHYSICAL/ATTRITION"),
 dict(net_product="Olyset Plus", component="physical", quantity="median useful life (survival in serviceable condition)", value=2.2, lower=2.0, upper=2.4, unit="years", definition="PMI method, Moyamba", source_location="Abstract; Table 3", notes="PHYSICAL/ATTRITION")])
