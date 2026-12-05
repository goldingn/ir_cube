from w import write
key = "raharinjatovo2024"
des = "PMI VectorLink prospective durability monitoring of 2019 campaign nets, Burkina Faso; ONE PRODUCT PER DISTRICT (PermaNet 3.0 Orodara, Interceptor Gaoua, Interceptor G2 Banfora), so product and site are confounded; nets for bioassay/chemistry withdrawn from neighbouring (non-cohort) households except at endline"
src = "Additional file 1 Table 8 (Table S8)"
K = "An. gambiae Kisumu (susceptible; 100% mortality to deltamethrin and alpha-cypermethrin, kdr 0) - Additional file 1 Table 7"
V = "An. coluzzii VKPER (pyrethroid-resistant: kdr-west L1014F f=0.82-0.95; deltamethrin 0.05% 24 h mortality 28-42%, with PBO 4% pre-exposure 88-93% -> PBO-sensitive P450 resistance) - Additional file 1 Table 7"
rows = []
# Interceptor (Gaoua): cone, Kisumu, 8 cones x 5 = 40 mosq per net, 4 panels
mI = [4.3, 13.1, 24.1, 36.1]
opt = [100, 100, 100, 60.0]; mini = [100, 100, 100, 86.7]; mort = [99.9, 99.2, 99.5, 70.8]; kd = [96.9, 94.0, 95.8, 75.8]
for i, m in enumerate(mI):
    rows.append(dict(net_product="Interceptor", net_class="pyrethroid-only", component="pyrethroid", criterion="optimal effectiveness: cone KD60 >=95% or 24 h mortality >=80% (cone only; no tunnel for Interceptor)", test_strain=K + "; 3 sides + roof, 2 reps x 5 mosq", months=m, n_nets=30, n_meet=round(opt[i]*30/100), pct_meet=opt[i], mean_mortality_pct=mort[i], source_location=src + " Gaoua (Interceptor): Optimal effectiveness; Mortality 24 hours Mean", exact="FALSE", notes=f"months = mean months since campaign; n_meet derived; endline 95% CI 37.2-82.8; mean KD60 {kd[i]}%"))
    rows.append(dict(net_product="Interceptor", net_class="pyrethroid-only", component="pyrethroid", criterion="minimal effectiveness: cone KD60 >=75% or 24 h mortality >=50%", test_strain=K, months=m, n_nets=30, n_meet=round(mini[i]*30/100), pct_meet=mini[i], mean_mortality_pct=mort[i], source_location=src + " Gaoua: Minimal effectiveness", exact="FALSE", notes="months = mean months since campaign; n_meet derived"))
# PermaNet 3.0 (Orodara): cone, 2 side pieces + 2 roof pieces x 2 reps x 5 mosq
mP = [5.5, 14.4, 24.2, 36.1]
pn = {
 ("sides (deltamethrin only)", "K"): ([100, 99.1, 97.2, 71.9], [97.2, 98.9, 94.3, 84.9]),
 ("roof (deltamethrin + PBO)", "K"): ([100, 99.9, 95.4, 95.4], [100, 99.3, 97.2, 95.5]),
 ("sides (deltamethrin only)", "V"): ([23.8, 52.6, 21.1, 10.9], [42.4, 42.1, 34.1, 17.2]),
 ("roof (deltamethrin + PBO)", "V"): ([71.7, 75.1, 51.6, 25.7], [85.2, 67.9, 69.7, 44.5]),
}
for (panel, s), (mo, kdv) in pn.items():
    comp = "pyrethroid" if (s == "K" or panel.startswith("sides")) else "whole net"
    for i, m in enumerate(mP):
        rows.append(dict(net_product="PermaNet 3.0", net_class="pyrethroid-PBO", component=comp, criterion=f"mean cone 24 h mortality (Abbott-adjusted), {panel}; no pass shares printed for PermaNet 3.0", test_strain=(K if s == "K" else V), months=m, n_nets=30, n_meet=None, pct_meet=None, mean_mortality_pct=mo[i], source_location=src + f" Orodara (PermaNet 3.0): Cone bioassays ({'Susceptible' if s=='K' else 'Resistant'} strain), {panel.split(' ')[0].capitalize()}, Mortality 24 hours Mean", exact="TRUE", notes=f"months = mean months since campaign; mean KD60 {kdv[i]}%" + ("; roof vs VKPER = deltamethrin+PBO together (not separable), compare sides vs VKPER for deltamethrin alone" if comp == "whole net" else "")))
write(key, "bioefficacy", rows, dict(country="Burkina Faso", study_design=des))
rows = []
cont = [
 ("Interceptor", "pyrethroid-only", "pyrethroid", "alpha-cypermethrin, whole net (pooled pieces)", mI, [3.3, 2.7, 1.7, 0.8], [3.3, 2.5, 1.3, 0.5], "target 5.0 g/kg"),
 ("PermaNet 3.0", "pyrethroid-PBO", "pyrethroid", "deltamethrin, side panels", mP, [1.5, 0.8, 0.8, 0.3], [1.7, 0.6, 0.4, 0.1], "target 2.1 g/kg (side)"),
 ("PermaNet 3.0", "pyrethroid-PBO", "pyrethroid", "deltamethrin, roof", mP, [3.5, 3.3, 3.0, 2.6], [3.6, 3.4, 3.0, 2.8], "target 4.0 g/kg (roof)"),
 ("PermaNet 3.0", "pyrethroid-PBO", "PBO", "PBO, roof", mP, [15.2, 9.0, 7.8, 3.9], [14.5, 8.2, 6.7, 3.4], "target 25.0 g/kg (roof)"),
]
for prod, cl, comp, what, ms, means, meds, tgt in cont:
    for i, m in enumerate(ms):
        rows.append(dict(net_product=prod, net_class=cl, component=comp, months=m, n_nets=30, statistic="mean", value=means[i], unit="g/kg", pct_of_baseline=round(100*means[i]/means[0], 1), source_location=src + " Chemical Content", exact="FALSE", notes=f"{what}; {tgt}; pct_of_baseline derived relative to FIRST ROUND mean (first round = {ms[0]} months after campaign, not new nets); paper reports % loss vs target dose; CRA-W Gembloux CIPAC"))
        rows.append(dict(net_product=prod, net_class=cl, component=comp, months=m, n_nets=30, statistic="median", value=meds[i], unit="g/kg", pct_of_baseline=None, source_location=src + " Chemical Content (Median)", exact="TRUE", notes=what))
write(key, "content", rows, dict(country="Burkina Faso"))
rows = [
 dict(net_product="PermaNet 3.0", component="physical", quantity="median useful life (survival in serviceable condition)", value=3.2, lower=2.5, upper=4.0, unit="years", definition="PMI method: linear extrapolation of % cohort nets present and serviceable (pHI<=642) to 50%", source_location="Abstract; Discussion", notes="PHYSICAL/ATTRITION, Orodara only"),
 dict(net_product="Interceptor", component="physical", quantity="median useful life (survival in serviceable condition)", value=2.4, lower=1.9, upper=2.9, unit="years", definition="as above", source_location="Abstract; Discussion", notes="PHYSICAL/ATTRITION, Gaoua only"),
]
write(key, "estimates", rows)
