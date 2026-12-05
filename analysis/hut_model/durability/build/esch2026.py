from w import write
key = "esch2026"
des = "PMI streamlined durability monitoring (repeat cross-sectional), Northern Region Cameroon 2022-2025; ONE PRODUCT PER DISTRICT (DuraNet Plus Pitoa; Interceptor G2 Lagdo); NO field-aged pyrethroid-only comparator"
K = "An. gambiae s.s. Kisumu (susceptible; 96-100% mortality alpha-cypermethrin 0.05%)"
R = "wild pyrethroid-resistant An. gambiae s.l. Monatele (95-97% An. gambiae s.s.; L1014F fixed; alpha-cypermethrin 0.05% tube mortality 0-14%, with 4% PBO pre-exposure 61-66%: partial PBO synergism)"
src = "Table 3 (DuraNet Plus, Pitoa)"
months = ["pre-distribution (new)", 15.8, 25.3, 35.4]
ns = [20, 30, 30, 30]
rows = []
for s, mo, kd in [("K", [100, 99.7, 92.2, 99.8], [100, 100, 95.5, 96.4]), ("R", [23.0, 24.2, 16.4, 5.1], [50.5, 37.0, 50.8, 12.0])]:
    for i, m in enumerate(months):
        rows.append(dict(net_product="DuraNet Plus", net_class="pyrethroid-PBO", component="pyrethroid" if s == "K" else "whole net", criterion="mean cone 24 h mortality (Abbott-adjusted), 2 side + 2 roof pieces x 2 reps x 5 mosq; no per-net pass shares printed", test_strain=K if s == "K" else R, months=(0 if i == 0 else m), n_nets=ns[i], n_meet=None, pct_meet=None, mean_mortality_pct=mo[i], source_location=src, exact="TRUE", notes=f"months = mean months since campaign ({m}); mean KD60 {kd[i]}%; new pyrethroid+PBO positive-control nets vs resistant strain only 8.7-23.7% (Table 3), so the strain is barely killed even by new DuraNet Plus"))
write(key, "bioefficacy", rows, dict(country="Cameroon", study_design=des))
rows = []
for comp, what, means, cis, meds in [("pyrethroid", "alpha-cypermethrin (target 6 g/kg)", [5.8, 2.0, 4.0, 2.4], ["SD 0.3", "1.7-2.3", "3.2-4.8", "1.9-2.9"], [5.9, 2.1, 4.5, 2.6]),
                                     ("PBO", "PBO (target 2.2 g/kg)", [2.0, 0.6, 0.9, 0.4], ["SD 0.1", "0.4-0.8", "0.7-1.2", "0.2-0.5"], [2.0, 0.4, 0.6, 0.3])]:
    for i, m in enumerate(months):
        rows.append(dict(net_product="DuraNet Plus", net_class="pyrethroid-PBO", component=comp, months=(0 if i == 0 else m), n_nets=[10, 30, 30, 30][i], statistic="mean", value=means[i], unit="g/kg", pct_of_baseline=round(100*means[i]/means[0], 1), source_location=src + " Chemical content", exact="TRUE" if i == 0 else "FALSE", notes=f"{what}; {cis[i]}; median {meds[i]}; pct_of_baseline derived vs pre-distribution nets; non-monotone (24 m > 12 m) as printed; text: PBO loss 82% vs target at endline"))
write(key, "content", rows, dict(country="Cameroon"))
write(key, "estimates", [dict(net_product="DuraNet Plus", component="PBO", quantity="adjusted OR of 24 h resistant-strain mortality per g/kg PBO content", value=1.23, lower=1.01, upper=1.49, unit="odds ratio per g/kg", definition="regression of cone mortality (Monatele strain) on PBO content", source_location="Table 11", notes="p=0.038"),
                         dict(net_product="DuraNet Plus", component="physical", quantity="all-cause attrition at 36 months", value=51, unit="%", definition="streamlined DM attrition estimate", source_location="Abstract; Table 1", notes="PHYSICAL/ATTRITION; IG2 32%")])
# nkahe2024: Olyset Plus at 12 m, Bertoua, single time point, qualitative only
key = "nkahe2024"
rows = [dict(net_product="Olyset Plus", net_class="pyrethroid-PBO", component="pyrethroid", criterion="WHO cone 'optimal' (>=80% 24 h mortality or >=95% KD60) - qualitative statement, overall share not printed", test_strain="An. gambiae Kisumu (susceptible); 4688 mosquitoes in total", months=12, n_nets=40, n_meet=None, pct_meet=None, mean_mortality_pct=None, source_location="Results 'Bio-efficacy of field-collected Olyset Plus nets' text; Figs 2-4", exact="FALSE", notes="text: washed or unwashed nets gave mortality >=80% and KD >=95% ('optimal'); results only stratified by washing/soaking/soap; no pyrethroid-only field comparator"),
        dict(net_product="Olyset Plus", net_class="pyrethroid-PBO", component="whole net", criterion="WHO cone 'minimal' (>=50% mortality or >=75% KD) - qualitative", test_strain="wild pyrethroid-resistant An. gambiae s.l. reared from Yaounde larvae (mechanism not characterised); 5194 mosquitoes", months=12, n_nets=40, n_meet=None, pct_meet=None, mean_mortality_pct=None, source_location="Results text; Figs 2-4", exact="FALSE", notes="text: 'minimal efficacy' with mortality >=50% and KD >=75%; subgroup means 47-72% mortality by washing practice")]
write(key, "bioefficacy", rows, dict(country="Cameroon", study_design="cross-sectional household survey 12 months after 2019 campaign, Bertoua (East region); 40 Olyset Plus nets (20 rural, 20 urban) withdrawn"))
# reid2024: LLINEUP nets, video cone with human-arm host, Busia strain
key = "reid2024"
rows = []
for p, vals in [("PermaNet 3.0", [(0, 100, 100), (12, 35.72, 68), (25, 43, 87)]), ("Olyset Plus", [(0, 56.96, 76.5), (12, 10.09, 17), (25, 8.70, 12)])]:
    for m, mo, kd in vals:
        rows.append(dict(net_product=p, net_class="pyrethroid-PBO", component="whole net", criterion="video cone (WHO cone, 3 min, human arm as bait under the board), 24 h mortality (model estimate)", test_strain="An. gambiae s.s. Busia (Vgsc-1014S + Cyp4j5/Cyp6aa1/Coeae1d; deltamethrin-selected)", months=m, n_nets=None, n_meet=None, pct_meet=None, mean_mortality_pct=mo, source_location="Results 'Knockdown and mortality' text; Figs 2-3", exact="TRUE", notes=f"KD60 {kd}%; 10 replicate cones x 5 mosq per net type and age; roof samples of LLINEUP nets (same nets as mechan2022); PermaNet 2.0 and Olyset Net values in figures only (lower at all ages), not digitised; very wide CIs"))
write(key, "bioefficacy", rows, dict(country="Uganda", study_design="lab video-cone study of LLINEUP trial nets withdrawn at 0, 12 and 25 months"))
