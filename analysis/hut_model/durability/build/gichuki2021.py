from w import write
key = "gichuki2021"
# Table 4: n nets, mean KD, mean mort, % pass KD alone, % pass mort alone, n tunnel, overall pass %
t4 = {
 "Olyset Plus": [(0,30,99.5,100,100,100,0,100),(6,30,97.0,88.2,83.3,73.3,4,96.7),(12,30,94.2,74.3,76.7,43.3,6,93.3),
                 (18,30,82.9,65.9,36.7,36.7,16,86.7),(24,30,77.4,75.3,0.0,46.7,15,76.7),(30,30,60.4,56.9,0.0,10.0,27,70.0),(36,50,66.4,51.5,2.0,8.0,24,42.0)],
 "Olyset Net": [(0,30,99.1,100,100,100,0,100),(6,30,96.9,79.8,80.0,60.0,4,93.3),(12,30,68.5,54.7,20.0,3.3,24,83.3),
                (18,30,72.1,50.2,30.0,20.0,18,73.3),(24,30,79.8,68.9,3.3,46.7,18,66.7),(30,30,50.9,50.9,0.0,3.3,29,60.0),(36,50,66.3,51.9,0.0,8.0,26,36.0)],
}
cls = {"Olyset Plus": "pyrethroid-PBO", "Olyset Net": "pyrethroid-only"}
strain = "An. gambiae Kisumu (pyrethroid-susceptible), 2-5 d unfed females; 3-min cone, 5 pieces x 5 mosq x 2 reps = 50 per net"
rows = []
for p, L in t4.items():
    for (m, n, kd, mort, pkd, pmort, ntun, pall) in L:
        comp = "pyrethroid"
        note_c = "susceptible strain: measures mainly the permethrin; authors note PBO may still add some effect against susceptible mosquitoes (not separable)" if p == "Olyset Plus" else "susceptible strain"
        rows.append(dict(net_product=p, net_class=cls[p], component=comp,
            criterion="WHO LLIN criterion: cone KD60 >=95% or 24 h mortality >=80%; nets failing cone tested in tunnel (rabbit bait, Kisumu): >=80% mortality or >=90% blood-feeding inhibition",
            test_strain=strain, months=m, n_nets=n, n_meet=round(pall*n/100), pct_meet=pall, mean_mortality_pct=mort,
            source_location="Table 4 (overall pass rate; mean 24 h cone mortality)", exact="FALSE",
            notes=f"n_meet derived = round(pct x n/100); {ntun} nets needed tunnel test; mean cone KD60 {kd}%; {note_c}"))
        rows.append(dict(net_product=p, net_class=cls[p], component=comp, criterion="cone KD60 >=95% (cone alone)",
            test_strain=strain, months=m, n_nets=n, n_meet=round(pkd*n/100), pct_meet=pkd, mean_mortality_pct=None,
            source_location="Table 4 (% nets passed by KD criteria alone)", exact="FALSE", notes=f"n_meet derived; mean cone KD60 {kd}%"))
        rows.append(dict(net_product=p, net_class=cls[p], component=comp, criterion="cone 24 h mortality >=80% (cone alone)",
            test_strain=strain, months=m, n_nets=n, n_meet=round(pmort*n/100), pct_meet=pmort, mean_mortality_pct=mort,
            source_location="Table 4 (% nets passed by mortality criteria alone; mean 24 h mortality)", exact="FALSE", notes="n_meet derived"))
write(key, "bioefficacy", rows, dict(country="Kenya", study_design="household-randomised WHO phase III trial, Kirinyaga County (Mwea rice scheme), 2014-2017; villages allocated to net type; nets withdrawn and replaced at each time point"))
# Table 5 content (n = 30 at 0, 12, 24; 50 at 36 per Table 2)
t5 = [(0,30,18.4,"18.3-18.6",None,8.98,"8.86-9.10",None,19.6,"19.5-19.7",None),
      (12,30,11.7,"10.6-12.7",36,3.01,"2.30-3.80",66,16.5,"16.0-17.0",16),
      (24,30,11.1,"10.2-12.0",40,1.70,"1.20-2.20",81,15.9,"15.1-16.7",19),
      (36,50,8.8,"7.9-9.7",52,1.16,"0.8-1.5",87,14.8,"13.9-15.7",24)]
rows = []
for (m,n,pp,ppci,ppl,pb,pbci,pbl,on,onci,onl) in t5:
    for prod, comp, v, ci, lost in [("Olyset Plus","pyrethroid",pp,ppci,ppl),("Olyset Plus","PBO",pb,pbci,pbl),("Olyset Net","pyrethroid",on,onci,onl)]:
        rows.append(dict(net_product=prod, net_class=cls[prod], component=comp, months=m, n_nets=n, statistic="mean (95% CI)", value=v, unit="g/kg",
            pct_of_baseline=(100 if lost is None else 100-lost), source_location="Table 5",
            exact="TRUE" if lost is None else "FALSE",
            notes=(f"95% CI {ci}; " + ("baseline" if lost is None else f"printed % lost = {lost}; pct_of_baseline = 100 - % lost")) + ("; permethrin" if comp=="pyrethroid" else "") + "; n nets from Table 2 (bioassay+chemical sample); chemical pieces HP2-HP5 (HP1-HP5 at 0 m), CRA-W Gembloux"))
write(key, "content", rows, dict(country="Kenya"))
rows = [
 dict(net_product="Olyset Plus", component="whole net (Kisumu)", quantity="last time point with >=80% of sampled nets meeting WHO criteria", value=18, unit="months", definition="Table 4 overall pass rate: 86.7% at 18 m, 76.7% at 24 m", source_location="Table 4; Results", notes="authors: 'retained efficacy above or close to the WHO efficacy criteria for about 2 years'"),
 dict(net_product="Olyset Net", component="whole net (Kisumu)", quantity="last time point with >=80% of sampled nets meeting WHO criteria", value=12, unit="months", definition="Table 4 overall pass rate: 83.3% at 12 m, 73.3% at 18 m", source_location="Table 4; Results", notes="authors: Olyset Net 1-1.5 years"),
 dict(net_product="Olyset Plus", component="physical", quantity="cohort survivorship (present) at 12/24/36 m", value="97.2/92.4/91.2", unit="%", definition="cohort of 250 nets; % still present", source_location="Results text, Net survivorship", notes="PHYSICAL/ATTRITION, not insecticidal; pHI 'too torn' at 36 m 23.2% (Table 6)"),
 dict(net_product="Olyset Net", component="physical", quantity="cohort survivorship (present) at 12/24/36 m", value="99.6/90.4/86.4", unit="%", definition="cohort of 250 nets; % still present", source_location="Results text, Net survivorship", notes="PHYSICAL/ATTRITION; pHI 'too torn' at 36 m 22.2% (Table 6)"),
]
write(key, "estimates", rows)
