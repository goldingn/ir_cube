from w import write
# lukole2022: Muleba cRCT durability cohort, content from text (Results, Chemical content), n=10 nets per type per time point
key = "lukole2022"
rows = []
L = [("Olyset Plus","pyrethroid-PBO","pyrethroid",12,15,29.8),("Olyset Plus","pyrethroid-PBO","pyrethroid",24,6,73.4),("Olyset Plus","pyrethroid-PBO","pyrethroid",36,9,56.9),
     ("Olyset Net","pyrethroid-only","pyrethroid",12,21,None),("Olyset Net","pyrethroid-only","pyrethroid",24,16,23.8),("Olyset Net","pyrethroid-only","pyrethroid",36,10,53.3),
     ("Olyset Plus","pyrethroid-PBO","PBO",12,3,69.5),("Olyset Plus","pyrethroid-PBO","PBO",36,"<1",96)]
for p, cl, comp, m, v, loss in L:
    rows.append(dict(net_product=p, net_class=cl, component=comp, months=m, n_nets=10, statistic="mean", value=v, unit="g/kg", pct_of_baseline=(None if loss is None else round(100-loss,1)), source_location="Results 'Chemical content' text (baseline values Fig 2 only, not digitised)", exact="FALSE", notes=("permethrin" if comp=="pyrethroid" else "PBO") + (f"; printed % loss of original dose = {loss}; pct_of_baseline = 100 - loss" if loss is not None else "; % loss not printed") + "; 10 nets per type sampled at 12/24/36 m (one 30x30 cm piece per side), HPLC at LSTM; means printed rounded to integer g/kg; OP permethrin 24 m (6) < 36 m (9) as printed; Protopopoff 2023 cites these as 43% (OP) and 47% (Olyset) permethrin and 4% PBO remaining at 36 m"))
for p, cl, comp, v in [("Olyset Plus","pyrethroid-PBO","pyrethroid",12.2),("Olyset Net","pyrethroid-only","pyrethroid",16.7),("Olyset Plus","pyrethroid-PBO","PBO",1.4)]:
    rows.append(dict(net_product=p, net_class=cl, component=comp, months=21, n_nets=10, statistic="mean", value=v, unit="g/kg", pct_of_baseline=None, source_location="Results 'Chemical content' text", exact="TRUE", notes="21-month cross-sectional survey sample (10 nets per type)"))
write(key, "content", rows, dict(country="Tanzania"))
write(key, "estimates", [
 dict(net_product="Olyset Plus", component="physical", quantity="median functional survival (present and serviceable)", value=1.6, lower=1.38, upper=1.87, unit="years", definition="Kaplan-Meier, cohort of 390 nets, Muleba", source_location="Abstract; Results; S2 Table", notes="PHYSICAL/ATTRITION, not insecticidal"),
 dict(net_product="Olyset Net", component="physical", quantity="median functional survival (present and serviceable)", value=1.9, lower=1.67, upper=2.06, unit="years", definition="Kaplan-Meier, cohort of 367 nets, Muleba", source_location="Abstract; Results; S2 Table", notes="PHYSICAL/ATTRITION")])
# martin2021: Muleba, 20-month household nets, WHO cylinder 30-min exposure with wild resistant mosquitoes
key = "martin2021"
rows = []
T4 = [("Olyset Net","pyrethroid-only","An. gambiae s.l.",[(0,80,27.5,"17.3-37.7"),(20,78,12.8,"10.4-15.3")]),
      ("Olyset Plus","pyrethroid-PBO","An. gambiae s.l.",[(0,82,76.8,"67.6-86.1"),(20,81,56.8,"46.9-66.6")]),
      ("Olyset Net","pyrethroid-only","An. funestus s.l.",[(0,92,27.2,"22.5-31.8"),(20,88,2.3,"0-5.1")]),
      ("Olyset Plus","pyrethroid-PBO","An. funestus s.l.",[(0,95,81.1,"65.2-96.9"),(20,91,25.3,"8.7-41.9")])]
for p, cl, sp, L in T4:
    for m, n, mo, ci in L:
        rows.append(dict(net_product=p, net_class=cl, component=("whole net" if cl=="pyrethroid-PBO" else "pyrethroid"), criterion="WHO cylinder (netting lining tube), 30-min exposure, 24 h mortality; no pass criterion", test_strain=f"wild pyrethroid-resistant {sp} collected indoors in Muleba (F0, unknown age, held 2-3 d for blood digestion)", months=m, n_nets=None, n_meet=None, pct_meet=None, mean_mortality_pct=mo, source_location="Table 4", exact="TRUE", notes=f"{n} mosquitoes tested (n dead not printed: derived round(pct x n/100) = {round(mo*n/100)}); 95% CI {ci}; 0 m = new unwashed net; 20 m = nets from households after 20-21 months; number of nets sampled not printed; untreated control 0% mortality"))
write(key, "bioefficacy", rows, dict(country="Tanzania", study_design="household study embedded in Muleba cRCT (Protopopoff 2018), 4 villages, Oct 2016-Feb 2017, 20 months after distribution"))
# azizi2023: one net per condition, Misungwi Olyset Plus 36 m vs new vs 20 lab washes
key = "azizi2023"
rows = []
for crit, strain, vals in [("cone 24 h mortality (%), 8 x 5 mosq per piece, 2 pieces", "An. gambiae s.s. Kisumu (susceptible)", [(0,90),(36,40)]),
                           ("cone 24 h mortality (%)", "An. gambiae s.s. Muleba-Kis (kdr-East + P450 resistant)", [(0,88.8),(36,5)]),
                           ("tunnel 24 h mortality (%) (guinea pig, nets failing cone)", "An. gambiae s.s. Kisumu (susceptible)", [(36,77.5)]),
                           ("tunnel 24 h mortality (%)", "An. gambiae s.s. Muleba-Kis", [(36,23)])]:
    for m, v in vals:
        rows.append(dict(net_product="Olyset Plus", net_class="pyrethroid-PBO", component=("pyrethroid" if "Kisumu" in strain else "whole net"), criterion=crit, test_strain=strain, months=m, n_nets=1, n_meet=None, pct_meet=None, mean_mortality_pct=v, source_location="Results text (Figs 1-2)", exact="TRUE", notes="ONE net per condition (no replicate nets); 20x lab-washed comparison: Kisumu cone 48.8%, Muleba-Kis cone 33.8%, tunnel Kisumu 87.6%, tunnel Muleba-Kis 23.1%; no pyrethroid-only comparator (Interceptor G2 is the other net)"))
write(key, "bioefficacy", rows, dict(country="Tanzania", study_design="lab bioassays on 1 new, 1 20x-washed and 1 36-month field net (Misungwi cRCT durability cohort)"))
