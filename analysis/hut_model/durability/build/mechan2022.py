from w import write
key = "mechan2022"
des = "durability study nested in LLINEUP pragmatic cRCT (104 health sub-districts, Uganda 2017-18 campaign); nets withdrawn from households at 12 and 25 months and replaced; baseline = unused campaign nets; all bioassay and chemistry pieces cut from the net ROOF"
cls = {"Olyset Plus": "pyrethroid-PBO", "PermaNet 3.0": "pyrethroid-PBO", "Olyset Net": "pyrethroid-only", "PermaNet 2.0": "pyrethroid-only"}
ncone = {0: 5, 12: 7, 25: 7}  # Suppl Table S1 (per product)
nwire = {0: 5, 12: 5, 25: 5}
K = "An. gambiae s.s. Kisumu (pyrethroid-susceptible); 3-min cone, 7 mosq/cone, 2 roof pieces x 2 reps per net"
B = "An. gambiae s.s. 'Busia' (eastern Uganda colony est. 2018; Vgsc-1014S kdr + metabolic resistance Cyp4j5, Cyp6aa1, Coeae1d; more resistant to permethrin than deltamethrin; PBO-synergism not reported for the colony)"
rows = []
# Kisumu: pass statement only
for p in cls:
    for m in (0, 12):
        rows.append(dict(net_product=p, net_class=cls[p], component="pyrethroid", criterion="WHO: cone KD60 >=95% or 24 h mortality >=80% (product-level statement)", test_strain=K, months=m, n_nets=ncone[m], n_meet=None, pct_meet=None, mean_mortality_pct=(96.93 if m == 0 else None), source_location="Results 'Cone bioassay: pyrethroid-susceptible' text; n nets from Supplementary Table S1", exact="FALSE", notes="text: 'All LLINs were effective per WHO definition against Kisumu ... both when new and 12 months post-distribution'; per-net pass shares NOT printed; 96.93% = overall mean cone mortality at baseline across all four products; adjusted mortality did not differ by product (P=0.522) or time point (P=0.589); 25-month Kisumu result not stated"))
# Busia cone, text values
busia = [
 ("PermaNet 3.0", "whole net", "cone KD60 (%) - mean", [(0, 99.7, "95% CI 97.26-99.65 as printed"), (25, 78.57, "95% CI 63.57-93.58")]),
 ("PermaNet 3.0", "whole net", "cone 24 h mortality (%) - mean", [(0, None, "text: 'fully lethal against the pyrethroid-resistant strain when new' (Fig. 3B); value not printed"), (25, 46, "Discussion: PermaNet 3.0 mortality 'decreasing to ... 46%' after two years; Fig. 3B")]),
 ("Olyset Plus", "whole net", "cone KD60 (%) - mean", [(0, 46.98, "95% CI 18.55-79.13"), (25, 3.54, "95% CI 0.7-10.54")]),
 ("Olyset Plus", "whole net", "cone 24 h mortality (%) - mean", [(0, 12.19, "95% CI 5.45-17.01"), (25, 3.34, "95% CI 0-8.71; no significant change P=0.226")]),
 ("Olyset Plus", "whole net", "WIREBALL KD60 (%) - mean", [(0, 98.93, "95% CI 94.43-100"), (12, 73.92, "95% CI 54.88-92.97"), (25, 45.72, "95% CI 22.84-68.62")]),
 ("Olyset Plus", "whole net", "WIREBALL 24 h mortality (%) - mean", [(0, 87.72, "95% CI 77.68-97.76"), (12, 44.15, "95% CI 29.32-58.98"), (25, 25.92, "95% CI 11.92-39.93")]),
]
for p, comp, crit, L in busia:
    for m, v, nt in L:
        wire = "WIREBALL" in crit
        is_kd = "KD60" in crit
        rows.append(dict(net_product=p, net_class=cls[p], component=comp, criterion=crit + " (3-min exposure; WHO wireball 15 cm cube, 7 mosq)" if wire else crit, test_strain=B, months=m, n_nets=(nwire if wire else ncone)[m], n_meet=None, pct_meet=None, mean_mortality_pct=(None if is_kd else v), source_location="Results text (Bioefficacy, pyrethroid-resistant / wireball sections); Fig. 3 (cone) / Fig. 4 (wireball); n nets Suppl. Table S1", exact="TRUE" if v is not None else "FALSE", notes=(f"KD60 value {v}%; " if is_kd else "") + nt + "; adjusted (Abbott) mortality; pyrethroid+PBO together vs a kdr+P450 strain, not separable"))
for p, kd, mo, nt in [("PermaNet 2.0", 6, 3, "cone"), ("Olyset Net", 9, 6, "cone"), ("Olyset Net", 22, 13.5, "wireball")]:
    rows.append(dict(net_product=p, net_class=cls[p], component="pyrethroid", criterion=f"{nt} 24 h mortality (%) - mean over ALL time points pooled", test_strain=B, months="0-25 pooled", n_nets=None, n_meet=None, pct_meet=None, mean_mortality_pct=mo, source_location="Results text (pyrethroid-resistant cone / wireball sections); Figs 3-4", exact="TRUE", notes=f"text: 'very low at all time-points'; KD60 {kd}%; per-time-point values only in figures (not digitised)"))
write(key, "bioefficacy", rows, dict(country="Uganda", study_design=des))
# content, Table 2 means g/kg (95% CI), n from Suppl Table S1
nch = {"PermaNet 2.0": {0:5,12:38,25:29}, "PermaNet 3.0": {0:5,12:35,25:30}, "Olyset Net": {0:5,12:34,25:30}, "Olyset Plus": {0:5,12:31,25:30}}
t2 = [("PermaNet 2.0","pyrethroid","deltamethrin",[(1.3,"0.8-1.9"),(1.1,"0.9-1.3"),(0.7,"0.5-0.9")]),
      ("PermaNet 3.0","pyrethroid","deltamethrin (roof)",[(5.0,"4.1-5.9"),(4.2,"4.0-4.5"),(3.5,"3.2-3.8")]),
      ("Olyset Net","pyrethroid","permethrin",[(19.5,"19.9-21.1 as printed"),(17.0,"16.4-17.6"),(18.2,"17.6-18.7")]),
      ("Olyset Plus","pyrethroid","permethrin",[(16.1,"13.6-18.5"),(14.5,"13.7-15.4"),(17.4,"16.5-18.3")]),
      ("PermaNet 3.0","PBO","PBO (roof)",[(26.8,"22.9-30.7"),(15.3,"13.7-16.9"),(11.0,"9.4-12.7")]),
      ("Olyset Plus","PBO","PBO",[(8.2,"6.7-9.8"),(5.0,"4.4-5.7"),(3.7,"3.0-4.3")])]
rows = []
for p, comp, what, L in t2:
    for (m, (v, ci)) in zip((0, 12, 25), L):
        rows.append(dict(net_product=p, net_class=cls[p], component=comp, months=m, n_nets=nch[p][m], statistic="mean (95% CI)", value=v, unit="g/kg", pct_of_baseline=round(100*v/L[0][0], 1), source_location="Table 2 (n nets: Supplementary Table S1)", exact="FALSE" if m else "TRUE", notes=f"{what}; 95% CI {ci}; roof pieces, 2 per net, HPLC (LSTM); pct_of_baseline derived from Table 2 means (text: PBO declined 55% Olyset Plus, 58% PermaNet 3.0; text gives 2-dp means e.g. PN3 PBO 26.81/15.28/11.03, OP PBO 8.17/5.03/3.66, PN3 deltamethrin 4.98->3.48, OP permethrin 16.08/14.54/17.39)"))
write(key, "content", rows, dict(country="Uganda"))
rows = [
 dict(net_product="PermaNet 3.0", component="whole net", quantity="decline in cone 24 h mortality vs Busia per year of field use", value=26.8, lower=16.28, upper=37.33, unit="percentage points per year", definition="GLMM slope, adjusted cone mortality, resistant Busia strain, roof pieces", source_location="Results, cone bioassay pyrethroid-resistant", notes="P<0.001"),
 dict(net_product="PermaNet 3.0", component="PBO", quantity="minimum PBO content for 80% predicted cone mortality vs Busia", value=11, unit="g/kg", definition="GLMM of cone mortality on deltamethrin x PBO content, deltamethrin fixed at mean 4.42 g/kg", source_location="Results, Relationship between chemical integrity and bioefficacy; Fig. 5A,C", notes="PBO 25->15 g/kg: predicted mortality 98->90%; 15->5 g/kg: 90->57%"),
 dict(net_product="Olyset Plus", component="PBO", quantity="minimum PBO content for 80% predicted wireball mortality vs Busia", value=7.7, unit="g/kg", definition="GLMM of wireball mortality on PBO content (permethrin not significant, P=0.583)", source_location="Results; Fig. 5B,D", notes="mortality falls 11.12 percentage points per g/kg PBO lost"),
 dict(net_product="all four products", component="physical", quantity="share of sampled nets 'too torn' (pHI>=643) at 12/25 months", value="0.066/0.125", unit="proportion", definition="pooled over products; no product difference (P=0.644); per product in Suppl. Table S2", source_location="Results Physical integrity; Suppl. Table S2", notes="PHYSICAL; Suppl. Table S2 25 m too torn: ON 16.16%, OP 22.00%, PN2 10.20%, PN3 15.00%"),
]
write(key, "estimates", rows)
