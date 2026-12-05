from w import write
key = "chalageri2025"
des = "village-randomised WHO-guideline durability trial, Nandyal/Kurnool district, Andhra Pradesh, India (distribution Sept 2019); 30 nets per type withdrawn every 6 m to 30 m and 50 at 36 m (one net per household), replaced"
cls = {"MAGNet": "pyrethroid-only", "Veeralin": "pyrethroid-PBO", "Olyset Plus": "pyrethroid-PBO"}
S = "An. stephensi, pyrethroid-susceptible lab strains (Pondicherry, Sonipat, Devanahalli; 100% mortality to alpha-cypermethrin and permethrin, Suppl. Table 2); WHO cone 3 min, 5 per cone, 4 pieces per net"
R = "An. culicifacies, pyrethroid-resistant (F1 / field-collected; alpha-cypermethrin tube mortality 60.85% 2019, 67.2% 2020, 84.85% 2022, 98% 2024; permethrin 91% 2024 - Suppl. Table 2; PBO synergism not tested)"
crit = "24 h cone mortality >=80% per net (24-h mortality criterion only, 'latest WHO guidance'); KD not used"
# Table 4 susceptible: month: (KD, mort, mort_corr, n_pass, N) per product
t4 = {"MAGNet": [(0,97.1,97.9,97.9,30,30),(6,96.6,89.8,89.8,28,30),(12,98.5,96.6,96.6,30,30),(18,97.7,94.6,94.6,28,30),(24,91.4,67.0,65.4,22,30),(30,86.0,50.5,49.5,14,30),(36,89.6,45.0,45.0,17,30)],
      "Veeralin": [(0,96.8,99.0,99.0,30,30),(6,97.6,95.3,95.3,29,30),(12,95.0,93.4,93.4,31,31),(18,98.8,96.1,96.1,30,30),(24,96.8,95.3,95.2,30,30),(30,94.8,84.0,82.9,25,30),(36,96.2,93.5,93.1,49,50)],
      "Olyset Plus": [(0,98.5,99.2,99.2,30,30),(6,95.3,92.1,92.1,30,30),(12,99.3,98.2,98.2,30,30),(18,94.1,68.6,67.6,19,28),(24,82.5,70.6,68.9,10,30),(30,91.3,75.6,72.5,21,29),(36,90.5,59.3,58.6,28,50)]}
t5 = {"Veeralin": [(0,43.9,89.9,89.9,5,5),(6,85.3,84.5,84.5,23,30),(12,93.5,89.2,89.2,30,30),(24,37.0,61.0,58.3,1,14),(30,69.1,87.0,87.0,10,10),(36,44.7,68.5,68.5,0,10)],
      "Olyset Plus": [(0,49.9,90.3,90.3,5,5),(6,88.2,85.5,85.5,28,30),(12,93.6,91,91,30,30),(18,52.2,71,71,0,10),(24,38.3,61.8,61.8,1,10),(30,30.1,45.1,45.1,1,12),(36,45.2,58.1,58.1,0,10)]}
pct4 = {"MAGNet": [100,93.3,100,93.3,73.3,48.3,56.7], "Veeralin": [100,96.7,100,100,100,83.3,98.0], "Olyset Plus": [100,100,100,67.9,33.3,72.4,56.0]}
pct5 = {"Veeralin": [100,76.7,100,7.1,100,0], "Olyset Plus": [100,93.3,100,0,10,8.3,0]}
rows = []
for p, L in t4.items():
    for i, (m, kd, mo, moc, npass, n) in enumerate(L):
        rows.append(dict(net_product=p, net_class=cls[p], component="pyrethroid", criterion=crit, test_strain=S, months=m, n_nets=n, n_meet=npass, pct_meet=pct4[p][i], mean_mortality_pct=mo, source_location="Table 4 (ITNs passing n/N (%); %24 h mortality)", exact="TRUE", notes=f"Abbott-corrected mean mortality {moc}%; mean KD60 {kd}%; susceptible strain = pyrethroid component" + ("; MAGNet (alpha-cypermethrin 5.8 g/kg, polyethylene, VKA Polymers) is the same-manufacturer pyrethroid-only comparator for Veeralin (alpha-cypermethrin 6.0 g/kg + PBO 2.2 g/kg)" if p != "Olyset Plus" else "; no permethrin-only comparator in this study") + ("; printed passing 19/28 at 18 m" if (p=="Olyset Plus" and m==18) else "")))
for p, L in t5.items():
    for i, (m, kd, mo, moc, npass, n) in enumerate(L):
        rows.append(dict(net_product=p, net_class=cls[p], component="whole net", criterion=crit, test_strain=R, months=m, n_nets=n, n_meet=npass, pct_meet=pct5[p][i], mean_mortality_pct=mo, source_location="Table 5 (ITNs passing n/N (%); %24 h mortality)", exact="TRUE", notes=f"Abbott-corrected {moc}%; mean KD60 {kd}%; pyrethroid+PBO together vs a weakly-to-moderately resistant strain whose resistance mechanism (P450 or not) is not reported; fewer nets tested when resistant mosquitoes scarce; Veeralin 18 m not done (COVID); no MAGNet tests with the resistant strain"))
write(key, "bioefficacy", rows, dict(country="India", study_design=des))
rows = []
for p, (fs, lo, hi) in {"Veeralin": (8, 7.00, 9.00), "MAGNet": (5.67, 5.00, 6.33), "Olyset Plus": (2.51, 2.19, 2.88)}.items():
    rows.append(dict(net_product=p, component="physical", quantity="median functional survival (present and serviceable)", value=fs, lower=lo, upper=hi, unit="years", definition="GIGA calculator; bounds printed as '95% CI, IQR'", source_location="Abstract; Results 'Attrition and functional survival'; Table 1", notes="PHYSICAL/ATTRITION; functional survival at 36 m: Veeralin 85.5%, MAGNet 69.6%, Olyset Plus 38.6% (Table 1)"))
rows.append(dict(net_product="Veeralin / MAGNet / Olyset Plus", component="pyrethroid", quantity="'optimally insecticidal' period (mean 24 h cone mortality >80%, susceptible An. stephensi)", value="30 / 18 / 12", unit="months", definition="last time point with mean mortality >80% as stated by authors", source_location="Abstract", notes="stated in abstract; Table 4 shows Veeralin >80% at all time points incl. 36 m (93.5%)"))
write(key, "estimates", rows)
