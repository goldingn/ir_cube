from w import write
# agbevo2024: content from Additional file 2 Table S2 (hut data already in pbo/data_pbo_washed.csv)
key = "agbevo2024"
src = "Supplementary Material 2 (12936_2024_5199_MOESM2_ESM) Table S2"
rows = []
I = [(0, 6.3, "6.0-6.5", None), (12, 1.9, "1.6-2.3", 30.8), (24, 1.6, "1.1-2.2", 26.0), (36, 0.9, "0.6-1.2", 14.9)]
for m, v, ci, ret in I:
    rows.append(dict(net_product="Interceptor", net_class="pyrethroid-only", component="pyrethroid", months=m, n_nets=None, statistic="mean (95% CI)", value=v, unit="g/kg", pct_of_baseline=(ret if ret is not None else 100), source_location=src, exact="TRUE", notes=f"alpha-cypermethrin (target 5 g/kg); 95% CI {ci}; % AI retention as printed (relative to NEW nets tested at each time point); 0 m = new nets; Benin cRCT durability cohort (Cove/Zagnanado/Ouinhi); n nets not printed"))
for comp, what, new, ci_new, v36, ci36, ret in [("pyrethroid", "deltamethrin (sides; target 2.1 g/kg)", 1.9, "1.8-2.1", 0.3, "0.1-0.4", 14.0),
                                              ("pyrethroid", "deltamethrin (roof; target 4 g/kg)", 4.0, "3.9-4.1", 2.7, "2.6-2.8", 68.4),
                                              ("PBO", "PBO (roof; target 25 g/kg)", 20.8, "20.0-21.6", 5.7, "4.7-6.7", 27.4)]:
    rows.append(dict(net_product="PermaNet 3.0", net_class="pyrethroid-PBO", component=comp, months=0, n_nets=None, statistic="mean (95% CI)", value=new, unit="g/kg", pct_of_baseline=100, source_location=src, exact="TRUE", notes=f"{what}; new nets; 95% CI {ci_new}"))
    rows.append(dict(net_product="PermaNet 3.0", net_class="pyrethroid-PBO", component=comp, months=36, n_nets=None, statistic="mean (95% CI)", value=v36, unit="g/kg", pct_of_baseline=ret, source_location=src, exact="TRUE", notes=f"{what}; 95% CI {ci36}; % retention as printed; PermaNet 3.0 from Avokanzoun village (Djidja/Bohicon), NOT the cRCT clusters; chemistry NOT done at 12 and 24 m (funding)"))
write(key, "content", rows, dict(country="Benin"))
# syme2025: same Benin 36-month field nets; lab bioassays and chemistry (hut data already in pbo/data_pbo_washed.csv)
key = "syme2025"
src1 = "Supplementary information (syme2025 supp) Table S1"
src2 = "Supplementary information Table S2"
rows = [
 dict(net_product="Interceptor", net_class="pyrethroid-only", component="pyrethroid", criterion="cone 3 min, 24 h mortality (% of mosquitoes)", test_strain="An. gambiae s.s. Kisumu (susceptible), unfed", months=0, n_nets=None, mean_mortality_pct=79.9, source_location=src1, exact="TRUE", notes="new unwashed; 638 exposed, 510 dead at 24 h; KD60 91.5%"),
 dict(net_product="Interceptor", net_class="pyrethroid-only", component="pyrethroid", criterion="cone 3 min, 24 h mortality (% of mosquitoes)", test_strain="An. gambiae s.s. Kisumu (susceptible), unfed", months=36, n_nets=None, mean_mortality_pct=44.4, source_location=src1, exact="TRUE", notes="field-aged 3 years (Benin households); 2538 exposed, 1126 dead; KD60 77.3%; 20x washed new: 632 exposed, 412 dead (65.2%)"),
 dict(net_product="PermaNet 3.0", net_class="pyrethroid-PBO", component="whole net", criterion="tunnel (roof piece, 9 holes, guinea pig), 24 h mortality (% of mosquitoes)", test_strain="An. gambiae s.l. Cove (pyrethroid-resistant: kdr L1014F + P450, wild-derived)", months=0, n_nets=None, mean_mortality_pct=98.3, source_location=src2, exact="TRUE", notes="new unwashed roof; 413 exposed, 406 dead 24 h; BFI 98.7%; authors' test of 'PBO bioavailability' (deltamethrin+PBO roof vs resistant strain)"),
 dict(net_product="PermaNet 3.0", net_class="pyrethroid-PBO", component="whole net", criterion="tunnel (roof piece, 9 holes, guinea pig), 24 h mortality (% of mosquitoes)", test_strain="An. gambiae s.l. Cove (pyrethroid-resistant: kdr L1014F + P450, wild-derived)", months=36, n_nets=None, mean_mortality_pct=57.0, source_location=src2, exact="TRUE", notes="field-aged 3 years; 3054 exposed, 1740 dead 24 h; BFI 81.8%; 20x washed new: 393 exposed, 371 dead (94.4%); no Interceptor tunnel test with this strain (no same-strain comparator)"),
]
write(key, "bioefficacy", rows, dict(country="Benin", study_design="hut trial + lab bioassays of new, 20x-washed and 3-year household-aged nets (Benin 2020 campaign), Cove; same 36-month net cohort as Agbevo et al. 2024"))
src3 = "Supplementary information Table S3"
rows = []
for p, cl, comp, what, new, v36, ret in [("Interceptor", "pyrethroid-only", "pyrethroid", "alpha-cypermethrin", "6.3 (6.0-6.5)", "0.9 (0.6-1.2)", "14.3 (9.0-19.5)"),
                                        ("PermaNet 3.0", "pyrethroid-PBO", "pyrethroid", "deltamethrin (sides)", "2.1 (2.0-2.1)", "0.3 (0.1-0.4)", "14.3 (11.2-17.3)"),
                                        ("PermaNet 3.0", "pyrethroid-PBO", "pyrethroid", "deltamethrin (roof)", "4.0 (4.0-4.1)", "2.7 (2.6-2.8)", "67.5 (64.2-72.6)"),
                                        ("PermaNet 3.0", "pyrethroid-PBO", "PBO", "PBO (roof)", "22.6 (20.3-24.9)", "5.7 (4.7-6.6)", "25.2 (14.8-35.6)")]:
    rows.append(dict(net_product=p, net_class=cl, component=comp, months=0, statistic="mean (95% CI)", value=float(new.split()[0]), unit="g/kg", pct_of_baseline=100, source_location=src3, exact="TRUE", notes=f"{what}; new unwashed; {new}"))
    rows.append(dict(net_product=p, net_class=cl, component=comp, months=36, statistic="mean (95% CI)", value=float(v36.split()[0]), unit="g/kg", pct_of_baseline=float(ret.split()[0]), source_location=src3, exact="TRUE", notes=f"{what}; field-aged 3 y {v36}; % AI retention vs new (95% CI) {ret}; same nets as agbevo2024 36 m (values match its Table S2 except new-net PBO 22.6 vs 20.8)"))
write(key, "content", rows, dict(country="Benin"))
